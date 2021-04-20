!
! Copyright (C) 1996-2021	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module m_hsparse_cont
contains

! This sub is copied from hsparse for usage when doing atomic basis
! contractions.

! logical negl         : Working option: Neglect interactions
!                        between non-overlaping orbitals
! real*8  cell(3,3)    : Supercell vectors CELL(IXYZ,IVECT)
! integer nsc(3)       : Num. of unit cells in each supercell direction
! integer na           : Number of atoms in supercell
! real*8  xa(3,na)     : Atomic positions in cartesian coordinates
! integer lasto(0:na)  : Last orbital of each atom in array iphorb
! integer lastkb(0:na) : Last KB proj. of each atom in array iphkb
! integer iphorb(no)   : Orbital index of each orbital in its atom,
!                        where no=lasto(na)
! integer iphkb(nkb)   : Index of each KB projector in its atom
!                        (negative). Here nkb=lastkb(na)
! integer isa(na)      : Species index of each atom
! set_xijo             : logical
! **************************** OUTPUT *********************************
! xijo                  : vectors between orbital centers
! integer nlhmax        : Maximum number
!                         of basis orbitals interacting, either directly
!                         or through a KB projector, with any orbital
! integer prim_nlhmax   : Maximum number of primitive
!                         of basis orbitals interacting, either directly
!                         or through a KB projector, with any orbital
subroutine hsparse_contracted(negl, cell, nsc, na, isa, xa, lasto, lastkb, &
                              iphorb, iphkb, nlhmax, gamma, set_xijo,      &
                              folding, diagonal_folding, debug_folding, buffer)

  use precision,       only : dp
  use parallel,        only : Node, Nodes
  use parallelsubs,    only : GetNodeOrbs, GlobalToLocalOrb, &
                              GetNodePrims, GlobalToLocalPrim
  use atmfuncs,        only : rcut, nofis, nkbfis
  use atm_types,       only : nspecies, species_info, species
  use listsc_module,   only : listsc_init
  use sorting
  use neighbour,       only : jna=>jan, xij, r2ij, maxna=>maxnna
  use neighbour,       only : mneighb, reset_neighbour_arrays
  use alloc,           only : re_alloc, de_alloc
  use atomlist,        only : no_l, indxuo, lastpr, iprimit
  use atomlist,        only : in_kb_orb_u_range
  use sparse_matrices, only : listhptr, numh, listh, xijo
  use contract_basis,  only : prim_numh, prim_listh, prim_listhptr, &
                              prim_maxnh, cont_coef
  use radial,          only : rad_func
  use dftu_specs,      only : switch_dftu

  implicit none
  integer, intent(in)           :: na
  integer, intent(in)           :: iphkb(:), iphorb(:)
  integer, intent(in)           :: isa(na), lastkb(0:na), lasto(0:na)
  integer, intent(in)           :: nsc(3)
  real(dp),intent(in)           :: cell(3,3), xa(3,na)
  logical, intent(in)           :: negl

  logical, intent(in)           :: gamma
  logical, intent(in)           :: set_xijo
  integer, intent(out)          :: nlhmax
  logical, intent(out)          :: folding
  logical, intent(out)          :: diagonal_folding
  logical, intent(in), optional :: debug_folding
  real(dp),intent(in), optional :: buffer

  external :: timer


  real(dp), parameter  :: tol = 1.0d-8   ! tolerance

  real(dp), allocatable :: rkbmax(:)          ! maximum KB radius of each species
  real(dp), allocatable :: rorbmax(:)         ! maximum ORB radius of each species
  real(dp), allocatable :: rdftumax(:)        ! maximum LDA+U radius of each species
  real(dp), allocatable :: rmax_projectors(:) ! maximum projector radius of each species
  integer :: maxnkb  = 500  ! max no. of atoms with KB projectors which
                            ! overlap another atom's orbitals.
  integer :: ia, iio, ikb, ind, inkb, io, ioa, is, isel, j, ja, jnat, jo, joa,&
             js, ka, kna, ko, koa, ks, ncells, nlh, nna, nnkb, no, nua, nuo,  &
             nuotot, jb, nprims, nprimtot, nuprim, iiprim, ipra, iprim, jpra, &
             jprim

  real(dp) :: rci, rcj, rck, rij, rik, rjk, rmax, rmaxkb, rmaxo, rmaxdftu, &
              buffer_

  real(dp), dimension(:), pointer :: rckb
  logical,  dimension(:), pointer :: conect
  integer,  dimension(:), pointer :: index
  integer,  dimension(:), pointer :: knakb
  integer,  dimension(:), pointer :: listhtmp

  integer,  dimension(:), pointer :: prim_listhtmp
  logical,  dimension(:), pointer :: conec_prim

  logical :: connected, prim_connected
  logical :: third_centers ! Whether we need to consider interactions mediated
                           ! by projectors at third centers
  type(species_info), pointer :: spp
  type(rad_func),     pointer :: pp
  logical :: debug


  call timer( 'hsparse_contracted', 1 )

  debug = .false.
  if (present(debug_folding)) debug = debug_folding

  ! Check size of internal arrays
  ncells = nsc(1) * nsc(2) * nsc(3)
  nua = na / ncells
  nuotot = lasto(nua)
  no = nuotot * ncells
  nprimtot = lastpr(nua)
  nprims = nprimtot * ncells

  ! Number of orbitals in local node
  call GetNodeOrbs(nuotot,Node,Nodes,nuo)
  call GetNodePrims(nprimtot,Node,Nodes,nuprim)

  ! Allocate local arrays
  nullify(conect, listhtmp, conec_prim, prim_listhtmp)
  call re_alloc( conect, 1, no, 'conect', 'hsparse_contracted' )
  call re_alloc( listhtmp, 1, no, 'listhtmp', 'hsparse_contracted' )
  call re_alloc( conec_prim, 1, nprims, 'conec_prim', &
                 'hsparse_contracted' )
  call re_alloc( prim_listhtmp, 1, nprims, 'prim_listhtmp', &
                 'hsparse_contracted' )

  nullify( knakb, rckb, index )
  call re_alloc( knakb, 1, maxnkb, 'knakb', 'hsparse_contracted' )
  call re_alloc( rckb, 1, maxnkb, 'rckb', 'hsparse_contracted' )
  call re_alloc( index, 1, maxna, 'index', 'hsparse_contracted' )

  ! Buffer is an additional buffer value to be added to the extent of
  ! the orbitals.
  buffer_ = 0.0_dp
  if (present(buffer)) buffer_ = buffer

  ! Find maximum radius of the KB and LDA+U projectors of each species (and total)
  ! Also for orbitals (for possible future extra optimizations)
  allocate(rkbmax(nspecies),rorbmax(nspecies),rdftumax(nspecies))
  allocate(rmax_projectors(nspecies))
  rmaxo    = 0.0_dp
  rmaxkb   = 0.0_dp
  rmaxdftu = 0.0_dp
  do is = 1, nspecies
    ! Species orbital range
    rorbmax(is) = 0.0_dp
    do io = 1, nofis(is)
      rorbmax(is) = max(rorbmax(is),rcut(is,io)+buffer_)
    enddo
    rmaxo = max(rmaxo, rorbmax(is))

    ! Species KB range
    rkbmax(is) = 0.0_dp
    do ikb = 1, nkbfis(is)
      rkbmax(is) = max(rkbmax(is),rcut(is,-ikb)+buffer_)
    enddo
    rmaxkb = max(rmaxkb, rkbmax(is))

    ! Species DFTU range
    rdftumax(is) = 0.0_dp
    if ( switch_dftu ) then
      spp => species(is)
      do io = 1, spp%n_pjdftunl
        pp => spp%pjdftu(io)
        rdftumax(is) = max( rdftumax(is), pp%cutoff+buffer_)
      enddo
    endif
    rmaxdftu = max(rmaxdftu, rdftumax(is))
  enddo

  ! Now calculate an approximate range for the neighbor search
  if ( negl ) then
    ! If we neglect the KB projectors in the interaction scheme
    ! we might still have to worry about the DFTU projectors
    rmax = rmaxo + rmaxdftu
    do is = 1, nspecies
      rmax_projectors(is) = rdftumax(is)
    enddo
    third_centers = switch_dftu
  else
    rmax = rmaxo + max(rmaxkb, rmaxdftu)
    do is = 1, nspecies
      rmax_projectors(is) = max(rdftumax(is),rkbmax(is))
    enddo
    third_centers = .true.
  endif
  rmax = rmax * 2.0_dp

  ! Initialize internal data structures in neighb
  isel = 0
  call mneighb( cell, rmax, na, xa, 0, isel, nna )

  ! Initialize number of neighbour orbitals
  numh = 0
  prim_numh = 0

  ! Initialize all other arrays
  conect = .false.
  conec_prim = .false.
  listhtmp = 0
  prim_listhtmp = 0
  in_kb_orb_u_range = .false.

  folding = .false.
  diagonal_folding = .false.

  ! Find number of non-zeros in H
  do ia = 1, nua ! atoms in unit cell
    ! Find neighbour atoms within maximum range
    call mneighb( cell, rmax, na, xa, ia, isel, nna )
    call re_alloc( index, 1, maxna, 'index', 'hsparse' )

    ! Order neighbours in a well defined way
    call ordvec( tol, 3, nna, xij, index )
    call iorder( jna, 1, nna, index )
    call order ( r2ij, 1, nna, index )

    do iprim = lastpr(ia-1)+1, lastpr(ia) ! Loop over primitives
      call GlobalToLocalPrim(iprim,Node,Nodes,iiprim)
      if (iiprim > 0) then
        ipra = iprimit(iprim)
        rci  = rcut(is,ipra) + buffer_

        ! To be used in nlefsm. Mark atoms whose KB
        ! projectors overlap this process's base orbitals
        do kna = 1, nna
          ka = jna(kna)
          rik = sqrt( r2ij(kna) )
          ks = isa(ka)
          if ( rik < (rkbmax(ks) + rci)) then
            in_kb_orb_u_range(ka) = .true.
          endif
        enddo

        ! Create a list of mediating projectors
        nnkb = 0
        if ( third_centers ) then
          do kna = 1, nna
            ka = jna(kna)
            rik = sqrt( r2ij(kna) )
            ks = isa(ka)
            rck = rmax_projectors(ks)
            if ( rci + rck > rik ) then ! Extend projectors
              if ( nnkb ==  maxnkb ) then
                maxnkb = maxnkb + 10
                call re_alloc( knakb, 1,maxnkb, 'knakb', &
                              'set_contracted_sizes', .true. )
                call re_alloc( knakb, 1,maxnkb, 'knakb', &
                              'set_contracted_sizes', .true. )
              end if

              nnkb        = nnkb + 1
              knakb(nnkb) = kna
              rckb(nnkb)  = rck
            endif
          enddo
        endif

        ! Find orbitals connected by direct overlap or
        ! through a KB or LDA+U projector
        do jnat = 1, nna
          ja = jna(jnat)
          js = isa(ja)
          rij = sqrt( r2ij(jnat) )

          do jprim = lastpr(ja-1), lastpr(ja)
            if ( .not. conec_prim(jprim) ) then
              joa = iphorb(jo)
              jpra = iprimit(jprim)

              rcj = rcut(js,joa) + buffer_

              ! Find if there is direct overlap
              if ( rci + rcj > rij ) then
                conec_prim(jprim) = .true.
              else

              ! Find if jo overlaps with a KB/DFTU projector
                do inkb = 1,nnkb
                  rck = rckb(inkb)
                  kna = knakb(inkb)
                  rjk = sqrt( (xij(1,kna) - xij(1,jnat))**2 + &
                              (xij(2,kna) - xij(2,jnat))**2 + &
                              (xij(3,kna) - xij(3,jnat))**2 )
                  if ( rcj + rck > rjk ) then
                    conec_prim(jprim) = .true.
                    exit
                  endif
                enddo
              endif
            endif

            if ( conec_prim(jprim) ) then
              prim_numh(iiprim) = prim_numh(iiprim) +1
              prim_listhtmp(prim_numh(iiprim)) = jprim
            endif
          enddo ! End second primitive loop

          ! Restore conect array for primitives
          do jb = 1, prim_numh(iiprim)
            jprim = prim_listhtmp(jb)
            conect(jprim) = .false.
          enddo

        enddo
      endif
    enddo ! End primitive loop

    do io = lasto(ia-1)+1, lasto(ia) ! Loop over orbitals
      call GlobalToLocalOrb(io,Node,Nodes,iio)
      if (iio > 0) then
        ioa = iphorb(io)

        ! Find orbitals connected by direct overlap or
        ! through a KB or LDA+U projector
        do jnat = 1, nna
          ja = jna(jnat)
          js = isa(ja)
          rij = sqrt( r2ij(jnat) )

          do jo = lasto(ja-1) +1, lasto(ja)
            !If not yet connected (we only allow one connection, and
            !reserve space for it)
            if ( .not. conect(jo) ) then

              do iprim = lastpr(ia-1)+1, lastpr(ia) ! Loop over primitives
                ipra = iprimit(iprim)

                ! If this primitive does not contribute to atom io, we skip it.
                if (abs(cont_coef(ia, ioa,ipra)) < 1D-20) cycle

                rci  = rcut(is,ipra) + buffer_

                ! To be used in nlefsm. Mark atoms whose KB
                ! projectors overlap this process's base orbitals
                do kna = 1, nna
                  ka = jna(kna)
                  rik = sqrt( r2ij(kna) )
                  ks = isa(ka)
                  if ( rik < (rkbmax(ks) + rci)) then
                    in_kb_orb_u_range(ka) = .true.
                  endif
                enddo

                ! Create a list of mediating projectors
                nnkb = 0
                if ( third_centers ) then
                  do kna = 1, nna
                    ka = jna(kna)
                    rik = sqrt( r2ij(kna) )
                    ks = isa(ka)
                    rck = rmax_projectors(ks)
                    if ( rci + rck > rik ) then ! Extend projectors
                      if ( nnkb ==  maxnkb ) then
                        maxnkb = maxnkb + 10
                        call re_alloc( knakb, 1,maxnkb, 'knakb', &
                                      'set_contracted_sizes', .true. )
                        call re_alloc( knakb, 1,maxnkb, 'knakb', &
                                      'set_contracted_sizes', .true. )
                      end if

                      nnkb        = nnkb + 1
                      knakb(nnkb) = kna
                      rckb(nnkb)  = rck
                    endif
                  enddo
                endif


                do jprim = lastpr(ja-1), lastpr(ja)
                  if ( .not. conec_prim(jprim) ) then
                    joa = iphorb(jo)
                    jpra = iprimit(jprim)
                    if (abs(cont_coef(ja, joa,jpra)) < 1D-20) cycle

                    rcj = rcut(js,joa) + buffer_

                    ! Find if there is direct overlap
                    if ( rci + rcj > rij ) then
                      conect(jo) = .true.
                    else

                    ! Find if jo overlaps with a KB/DFTU projector
                      do inkb = 1,nnkb
                        rck = rckb(inkb)
                        kna = knakb(inkb)
                        rjk = sqrt( (xij(1,kna) - xij(1,jnat))**2 + &
                                    (xij(2,kna) - xij(2,jnat))**2 + &
                                    (xij(3,kna) - xij(3,jnat))**2 )
                        if ( rcj + rck > rjk ) then
                          conect(jo) = .true.
                          exit
                        endif
                      enddo
                    endif
                  endif

                enddo ! End second primitive loop

                if ( conect(jo) ) then
                  numh(iio) = numh(iio) + 1
                  listhtmp(numh(iio)) = jo
                endif
              enddo ! End primitive loop
            endif ! not conec
          enddo ! j orb
        enddo ! jatom

        !Restore conect array for next orbital io
        do jb = 1,numh(iio)
          jo = listhtmp(jb)
          conect(jo) = .false.
        enddo
      endif
    enddo

  enddo

  ! Find optimum value for nlhmax
  nlh = 0
  if (nuo > 0) then
    do io = 1, nuo
      nlh = nlh + numh(io)
    enddo
  endif
  nlhmax = nlh

  nlh = 0
  if (nuprim > 0) then
    do io = 1, nuprim
      nlh = nlh + prim_numh(io)
    enddo
  endif
  prim_maxnh = nlh

  ! I suspect that having nlhmax == 1 will result in errors
  ! It would be much better to not allow this "oversubscription".
  if ( nlhmax < 1 ) then
      call die('Sparse pattern is oversubscribed with nodes, please reduce number of nodes.')
  endif

  call re_alloc( listh, 1, max(1,nlhmax), 'listh', 'sparseMat', SHRINK = .true. )
  call re_alloc( prim_listh, 1, max(1,prim_maxnh), 'prim_listh', 'sparseMat', &
                 SHRINK = .true. )
  if (set_xijo) then
      call re_alloc( xijo, 1, 3, 1, max(1,nlhmax), 'xijo', 'sparseMat' )
  else
      call re_alloc( xijo, 1, 3, 1, 1, 'xijo', 'sparseMat' )
  endif

  ! Now we fill in the arrays, including xijo if using k-points
  listhptr(1) = 0
  do io = 2, nuo
    listhptr(io) = listhptr(io-1) + numh(io-1)
  enddo
  prim_listhptr(1) = 0
  do io = 2, nuprim
    prim_listhptr(io) = prim_listhptr(io-1) + prim_numh(io-1)
  enddo

  ! Find full H sparsity pattern
  do ia = 1, nua ! atoms in unit cell
    ! Finds neighbours
    call mneighb( cell, rmax, na, xa, ia, isel, nna )
    call re_alloc( index, 1, maxna, 'index', 'hsparse' )

    ! Order neighbours in a well defined way
    call ordvec( tol, 3, nna, xij, index )
    call iorder( jna, 1, nna, index )
    call order(  r2ij, 1, nna, index )

    ! Loop over primitives
    do iprim = lastpr(ia-1)+1, lastpr(ia)
      call GlobalToLocalPrim(iprim,Node,Nodes,iiprim)
      if (iiprim > 0) then
        prim_numh(iiprim) = 0
        ipra = iprimit(iprim)

        rci = rcut(is,ipra) + buffer_

        ! Find overlaping KB and LDA+U projectors
        nnkb = 0
        if ( third_centers ) then
          do kna = 1, nna
            ka = jna(kna)
            rik = sqrt( r2ij(kna) )
            ks = isa(ka)
            rck = rmax_projectors(ks)
            if ( rci + rck > rik ) then ! Adds projector
              nnkb        = nnkb + 1
              knakb(nnkb) = kna !ESTA
              rckb(nnkb)  = rck !ESTA
            endif
          enddo
        endif

        ! Find orbitals connected by direct overlap or
        ! through a KB or LDA+U projector
        do jnat = 1,nna
          ja = jna(jnat)
          js = isa(ja)
          rij = sqrt( r2ij(jnat) )

          do jprim = lastpr(ja-1), lastpr(ja)
            jpra = iprimit(jprim)
            rcj = rcut(js,jpra) + buffer_

            ! Check connectivity
            prim_connected = (rci + rcj > rij)

            if ( .not. prim_connected ) then
              ! Find if jo overlaps with a projector
              ! nnkb is zero if no KB/DFTU projector exists
              do inkb = 1, nnkb
                rck = rckb(inkb)
                kna = knakb(inkb)
                rjk = sqrt( (xij(1,kna) - xij(1,jnat))**2 + &
                            (xij(2,kna) - xij(2,jnat))**2 + &
                            (xij(3,kna) - xij(3,jnat))**2 )
                if ( rcj + rck > rjk ) then
                  prim_connected = .true.
                  exit
                endif
              enddo
            endif ! .not. connected

            if ((prim_connected) .and. ( .not. conec_prim(jprim))) then
                conec_prim(jprim) = .true.
                prim_numh(iiprim) = prim_numh(iiprim) +1
                ind = prim_listhptr(iiprim) + prim_numh(iiprim)
                prim_listh(ind) = jprim
            endif
          enddo ! j primitive

          ! Restore conec array for primitives.
          do jb = 1, prim_numh(iiprim)
            jprim = prim_listh(prim_listhptr(iiprim) + jb)
            conec_prim(jprim) = .false.
          enddo
        enddo ! j atom
      endif ! iiprim > 0
    enddo ! primitives iprim

    ! Loop over orbitals
    do io = lasto(ia-1)+1, lasto(ia)
      call GlobalToLocalOrb(io,Node,Nodes,iio)
      if (iio > 0) then
        numh(iio) = 0
        ioa = iphorb(io)

        do jnat = 1,nna
          ja = jna(jnat)
          js = isa(ja)
          rij = sqrt( r2ij(jnat) )

          do jo = lasto(ja-1)+1,lasto(ja)
            joa = iphorb(jo)

            do iprim = lastpr(ia-1)+1, lastpr(ia)
              ipra = iprimit(iprim)
              if (abs(cont_coef(ia, ioa,ipra)) < 1D-20) cycle

              rci = rcut(is,ipra) + buffer_

              ! Find overlaping KB and LDA+U projectors
              nnkb = 0
              if ( third_centers ) then
                do kna = 1, nna
                  ka = jna(kna)
                  rik = sqrt( r2ij(kna) )
                  ks = isa(ka)
                  rck = rmax_projectors(ks)
                  if ( rci + rck > rik ) then ! Adds projector
                    nnkb        = nnkb + 1
                    knakb(nnkb) = kna !ESTA
                    rckb(nnkb)  = rck !ESTA
                  endif
                enddo
              endif

              ! Find orbitals connected by direct overlap or
              ! through a KB or LDA+U projector
              do jprim = lastpr(ja-1), lastpr(ja)
                jpra = iprimit(jprim)
                if (abs(cont_coef(ja, joa,jpra)) < 1D-20) cycle

                rcj = rcut(js,jpra) + buffer_
                ! Check connectivity
                prim_connected = (rci + rcj > rij)

                if ( .not. prim_connected ) then
                  ! Find if jo overlaps with a projector
                  ! nnkb is zero if no KB/DFTU projector exists
                  do inkb = 1, nnkb
                    rck = rckb(inkb)
                    kna = knakb(inkb)
                    rjk = sqrt( (xij(1,kna) - xij(1,jnat))**2 + &
                                (xij(2,kna) - xij(2,jnat))**2 + &
                                (xij(3,kna) - xij(3,jnat))**2 )
                    if ( rcj + rck > rjk ) then
                      prim_connected = .true.
                      exit
                    endif
                  enddo
                endif ! .not. connected

                if (prim_connected) connected = .true.
              enddo ! j primitive
            enddo ! i primitive

            if (connected) then
              if (conect(jo)) then
                folding = .true.
                if (io == indxuo(jo)) diagonal_folding = .true.
                  ! If already connected and using supercell, the
                  ! latter might not be big enough...  We defer
                  ! the decision on whether to kill the program
                  ! to the caller.  Here keep the first instance
              else
                  conect(jo) = .true.
                  numh(iio) = numh(iio) +1
                  ind = listhptr(iio) + numh(iio)
                  listh(ind) = jo
                  ! We do not need to keep a separate xijo for contractions, since it
                  ! is really atom-based.
                  if (set_xijo) xijo(1:3,ind) = xij(1:3,jnat)
              endif
            endif
          enddo ! jo


        enddo ! j atom

        ! Restore conect array for next orbital io
        do jb = 1,numh(iio)
          jo = listh(listhptr(iio) + jb)
          conect(jo) = .false.
        enddo
      endif ! iio > 0
    enddo ! io
  enddo ! ia

  !     Initialize listsc
  call LISTSC_INIT( nsc, nuotot )

  ! Deallocate local arrays
  call reset_neighbour_arrays( )
  call de_alloc( listhtmp, 'listhtmp', 'hsparse' )
  call de_alloc( conect, 'conect', 'hsparse' )
  call de_alloc( index, 'index', 'hsparse' )
  call de_alloc( knakb, 'knakb', 'hsparse' )
  call de_alloc( rckb, 'rckb', 'hsparse' )

  call de_alloc( prim_listhtmp, 'listhtmp', 'hsparse' )
  call de_alloc( conec_prim, 'conect', 'hsparse' )

  call timer( 'hsparse_contracted', 2 )
end subroutine hsparse_contracted

end module m_hsparse_cont

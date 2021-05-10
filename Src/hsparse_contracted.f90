!
! Copyright (C) 1996-2021	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module m_hsparse_primit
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
  subroutine hsparse_contracted( negl, cell, nsc, na, isa, xa, lasto, lastkb, &
                                 iphorb, iphkb, nlhmax, gamma, set_xijo,      &
                                 folding, diagonal_folding, debug_folding,    &
                                 buffer )
    use precision,       only : dp
    use parallel,        only : Node, Nodes
    use parallelsubs,    only : GetNodeOrbs, GlobalToLocalOrb
    use atmfuncs,        only : rcut, nofis, nkbfis
    use atm_types,       only : nspecies, species_info, species
    use listsc_module,   only : listsc_init
    use sorting
    use neighbour,       only : jna=>jan, xij, r2ij, maxna=>maxnna, &
                                mneighb, reset_neighbour_arrays
    use alloc,           only : re_alloc, de_alloc
    use atomlist,        only : no_l, indxuo, lastpr, iprimit
    use atomlist,        only : in_kb_orb_u_range
    use sparse_matrices, only : listhptr, numh, listh, xijo
    use contract_basis,  only : cont_coef
    use radial,          only : rad_func
    use dftu_specs,      only : switch_dftu

    implicit none
    integer, intent(in)           :: na
    integer, intent(in)           :: iphkb(:)
    integer, intent(in)           :: iphorb(:)
    integer, intent(in)           :: isa(na)
    integer, intent(in)           :: lastkb(0:na)
    integer, intent(in)           :: lasto(0:na)
    integer, intent(in)           :: nsc(3)
    real(dp),intent(in)           :: cell(3,3)
    real(dp),intent(in)           :: xa(3,na)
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
              nuotot, jb, ipra, iprim, jpra, jprim

    real(dp) :: rci, rcj, rck, rij, rik, rjk, rmax, rmaxkb, rmaxo, rmaxdftu, &
                buffer_

    real(dp), dimension(:), pointer :: rckb
    logical,  dimension(:), pointer :: conect
    integer,  dimension(:), pointer :: index
    integer,  dimension(:), pointer :: knakb
    integer,  dimension(:), pointer :: listhtmp

    logical :: connected, prim_connected
    logical :: third_centers ! Whether we need to consider interactions mediated
                            ! by projectors at third centers
    type(species_info), pointer :: spp
    type(rad_func),     pointer :: pp
    logical :: debug

    call timer( 'hsparse_contracted', 1 )

    debug = .false.
    if ( present(debug_folding) ) debug = debug_folding

    ! Check size of internal arrays
    ncells  = nsc(1) * nsc(2) * nsc(3)
    nua     = na / ncells
    nuotot  = lasto(nua)
    no      = nuotot  * ncells

    ! Number of orbitals in local node
    call GetNodeOrbs(  nuotot , Node, Nodes, nuo )

    ! Allocate local arrays
    nullify( conect, listhtmp, listhptmp )
    call re_alloc( listhtmp, 1, no , 'listhtmp'  , 'hsparse_contracted' )
    call re_alloc( conect  , 1, no , 'conect'    , 'hsparse_contracted' )

    nullify( knakb, rckb, index )
    call re_alloc( knakb, 1, maxnkb, 'knakb', 'hsparse_contracted' )
    call re_alloc( rckb , 1, maxnkb, 'rckb' , 'hsparse_contracted' )
    call re_alloc( index, 1, maxna , 'index', 'hsparse_contracted' )

    ! Buffer is an additional buffer value to be added to the extent of
    ! the orbitals.
    buffer_ = 0.0_dp
    if (present(buffer)) buffer_ = buffer

    ! Find maximum radius of the KB and LDA+U projectors of each species (and total)
    ! Also for orbitals (for possible future extra optimizations)
    allocate( rkbmax(nspecies), rorbmax(nspecies), rdftumax(nspecies) )
    allocate( rmax_projectors(nspecies) )
    rmaxo    = 0.0_dp
    rmaxkb   = 0.0_dp
    rmaxdftu = 0.0_dp

    do is = 1, nspecies
      ! Species orbital range
      rorbmax(is) = 0.0_dp
      do io = 1, nofis(is)
        rorbmax(is) = max( rorbmax(is), rcut(is,io) + buffer_ )
      enddo
      rmaxo = max( rmaxo, rorbmax(is) )

      ! Species KB range
      rkbmax(is) = 0.0_dp
      do ikb = 1, nkbfis(is)
        rkbmax(is) = max( rkbmax(is), rcut(is,-ikb) + buffer_ )
      enddo
      rmaxkb = max( rmaxkb, rkbmax(is) )

      ! Species DFTU range
      rdftumax(is) = 0.0_dp
      if ( switch_dftu ) then
        spp => species(is)
        do io = 1, spp%n_pjdftunl
          pp => spp%pjdftu(io)
          rdftumax(is) = max( rdftumax(is), pp%cutoff + buffer_ )
        enddo
      endif
      rmaxdftu = max( rmaxdftu, rdftumax(is) )
    enddo

    ! Now calculate an approximate range for the neighbor search
    if ( negl ) then
      ! If we neglect the KB projectors in the interaction scheme
      ! we might still have to worry about the DFTU projectors
      rmax = rmaxo + rmaxdftu
      third_centers = switch_dftu
      rmax_projectors(1:nspecies) = rdftumax(1:nspecies)
    else
      rmax = rmaxo + max(rmaxkb, rmaxdftu)
      do is = 1, nspecies
        rmax_projectors(is) = max(rdftumax(is), rkbmax(is))
      enddo
      third_centers = .true.
    endif
    rmax = rmax * 2.0_dp

    ! Initialize internal data structures in neighb
    isel = 0
    call mneighb( cell, rmax, na, xa, 0, isel, nna )

    numh(1:no)        = 0
    conect(1:no)      = .false.
    in_kb_orb_u_range = .false.
    listhtmp(1:no)    = 0

    folding = .false.
    diagonal_folding = .false.


    ! Find number of non-zeros in H
    do ia = 1, nua ! atoms in unit cell
      ! Find neighbour atoms within maximum range
      call mneighb( cell, rmax, na, xa, ia, isel, nna )
      call re_alloc( index, 1, maxna, 'index', 'hsparse_contracted' )

      ! Order neighbours in a well defined way
      call ordvec( tol,  3, nna, xij, index )
      call iorder( jna,  1, nna, index )
      call order ( r2ij, 1, nna, index )

      is = isa(ia)

      do io = lasto(ia-1)+1, lasto(ia) ! Loop over orbitals
        call GlobalToLocalOrb( io, Node, Nodes, iio)
        if (iio < 1) cycle
        ioa = iphorb(io)

        ! Find orbitals connected by direct overlap or
        ! through a KB or LDA+U projector
        do jnat = 1, nna
          ja  = jna(jnat)
          js  = isa(ja)
          rij = sqrt( r2ij(jnat) )

          do jo = lasto(ja-1) +1, lasto(ja)
            !If not yet connected (we only allow one connection, and
            !reserve space for it)
            if ( conect(jo) ) cycle
            do iprim = lastpr(ia-1)+1, lastpr(ia) ! Loop over primitives
              ipra = iprimit(iprim)

              ! If this primitive does not contribute to atom io, we skip it.
              if ( abs(cont_coef(ia, ioa,ipra)) < 1D-10 ) cycle
              rci = rcut(is,ipra) + buffer_

              ! To be used in nlefsm. Mark atoms whose KB
              ! projectors overlap this process's base orbitals
              do kna = 1, nna
                ka  = jna(kna)
                rik = sqrt( r2ij(kna) )
                ks  = isa(ka)
              enddo

              ! Create a list of mediating projectors
              nnkb = 0
              if ( third_centers ) then
                do kna = 1, nna
                  ka  = jna(kna)
                  rik = sqrt( r2ij(kna) )
                  ks  = isa(ka)
                  rck = rmax_projectors(ks)

                  if ( rci + rck > rik ) then
                    if ( nnkb == maxnkb ) then
                      maxnkb = maxnkb + 10
                      call re_alloc( knakb, 1,maxnkb, 'knakb', &
                                    'hsparse_contracted', .true. )
                      call re_alloc( knakb, 1,maxnkb, 'knakb', &
                                    'hsparse_contracted', .true. )
                    endif
                    nnkb        = nnkb + 1
                    knakb(nnkb) = kna
                    rckb(nnkb)  = rck
                  endif
                enddo
              endif

              do jprim = lastpr(ja-1)+1, lastpr(ja)
                joa  = iphorb(jo)
                jpra = iprimit(jprim)
                if ( abs(cont_coef(ja, joa,jpra)) < 1D-10 ) cycle

                rcj = rcut(js,jpra) + buffer_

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
                if ( conect(jo) ) exit
              enddo ! End second primitive loop
              if ( conect(jo) ) exit
            enddo ! End primitive loop

            if ( conect(jo) ) then
              numh(iio) = numh(iio) +1
              listhtmp(numh(iio)) = jo
            endif
          enddo ! j orb
        enddo ! jatom

        !Restore conect array for next orbital io
        do jb = 1, numh(iio)
          jo = listhtmp(jb)
          conect(jb) = .false.
        enddo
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
    if ( nlhmax < 1 ) &
      call die('Sparse pattern oversubscribed with nodes, reduce number of nodes.')

    call re_alloc( listh , 1, max(1,nlhmax), 'listh' , 'sparseMat', &
                  SHRINK = .true. )

    if (set_xijo) then
        call re_alloc( xijo, 1, 3, 1, max(1,nlhmax), 'xijo', 'sparseMat' )
    else
        call re_alloc( xijo, 1, 3, 1,             1, 'xijo', 'sparseMat' )
    endif

    ! Now we fill in the arrays, including xijo if using k-points
    listhptr(1) = 0
    do io = 2, nuo
      listhptr(io) = listhptr(io-1) + numh(io-1)
    enddo

    ! Find full H sparsity pattern
    do ia = 1, nua ! atoms in unit cell
      ! Finds neighbours
      call mneighb( cell, rmax, na, xa, ia, isel, nna )
      call re_alloc( index, 1, maxna, 'index', 'hsparse_contracted' )

      ! Order neighbours in a well defined way
      call ordvec( tol,  3, nna, xij, index )
      call iorder( jna,  1, nna, index )
      call order(  r2ij, 1, nna, index )

      is = isa(ia)

      ! Loop over orbitals
      do io = lasto(ia-1)+1, lasto(ia)
        call GlobalToLocalOrb( io, Node, Nodes, iio)
        if (iio < 1) cycle
        numh(iio) = 0
        ioa = iphorb(io)

        do jnat = 1,nna
          ja  = jna(jnat)
          js  = isa(ja)
          rij = sqrt( r2ij(jnat) )

          do jo = lasto(ja-1)+1,lasto(ja)
            joa = iphorb(jo)

            do iprim = lastpr(ia-1)+1, lastpr(ia)
              ipra = iprimit(iprim)
              if ( abs(cont_coef(ia, ioa,ipra)) < 1D-10 ) cycle

              rci = rcut(is,ipra) + buffer_

              ! Find overlaping KB and LDA+U projectors
              nnkb = 0
              if ( third_centers ) then
                do kna = 1, nna
                  ka  = jna(kna)
                  rik = sqrt( r2ij(kna) )
                  ks  = isa(ka)
                  rck = rmax_projectors(ks)
                  if ( rci + rck > rik ) then ! Adds projector
                    nnkb        = nnkb + 1
                    knakb(nnkb) = kna
                    rckb(nnkb)  = rck
                  endif
                enddo
              endif

              ! Find orbitals connected by direct overlap or
              ! through a KB or LDA+U projector
              do jprim = lastpr(ja-1)+1, lastpr(ja)
                jpra = iprimit(jprim)
                if ( abs(cont_coef(ja, joa,jpra) ) < 1D-10) cycle

                rcj = rcut(js,jpra) + buffer_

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

            if (.not. connected) cycle
            if (conect(jo)) then
              folding = .true.
              if (io == indxuo(jo)) diagonal_folding = .true.

            else
              conect(jo) = .true.
              numh(iio) = numh(iio) +1
              ind = listhptr(iio) + numh(iio)
              listh(ind) = jo

              ! We do not need to keep a separate xijo for contractions, since it
              ! is truly atom-based.
              if (set_xijo) xijo(1:3,ind) = xij(1:3,jnat)
            endif
          enddo ! jo
        enddo ! j atom

        ! Restore conect array for next orbital io
        do jb = 1, numh(iio)
          jo = listh(listhptr(iio) + jb)
          conect(jo) = .false.
        enddo
      enddo ! io
    enddo ! ia

    !     Initialize listsc
    call listsc_init( nsc, nuotot )
    ! Deallocate local arrays
    call reset_neighbour_arrays()

    call de_alloc( listhtmp  , 'listhtmp', 'hsparse_contracted' )
    call de_alloc( conect    , 'conect'  , 'hsparse_contracted' )
    call de_alloc( index     , 'index'   , 'hsparse_contracted' )
    call de_alloc( knakb     , 'knakb'   , 'hsparse_contracted' )
    call de_alloc( rckb      , 'rckb'    , 'hsparse_contracted' )

    call timer( 'hsparse_contracted', 2 )
  end subroutine hsparse_contracted

  subroutine hsparse_primitive( negl, cell, nsc, na, isa, xa, lastkb, &
                                iphkb )
    use precision,       only : dp
    use parallel,        only : Node, Nodes
    use parallelsubs,    only : GetNodePrims, GlobalToLocalPrim
    use atmfuncs,        only : rcut, nofis, nkbfis
    use atm_types,       only : nspecies, species_info, species
    use listsc_module,   only : listsc_init_pr
    use sorting
    use neighbour,       only : jna=>jan, xij, r2ij, maxna=>maxnna, &
                                mneighb, reset_neighbour_arrays
    use alloc,           only : re_alloc, de_alloc
    use atomlist,        only : no_l, indxuo, lastpr, iprimit, &
                                in_kb_orb_u_range
    use contract_basis,  only : numMp, listMp, listMptrp, maxnMp
    use radial,          only : rad_func
    use dftu_specs,      only : switch_dftu

    implicit none
    integer, intent(in)           :: na
    integer, intent(in)           :: iphkb(:)
    integer, intent(in)           :: isa(na)
    integer, intent(in)           :: lastkb(0:na)
    integer, intent(in)           :: nsc(3)
    real(dp),intent(in)           :: cell(3,3)
    real(dp),intent(in)           :: xa(3,na)
    logical, intent(in)           :: negl

    external :: timer
    real(dp), parameter  :: tol = 1.0d-8   ! tolerance

    real(dp), allocatable :: rkbmax(:)          ! maximum KB radius of each species
    real(dp), allocatable :: rorbmax(:)         ! maximum ORB radius of each species
    real(dp), allocatable :: rdftumax(:)        ! maximum LDA+U radius of each species
    real(dp), allocatable :: rmax_projectors(:) ! maximum projector radius of each species

    integer :: maxnkb  = 500  ! max no. of atoms with KB projectors which
                              ! overlap another atom's orbitals.
    integer  :: ia, is, ipra, iprim, ind, inkb, isel, iiprim,     &
                ja, js, jpra, jprim, j, jnat, jb, nna, nnkb, nua, &
                ka, ks, kna, ks, ncells, npr, nuprtot, nuprim

    real(dp) :: rci, rcj, rck, rij, rik, rjk, rmax, rmaxkb, rmaxo,&
                rmaxdftu
    logical  :: prim_connected, third_centers, debug

    real(dp), dimension(:), pointer :: rckb
    integer,  dimension(:), pointer :: index, knakb, listhptmp
    logical,  dimension(:), pointer :: conec_prim

    type(species_info), pointer :: spp
    type(rad_func),     pointer :: pp

    call timer( 'hsparse_primitive', 1 )

    debug = .false.

    ! Check size of internal arrays
    ncells  = nsc(1) * nsc(2) * nsc(3)
    nua     = na / ncells
    nuprtot = lastpr(nua)
    npr     = nuprtot * ncells

    ! Number of orbitals in local node
    call GetNodePrims( nuprtot, Node, Nodes, nuprim )

    ! Allocate local arrays
    nullify( conec_prim, listhptmp )
    call re_alloc( listhptmp , 1, npr, 'listhptmp' , 'hsparse_primitive' )
    call re_alloc( conec_prim, 1, npr, 'conec_prim', 'hsparse_primitive' )

    nullify( knakb, rckb, index )
    call re_alloc( knakb, 1, maxnkb, 'knakb', 'hsparse_primitive' )
    call re_alloc( rckb , 1, maxnkb, 'rckb' , 'hsparse_primitive' )
    call re_alloc( index, 1, maxna , 'index', 'hsparse_primitive' )

    ! Find maximum radius of the KB and LDA+U projectors of each species (and total)
    ! Also for orbitals (for possible future extra optimizations)
    allocate( rkbmax(nspecies), rorbmax(nspecies), rdftumax(nspecies) )
    allocate( rmax_projectors(nspecies) )
    rmaxo    = 0.0_dp
    rmaxkb   = 0.0_dp
    rmaxdftu = 0.0_dp

    do is = 1, nspecies
      ! Species orbital range
      rorbmax(is) = 0.0_dp
      do iprim = 1, nofis(is)
        rorbmax(is) = max( rorbmax(is), rcut(is,iprim) )
      enddo
      rmaxo = max( rmaxo, rorbmax(is) )

      ! Species KB range
      rkbmax(is) = 0.0_dp
      do ikb = 1, nkbfis(is)
        rkbmax(is) = max( rkbmax(is), rcut(is,-ikb) )
      enddo
      rmaxkb = max( rmaxkb, rkbmax(is) )

      ! Species DFTU range
      rdftumax(is) = 0.0_dp
      if ( switch_dftu ) then
        spp => species(is)
        do iprim = 1, spp%n_pjdftunl
          pp => spp%pjdftu(iprim)
          rdftumax(is) = max( rdftumax(is), pp%cutoff )
        enddo
      endif
      rmaxdftu = max( rmaxdftu, rdftumax(is) )
    enddo

    ! Now calculate an approximate range for the neighbor search
    if ( negl ) then
      ! If we neglect the KB projectors in the interaction scheme
      ! we might still have to worry about the DFTU projectors
      rmax = rmaxo + rmaxdftu
      third_centers = switch_dftu
      rmax_projectors(1:nspecies) = rdftumax(1:nspecies)
    else
      rmax = rmaxo + max(rmaxkb, rmaxdftu)
      do is = 1, nspecies
        rmax_projectors(is) = max(rdftumax(is), rkbmax(is))
      enddo
      third_centers = .true.
    endif
    rmax = rmax * 2.0_dp

    ! Initialize internal data structures in neighb
    isel = 0
    call mneighb( cell, rmax, na, xa, 0, isel, nna )

    numMp(:) = 0
    conec_prim(1:npr) = .false.
    in_kb_orb_u_range(:) = .false.
    listhptmp(1:npr)  = 0

    ! Find number of non-zeros in H
    do ia = 1, nua ! atoms in unit cell
      ! Find neighbour atoms within maximum range
      call mneighb( cell, rmax, na, xa, ia, isel, nna )
      call re_alloc( index, 1, maxna, 'index', 'hsparse_primitive' )

      ! Order neighbours in a well defined way
      call ordvec( tol,  3, nna, xij, index )
      call iorder( jna,  1, nna, index )
      call order ( r2ij, 1, nna, index )

      is = isa(ia)
      do iprim = lastpr(ia-1)+1, lastpr(ia) ! Loop over primitives
        call GlobalToLocalPrim( iprim, Node, Nodes, iiprim)
        if (iiprim < 1) cycle

        ipra = iprimit(iprim)
        rci  = rcut(is,ipra)

        ! To be used in nlefsm. Mark atoms whose KB
        ! projectors overlap this process's base orbitals
        do kna = 1, nna
          ka  = jna(kna)
          rik = sqrt( r2ij(kna) )
          ks  = isa(ka)
          if ( rik < (rkbmax(ks) + rci) ) in_kb_orb_u_range(ka) = .true.
        enddo

        ! Create a list of mediating projectors
        nnkb = 0
        if ( third_centers ) then
          do kna = 1, nna
            ka  = jna(kna)
            rik = sqrt( r2ij(kna) )
            ks  = isa(ka)
            rck = rmax_projectors(ks)
            if ( rci + rck > rik ) then ! Extend projectors
              if ( nnkb == maxnkb ) then
                maxnkb = maxnkb + 10
                call re_alloc( knakb, 1,maxnkb, 'knakb', &
                              'hsparse_primitive', .true. )
                call re_alloc( knakb, 1,maxnkb, 'knakb', &
                              'hsparse_primitive', .true. )
              endif
              nnkb        = nnkb + 1
              knakb(nnkb) = kna
              rckb(nnkb)  = rck
            endif
          enddo
        endif

        ! Find orbitals connected by direct overlap or
        ! through a KB or LDA+U projector
        do jnat = 1, nna
          ja  = jna(jnat)
          js  = isa(ja)
          rij = sqrt( r2ij(jnat) )

          do jprim = lastpr(ja-1)+1, lastpr(ja)
            if ( conec_prim(jprim) ) cycle

            jpra = iprimit(jprim)
            rcj  = rcut(js,jpra)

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

            if ( conec_prim(jprim) ) then
              numMp(iiprim) = numMp(iiprim) +1
              listhptmp(numMp(iiprim)) = jprim
            endif
          enddo ! End second primitive loop

          ! Restore conect array for primitives
          do jb = 1, numMp(iiprim)
            jprim = listhptmp(jb)
            conec_prim(jprim) = .false.
          enddo
        enddo ! jnat
      enddo ! End primitive loop
    enddo

    maxnMp = 0
    if (nuprim > 0) then
      do iprim = 1, nuprim
        maxnMp = maxnMp + numMp(iprim)
      enddo
    endif

    call re_alloc( listMp, 1, max(1,maxnMp), 'listMp', 'sparseMat', &
                  SHRINK = .true. )

    ! Now we fill in the arrays, including xijo if using k-points
    listMptrp(1) = 0
    do iprim = 2, nuprim
      listMptrp(iprim) = listMptrp(iprim-1) + numMp(iprim-1)
    enddo

    ! Find full H sparsity pattern
    do ia = 1, nua ! atoms in unit cell
      ! Finds neighbours
      call mneighb( cell, rmax, na, xa, ia, isel, nna )
      call re_alloc( index, 1, maxna, 'index', 'hsparse_primitive' )

      ! Order neighbours in a well defined way
      call ordvec( tol,  3, nna, xij, index )
      call iorder( jna,  1, nna, index )
      call order(  r2ij, 1, nna, index )

      is = isa(ia)
      ! Loop over primitives
      do iprim = lastpr(ia-1)+1, lastpr(ia)
        call GlobalToLocalPrim( iprim, Node, Nodes, iiprim)
        if ( iiprim < 1 ) cycle

        numMp(iiprim) = 0
        ipra = iprimit(iprim)
        rci  = rcut(is,ipra)

        ! Find overlaping KB and LDA+U projectors
        nnkb = 0
        if ( third_centers ) then
          do kna = 1, nna
            ka  = jna(kna)
            rik = sqrt( r2ij(kna) )
            ks  = isa(ka)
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
          ja  = jna(jnat)
          js  = isa(ja)
          rij = sqrt( r2ij(jnat) )

          do jprim = lastpr(ja-1)+1, lastpr(ja)
            jpra = iprimit(jprim)
            rcj  = rcut(js,jpra)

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
                numMp(iiprim) = numMp(iiprim) +1
                ind = listMptrp(iiprim) + numMp(iiprim)
                listMp(ind) = jprim
            endif
          enddo ! j primitive

          ! Restore conec array for primitives.
          do jb = 1, numMp(iiprim)
            jprim = listMp(listMptrp(iiprim) + jb)
            conec_prim(jprim) = .false.
          enddo
        enddo ! j atom
      enddo ! primitives iprim
    enddo ! ia

    ! Initialize listsc
    call listsc_init_pr( nsc, nuprtot )

    ! Deallocate local arrays
    call reset_neighbour_arrays()

    call de_alloc( listhptmp , 'listhptmp' , 'hsparse_primitive' )
    call de_alloc( conec_prim, 'conec_prim', 'hsparse_primitive' )
    call de_alloc( index     , 'index'     , 'hsparse_primitive' )
    call de_alloc( knakb     , 'knakb'     , 'hsparse_primitive' )
    call de_alloc( rckb      , 'rckb'      , 'hsparse_primitive' )

    call timer( 'hsparse_primitive', 2 )
  end subroutine hsparse_primitive
end module m_hsparse_primit

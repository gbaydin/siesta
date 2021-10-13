!
! Copyright (C) 1996-2021	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module contract_hsparse
  !! This module contains adaptations for hsparse to the contracted
  !! orbital and primitive orbital schemes, setting up the sparsity
  !! patterns accordingly. It does not yet work with non-diagon methods
  !! (i.e. CHESS or similar).
  use precision, only : dp
  implicit none

  public :: hsparse_contracted
  public :: hsparse_primitive

  real(dp) :: rmax
contains

  subroutine hsparse_contracted( cell, nsc, na, xa, lasto, lastpr, iphorb,  &
                                 iprimit, indxuo, nlhmax, set_xijo, folding,&
                                 diagonal_folding, debug_folding )
    !! We set up the contracted orbital sparsity given the already present
    !! primitive sparsity.
    !!
    ! Input:
    !   cell(3,3)       : Supercell vectors CELL(IXYZ,IVECT).
    !   nsc(3)          : Num. of unit cells in each supercell direction.
    !   na              : Number of atoms in supercell.
    !   xa(3,na)        : Atomic positions in cartesian coordinates.
    !   lasto(0:na)     : Last orbital index of each atom.
    !   lastpr(0:na)    : Last primitive index of each atom.
    !   iphorb(no)      : Orbital index of each orbital in its atom.
    !   iprimit(no)     : Primitive index of each primitive in its atom.
    !   indxuo(no)      : Original index of each orbital in the supercell.
    !   set_xijo        : Indicates whether to set the Xijo array, which
    !                     is the vector between two orbital centers.
    !   diagonal_folding: Prints debug information if we are doing a
    !                     folding calculation.
    !
    ! Output:
    !   nlhmax          : Maximum number of contracted basis orbitals
    !                     interacting, either directly or through a KB
    !                     projector, with any other orbital.
    !   folding         : Indicates whether we have a folding calculation.
    !   diagonal_folding: Same as above but diagonal folding.
    use alloc          , only : re_alloc, de_alloc
    use atmfuncs       , only : rcut, noprims, nkbfis
    use contract_basis , only : listMptrp, listMp, numMp, &
                                cont_coef
    use listsc_module  , only : listsc_init
    use neighbour      , only : jna=>jan, xij, mneighb, &
                                reset_neighbour_arrays
    use parallel       , only : Node, Nodes
    use parallelsubs   , only : GetNodeOrbs, GlobalToLocalOrb
    use precision      , only : dp
    use radial         , only : rad_func
    use sparse_matrices, only : listhptr, listh, numh, xijo

#ifdef MPI
    use contract_matrix_m, only : PRC, extern_pr
    use parallelsubs     , only : GlobalToLocalPrim
#endif

    implicit none
    integer, intent(in)           :: na
      !! Number of atoms in supercell.
    integer, intent(in)           :: iphorb(:)
      !! Orbital index of each orbital in its atom.
    integer, intent(in)           :: iprimit(:)
      !! Primitive index of each primitive in its atom.
    integer, intent(in)           :: indxuo(:)
      !! Original index of each orbital in the supercell.
    integer, intent(in)           :: lasto(0:na)
      !! Last orbital index of each atom.
    integer, intent(in)           :: lastpr(0:na)
      !! Last primitive index of each atom.
    integer, intent(in)           :: nsc(3)
      !! Number of unit cells in each supercell direction.
    real(dp),intent(in)           :: cell(3,3)
      !! Supercell vectors CELL(IXYZ,IVECT).
    real(dp),intent(in)           :: xa(3,na)
      !! Atomic positions in cartesian coordinates.
    logical, intent(in)           :: set_xijo
      !! Indicates whether to set the Xijo array, which is the vector
      !! between two orbital centers.
    integer, intent(out)          :: nlhmax
      !! Maximum number of interacting contracted basis orbitals.
    logical, intent(out)          :: folding
      !! Indicates whether we have a folding calculation.
    logical, intent(out)          :: diagonal_folding
      !! Same as above but diagonal folding.
    logical, intent(in), optional :: debug_folding
      !! Prints additional information in the case of folding calculations.

    external :: timer
    integer  :: ia, io, ioa, ipr, ipra, mInd, nna , no, nua, nuo, nuotot, iio, &
                ja, jo, joa, jpr, jpra, jc  , jnat, ncells, nprints, nprS, noS
    logical  :: connected, debug

    integer, pointer :: listhtmp(:), prim_n(:)
    logical, pointer :: conect(:)

#ifdef MPI
    integer           :: iCom, iipr, ii, iRcv, indStart
    integer , pointer :: prim_idx(:), prim_com(:)
#endif

    call timer( 'hsparse_contracted', 1 )

    debug   = .false.
    nprints = 0
    if ( present(debug_folding) ) debug = debug_folding

    ! Check size of internal arrays
    ncells  = nsc(1) * nsc(2) * nsc(3)
    nua     = na / ncells
    nuotot  = lasto(nua)
    no      = nuotot  * ncells

    nprS = lastpr(na)
    noS  = lasto(na)

    ! Number of orbitals in local node
    call GetNodeOrbs(  nuotot , Node, Nodes, nuo )

    ! Allocate local arrays
    nullify( conect, listhtmp )
    call re_alloc( listhtmp, 1, no , 'listhtmp'  , 'hsparse_contracted' )
    call re_alloc( conect  , 1, no , 'conect'    , 'hsparse_contracted' )

    nullify( prim_n )
    call re_alloc(prim_n, 1, nprS, 'prim_n', 'hsparse_contracted')

    numh(1:nuo)    = 0
    conect(1:no)   = .false.
    listhtmp(1:no) = 0

    folding          = .false.
    diagonal_folding = .false.

    call mneighb( cell, rmax, na, xa, 0, 0, nna )  ! Initialize neighbour arrays.

    ! Find number of non-zeros in H
    if ( nodes == 1 ) then ! Serial execution
      do ia = 1, nua
        call mneighb( cell, rmax, na, xa, ia, 0, nna )

        do io = lasto(ia-1) +1, lasto(ia)
          ioa = iphorb(io)
          numh(io) = 0

          do ipr = lastpr(ia-1) +1, lastpr(ia)
            ipra = iprimit(ipr)

            prim_n(1:nprS) = 0
            do jc = 1, numMp(ipr)
              mInd = listMptrp(ipr) + jc
              jpr  = listMp(mInd)
              prim_n(jpr) = mInd
            enddo ! jc

            do jnat = 1, nna
              ja = jna(jnat)

              do jo = lasto(ja-1) +1, lasto(ja)
                if ( conect(jo) ) cycle
                joa = iphorb(jo)

                ! Two orbitals are connected if at least two primitives
                ! (one from each) are connected.
                do jpr = lastpr(ja-1) +1, lastpr(ja)
                  jpra = iprimit(jpr)
                  mInd = prim_n(jpr)
                  if ( mInd == 0 ) cycle

                  conect(jo) = .true.
                  exit
                enddo ! jpr

                if ( conect(jo) ) then
                  numh(io)           = numh(io) +1
                  listhtmp(numh(io)) = jo
                endif
              enddo ! jo
            enddo ! jnat
          enddo ! ipr

          ! Restore conect array for next orbital io
          do jc = 1, numh(io)
            jo = listhtmp(jc)
            conect(jo) = .false.
          enddo
        enddo ! io
      enddo !ia

#ifdef MPI
    else ! Parallel excecution
      nullify( prim_idx, prim_com )
      call re_alloc(prim_idx, 1, nprS, 'prim_idx', 'hsparse_contracted')
      call re_alloc(prim_com, 1, nprS, 'prim_com', 'hsparse_contracted')

      ! We set up a reverse search index for primitives that are not
      ! local to the current node.
      indStart = PRC%self_funs
      iRcv     = 0
      prim_idx(1:nprS) = 0
      prim_com(1:nprS) = -1 ! 0 means we have it locally.
      do iCom = 1, PRC%comms
        if ( PRC%dst(iCom) == Node ) then
          do jc = 1, PRC%nfn(iCom)
            ii   = jc + indStart
            iipr = jc + iRcv
            ipr  = PRC%loc_ind(ii)

            prim_idx(ipr) = iipr
            prim_com(ipr) = iCom
          enddo ! ii
          iRcv = iRcv + PRC%nfn(iCom)
        endif ! dst == node

        indStart = indStart + PRC%nfn(iCom)
      enddo ! iCom

      do jc = 1, PRC%self_funs
        ipr  = PRC%loc_ind(jc)
        prim_idx(ipr) = jc
        prim_com(ipr) = 0
      enddo

      do ia = 1, nua
        call mneighb( cell, rmax, na, xa, ia, 0, nna )

        do io = lasto(ia-1) +1, lasto(ia)
          call GlobalToLocalOrb( io, Node, Nodes, iio )
          if ( iio < 1 ) cycle
          ioa = iphorb(io)

          do ipr = lastpr(ia-1) +1, lastpr(ia)
            ipra = iprimit(ipr)

            if ( prim_com(ipr) == 0 ) then ! Local primitive
              call GlobalToLocalPrim( ipr, Node, Nodes, iipr )
              prim_n(1:nprS) = 0
              do jc = 1, numMp(iipr)
                mInd = listMptrp(iipr) + jc
                jpr  = listMp(mInd)
                prim_n(jpr) = mInd
              enddo ! jc
            else if ( prim_com(ipr) > 0 ) then
              iipr = prim_idx(ipr)
              ! Primitive local to other nodes
              prim_n(1:nprS) = 0
              do jc = 1, extern_pr%num(iipr)
                mInd = extern_pr%ptr(iipr) + jc
                jpr  = extern_pr%lst(mInd)
                prim_n(jpr) = mInd
              enddo ! jc
            else
              cycle
            endif

            do jnat = 1, nna
              ja = jna(jnat)

              do jo = lasto(ja-1) +1, lasto(ja)
                if ( conect(jo) ) cycle
                joa = iphorb(jo)

                ! Two orbitals are connected if at least two primitives
                ! (one from each) are connected.
                do jpr = lastpr(ja-1) +1, lastpr(ja)
                  mInd = prim_n(jpr)
                  if ( mInd == 0 ) cycle
                  jpra = iprimit(jpr)

                  conect(jo) = .true.
                  exit
                enddo ! jpr

                if ( conect(jo) ) then
                  numh(iio)           = numh(iio) +1
                  listhtmp(numh(iio)) = jo
                endif
              enddo ! jo
            enddo ! jnat
          enddo ! ipr

          ! Restore conect array for next orbital io
          do jc = 1, numh(iio)
            jo = listhtmp(jc)
            conect(jo) = .false.
          enddo
        enddo ! io
      enddo !ia
#endif
    endif

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! Find full H sparsity pattern !
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    nna = 0
    if ( nuo > 0 ) then
      do io = 1, nuo
        nna = nna + numh(io)
      enddo
    endif
    nlhmax = nna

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

    ! Find number of non-zeros in H
    if ( nodes == 1 ) then ! Serial execution
      do ia = 1, nua
        call mneighb( cell, rmax, na, xa, ia, 0, nna )

        do io = lasto(ia-1) +1, lasto(ia)
          ioa = iphorb(io)
          numh(io) = 0

          do ipr = lastpr(ia-1) +1, lastpr(ia)
            ipra = iprimit(ipr)

            prim_n(1:nprS) = 0
            do jc = 1, numMp(ipr)
              mInd = listMptrp(ipr) + jc
              jpr  = listMp(mInd)
              prim_n(jpr) = mInd
            enddo ! jc

            do jnat = 1, nna
              ja = jna(jnat)

              do jo = lasto(ja-1) +1, lasto(ja)
                if ( conect(jo) ) cycle
                joa = iphorb(jo)

                ! Two orbitals are connected if at least two primitives
                ! (one from each) are connected.
                do jpr = lastpr(ja-1) +1, lastpr(ja)
                  jpra = iprimit(jpr)
                  mInd = prim_n(jpr)
                  if ( mInd == 0 ) cycle

                  conect(jo) = .true.
                  exit
                enddo ! jpr

                if ( conect(jo) ) then
                  numh(io)      = numh(io) +1
                  mInd          = listhptr(io) + numh(io)
                  listh( mInd ) = jo
                  if (set_xijo) xijo(1:3,mInd) = xij(1:3,jnat)
                endif
              enddo ! jo
            enddo ! jnat
          enddo ! ipr

          ! Restore conect array for next orbital io
          do jc = 1, numh(io)
            jo = listh(listhptr(io) + jc)
            conect(jo) = .false.
          enddo
        enddo ! io
      enddo !ia
#ifdef MPI
    else ! Parallel excecution
      ! We use here both prim_idx and prim_com, which were set up previously.

      do ia = 1, nua
        call mneighb( cell, rmax, na, xa, ia, 0, nna )

        do io = lasto(ia-1) +1, lasto(ia)
          call GlobalToLocalOrb( io, Node, Nodes, iio )
          if ( iio < 1 ) cycle
          ioa = iphorb(io)
          numh(iio) = 0

          do ipr = lastpr(ia-1) +1, lastpr(ia)
            ipra = iprimit(ipr)

            if ( prim_com(ipr) == 0 ) then ! Local primitive
              call GlobalToLocalPrim( ipr, Node, Nodes, iipr )
              prim_n(1:nprS) = 0
              do jc = 1, numMp(iipr)
                mInd = listMptrp(iipr) + jc
                jpr  = listMp(mInd)
                prim_n(jpr) = mInd
              enddo ! jc
            else if ( prim_com(ipr) > 0 ) then
              iipr = prim_idx(ipr)
              ! Primitive local to other nodes
              prim_n(1:nprS) = 0
              do jc = 1, extern_pr%num(iipr)
                mInd = extern_pr%ptr(iipr) + jc
                jpr  = extern_pr%lst(mInd)
                prim_n(jpr) = mInd
              enddo ! jc
            else
              cycle
            endif

            do jnat = 1, nna
              ja = jna(jnat)

              do jo = lasto(ja-1) +1, lasto(ja)
                if ( conect(jo) ) cycle
                joa = iphorb(jo)

                ! Two orbitals are connected if at least two primitives
                ! (one from each) are connected.
                do jpr = lastpr(ja-1) +1, lastpr(ja)
                  mInd = prim_n(jpr)
                  if ( mInd == 0 ) cycle

                  jpra = iprimit(jpr)
                  conect(jo) = .true.
                  exit
                enddo ! jpr

                if ( conect(jo) ) then
                  numh(iio)     = numh(iio) +1
                  mInd          = listhptr(iio) + numh(iio)
                  listh( mInd ) = jo
                  if (set_xijo) xijo(1:3,mInd) = xij(1:3,jnat)
                endif
              enddo ! jo
            enddo ! jnat
          enddo ! ipr

          ! Restore conect array for next orbital io
          do jc = 1, numh(iio)
            jo = listh(listhptr(iio) + jc)
            conect(jo) = .false.
          enddo
        enddo ! io
      enddo !ia
      call de_alloc(prim_idx, 'prim_idx', 'hsparse_contracted')
      call de_alloc(prim_com, 'prim_com', 'hsparse_contracted')
#endif
    endif

    ! Here we check for diagonal folding separately.
    do ia = 1, nua
      call mneighb( cell, rmax, na, xa, ia, 0, nna )

      do io = lasto(ia-1) +1, lasto(ia)
        call GlobalToLocalOrb( io, Node, Nodes, iio )
        if ( iio < 1 ) cycle

        ! We set up a reverse lookup array for orbitals
        prim_n(1:noS) = 0
        do jc = 1, numh(iio)
          jo         = listh(listhptr(iio) + jc)
          prim_n(jo) = jc
        enddo

        do jnat = 1, nna
          ja = jna(jnat)

          do jo = lasto(ja-1) +1, lasto(ja)
            connected = ( prim_n(jo) /= 0 )

            if ( connected ) then
              if ( conect(jo) ) then
                folding = .true.
                if ( io == indxuo(jo) ) diagonal_folding = .true.

                if ( ( debug ) .and. (nprints <= 20) )  then
                  print "(a,2i6,a)", 'WARNING: orbital pair ', io, indxuo(jo),&
                                      ' is multiply connected'
                  nprints = nprints + 1
                endif
              else
                conect(jo) = .true.
              endif
            endif
          enddo ! jo
        enddo ! jnat

        do jc = 1, numh(iio)
          jo = listh(listhptr(iio) + jc)
          conect(jo) = .false.
        enddo
      enddo ! io
    enddo ! ia

    call de_alloc( prim_n    , 'prim_n'  , 'hsparse_contracted' )
    call de_alloc( listhtmp  , 'listhtmp', 'hsparse_contracted' )
    call de_alloc( conect    , 'conect'  , 'hsparse_contracted' )

    !     Initialize listsc
    call listsc_init( nsc, nuotot )
    ! Deallocate local arrays
    call reset_neighbour_arrays()

    call timer( 'hsparse_contracted', 2 )
  end subroutine hsparse_contracted

  subroutine hsparse_primitive( negl, cell, nsc, na, isa, xa, &
                                lastpr, iprimit, ikbour )
    !! We set up the primitive orbital sparsity arrays.
    !!
    ! Input:
    !   negl        : Neglect interactions between non-overlaping orbitals.
    !   cell(3,3)   : Supercell vectors CELL(IXYZ,IVECT).
    !   nsc(3)      : Num. of unit cells in each supercell direction.
    !   na          : Number of atoms in supercell.
    !   isa(na)     : Species index of each atom.
    !   xa(3,na)    : Atomic positions in cartesian coordinates.
    !   lastpr(0:na): Last primitive index of each atom.
    !   iprimit(no) : Primitive index of each primitive in its atoms.
    !   ikbour(nkb) : Indicates whether we have primitive orbitals in
    !                 range for a given KB projector.
    use alloc         , only : re_alloc, de_alloc
    use atmfuncs      , only : rcut, noprims, nkbfis
    use atm_types     , only : nspecies, species_info, species
    use contract_basis, only : numMp, listMp, listMptrp, maxnMp
    use dftu_specs    , only : switch_dftu
    use listsc_module , only : listsc_init_pr
    use neighbour     , only : jna=>jan, xij, r2ij, maxna=>maxnna, &
                                mneighb, reset_neighbour_arrays
    use parallel      , only : Node, Nodes
    use parallelsubs  , only : GetNodePrims, GlobalToLocalPrim
    use precision     , only : dp
    use radial        , only : rad_func
    use sorting       , only : order, ordvec, iorder

    implicit none
    logical, intent(in)  :: negl
      !! Neglect interactions between non-overlaping orbitals.
    integer, intent(in)  :: nsc(3)
      !! Number of unit cells in each supercell direction.
    real(dp),intent(in)  :: cell(3,3)
      !! Supercell vectors CELL(IXYZ,IVECT).
    integer, intent(in)  :: na
      !! Number of atoms in supercell.
    integer, intent(in)  :: isa(na)
      !! Species index of each atom.
    real(dp),intent(in)  :: xa(3,na)
      !! Atomic positions in cartesian coordinates.
    integer, intent(in)  :: lastpr(0:na)
      !! Last primitive index of each atom.
    integer, intent(in)  :: iprimit(:)
      !! Primitive index of each primitive in its atoms.
    logical, intent(out) :: ikbour(:)
      !! Indicates whether we have primitive orbitals in range for a
      !! given KB projector.

    external :: timer
    real(dp), parameter  :: tol = 1.0d-8   ! tolerance

    real(dp), allocatable :: rkbmax(:)          ! maximum KB radius of each species
    real(dp), allocatable :: rorbmax(:)         ! maximum ORB radius of each species
    real(dp), allocatable :: rdftumax(:)        ! maximum LDA+U radius of each species
    real(dp), allocatable :: rmax_projectors(:) ! maximum projector radius of each species

    integer :: maxnkb  = 500  ! max no. of atoms with KB projectors which
                              ! overlap another atom's orbitals.
    integer  :: ia, is, ipra, iprim, ind, inkb, iiprim, ikb,   &
                ja, js, jpra, jprim, jnat, jb, nna, nnkb, nua, &
                ka, ks, kna, ncells, npr, nuprtot, nuprim, npri

    real(dp) :: rci, rcj, rck, rij, rik, rjk, rmaxkb, rmaxo, rmaxdftu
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
      do iprim = 1, noprims(is)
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
    call mneighb( cell, rmax, na, xa, 0, 0, nna )

    numMp(:)          = 0
    conec_prim(1:npr) = .false.
    ikbour(:)         = .false.
    listhptmp(1:npr)  = 0

    ! Find number of non-zeros in H
    do ia = 1, nua ! atoms in unit cell
      ! Find neighbour atoms within maximum range
      call mneighb( cell, rmax, na, xa, ia, 0, nna )
      call re_alloc( index, 1, maxna, 'index', 'hsparse_primitive' )

      ! Order neighbours in a well defined way
      call ordvec( tol,  3, nna, xij, index )
      call iorder( jna,  1, nna, index )
      call order ( r2ij, 1, nna, index )

      is = isa(ia)

      ! To be used in nlefsm. Mark atoms whose KB
      ! projectors overlap this process's base orbitals
      npri = noprims(is)
      do kna = 1, nna
        ka   = jna(kna)
        rik  = sqrt( r2ij(kna) )
        ks   = isa(ka)

        do iprim = 1, npri
          rci = rcut(is, iprim)
          if ( rik < (rkbmax(ks) + rci) ) then
            ikbour(ka) = .true.
            exit
          endif
        enddo
      enddo

      do iprim = lastpr(ia-1)+1, lastpr(ia) ! Loop over primitives
        call GlobalToLocalPrim( iprim, Node, Nodes, iiprim )
        if (iiprim < 1) cycle

        ipra = iprimit(iprim)
        rci  = rcut(is,ipra)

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
        enddo ! jnat

        ! Restore conect array for primitives
        do jb = 1, numMp(iiprim)
          jprim = listhptmp(jb)
          conec_prim(jprim) = .false.
        enddo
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
      call mneighb( cell, rmax, na, xa, ia, 0, nna )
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
        enddo ! j atom

        ! Restore conec array for primitives.
        do jb = 1, numMp(iiprim)
          jprim = listMp(listMptrp(iiprim) + jb)
          conec_prim(jprim) = .false.
        enddo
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
end module contract_hsparse

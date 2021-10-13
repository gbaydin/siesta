!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module nlefsm_primit_m
  !! This module contains adaptations of nlefsm and nlefsm_SO_off to the
  !! primitive orbitals adding matrix contributions due to VKB interactions.
  use precision, only : dp

  implicit none
  public :: nlefsm_prim
  public :: nlefsm_prim_SO_off
  private

contains

  subroutine nlefsm_prim( scell, nua, na, isa, xa, maxnM, lastkb, lastpr, &
                          iphKB, iprimit, numM, listMptr, listM, H0 )
    !! Calculates non-local (NL) pseudopotential contribution to hamiltonian
    !! matrix elements in the primitive basis space.
    ! Adapted from nlefsm.
    !
    ! Input:
    !   scell(3,3)   : Supercell vectors SCELL(IXYZ,IVECT).
    !   nua          : Number of atoms in unit cell.
    !   na           : Number of atoms in supercell.
    !   isa(na)      : Species index of each atom.
    !   xa(3,na)     : Atomic positions in cartesian coordinates.
    !   maxnM        : First dimension of H and listM.
    !   lastkb(0:na) : Position of last KB projector of each atom.
    !   lastpr(0:na) : Position of last primitive orbital of each atom.
    !   iphKB(nokb)  : Index of each KB projector in its atom,
    !                  where nokb=lastkb(na).
    !   iprimit(npr) : Primitive orbital index of each orbital in its atom,
    !                  where npr=lastpr(na).
    !   numM(nuo)    : Number of nonzero elements of each row of the
    !                  hamiltonian matrix.
    !   listMptr(nuo): Pointer to the start of each row (-1) of the
    !                  hamiltonian matrix.
    !   listM(maxnM) : Nonzero hamiltonian-matrix element column
    !                  indexes for each matrix row.
    ! Input/Output:
    !   H0(maxnM)    : Non-local Hamiltonian (added to input H).
    use alloc       , only : re_alloc, de_alloc
    use atmfuncs    , only : rcut, epskb, orb_gindex, kbproj_gindex, nkbfis, &
                              noprims
    use atm_types   , only : nspecies
    use atomlist    , only : in_kb_orb_u_range
    use chemical    , only : is_floating
    use m_new_matel , only : new_matel
    use neighbour   , only : iana=>jan, r2ki=>r2ij, xki=>xij, mneighb, &
                              reset_neighbour_arrays
    use parallel    , only : Node, Nodes
    use parallelsubs, only : GetNodePrims, LocalToGlobalPrim, GlobalToLocalPrim
    use precision   , only : dp

    implicit none
    real(dp), intent(in)    :: scell(3,3)
      !! Supercell vectors SCELL(IXYZ,IVECT).
    integer,  intent(in)    :: na
      !! Number of atoms in supercell.
    integer,  intent(in)    :: nua
      !! Number of atoms in unit cell.
    real(dp), intent(in)    :: xa(3,na)
      !! Atomic positions in cartesian coordinates.
    integer,  intent(in)    :: isa(na)
      !! Species index of each atom.
    integer,  intent(in)    :: maxnM
      !! First dimension of H and listM.
    integer,  intent(in)    :: lastkb(0:na)
      !! Position of last KB projector of each atom.
    integer,  intent(in)    :: lastpr(0:na)
      !! Position of last primitive orbital of each atom
    integer,  intent(in)    :: iphKB(*)
      !! Index of each KB projector in its atom.
    integer,  intent(in)    :: iprimit(*)
      !! Primitive orbital index of each orbital in its atom.
    integer,  intent(in)    :: numM(*)
      !! Number of nonzero elements of each row of the Hamiltonian matrix.
    integer,  intent(in)    :: listMptr(*)
      !! Pointer to the start of each row (-1) of the Hamiltonian matrix.
    integer,  intent(in)    :: listM(maxnM)
      !! Pointer to the start of each row (-1) of the Hamiltonian matrix.
    real(dp), intent(inout) :: H0(maxnM)
      !! Non-local Hamiltonian (added to input H).

    ! maxno  = maximum number of basis orbitals overlapping a KB projector
    ! This should be estimated beforehand, to avoid checks,
    ! or a "guard" region implemented for a single check at the end
    integer, save ::  maxno = 500

    external :: timer
    integer  :: ia, ikb, ina, ind, ino, io, iio, ioa, is, ix, ig, &
                j, jno, jo, ka, ko, koa, ks, nna, nno, no, nuo, kg, &
                nuotot, maxkba, natoms_k_over, max_nno_used
    logical  :: within
    real(dp) :: epsk, rki, rmax, rmaxkb, rmaxo, Sik, Sjk

    integer , dimension(:)    , pointer :: iano, iono
    logical , dimension(:)    , pointer :: listed, listedall
    real(dp), dimension(:)    , pointer :: Vi
    real(dp), dimension(:,:)  , pointer :: Ski, xno
    real(dp), dimension(:,:,:), pointer :: grSki
    real(dp), dimension(:)    , allocatable :: rorbmax, rkbmax

    call timer( 'nlefsm_prim', 1 )

    ! Find maximum range and maximum number of KB projectors
    maxkba = 0
    allocate( rorbmax(nspecies), rkbmax(nspecies) )
    do is = 1, nspecies
      rorbmax(is) = 0.0_dp ! Species orbital range
      do io = 1, noprims(is)
        rorbmax(is) = max( rorbmax(is), rcut(is,io) )
      enddo

      io = nkbfis(is)      ! Species KB range
      rkbmax(is) = 0.0_dp
      do ikb = 1, io
        rkbmax(is) = max( rkbmax(is), rcut(is,-ikb) )
      enddo

      maxkba = max( maxkba, io )
    enddo
    rmaxo  = maxval( rorbmax(1:nspecies) )
    rmaxkb = maxval( rkbmax(1:nspecies)  )

    ! Calculate max extend
    rmax = rmaxo + rmaxkb

    ! Initialize arrays Di and Vi only once
    no = lastpr(na)
    nuotot = lastpr(nua)
    call GetNodePrims( nuotot, Node, Nodes, nuo )

    ! Allocate local memory
    nullify( Vi )
    call re_alloc( Vi, 1, no, 'Vi', 'nlefsm_prim' )
    Vi(1:no) = 0.0_dp

    nullify( listed )
    call re_alloc( listed, 1, no, 'listed', 'nlefsm_prim' )
    listed(1:no) = .false.

    nullify( listedall )
    call re_alloc( listedall, 1, no, 'listedall', 'nlefsm_prim' )
    listedall(1:no) = .false.

    ! Make list of all orbitals needed for this node
    do io = 1, nuo
      ! we need this process's orbitals...
      call LocalToGlobalPrim( io, Node, Nodes, iio )
      listedall(iio) = .true.

      ! ... and those with which they interact
      do j = 1, numM(io)
        jo = listM( listMptr(io) + j )
        listedall(jo) = .true.
      enddo
    enddo

    ! Allocate local arrays that depend on saved parameters
    nullify( iano )
    call re_alloc( iano, 1, maxno, 'iano', 'nlefsm_prim' )
    nullify( iono )
    call re_alloc( iono, 1, maxno, 'iono', 'nlefsm_prim' )
    nullify( xno )
    call re_alloc( xno, 1,      3, 1, maxno, 'xno', 'nlefsm_prim' )
    nullify( Ski )
    call re_alloc( Ski, 1, maxkba, 1, maxno, 'Ski', 'nlefsm_prim' )
    nullify( grSki )
    call re_alloc( grSki, 1, 3, 1, maxkba, 1, maxno, 'grSki', 'nlefsm_prim' )

    ! Initialize neighbour sub.
    call mneighb( scell, rmax, na, xa, 0, 0, nna )

    ! Loop on atoms with KB projectors. All processes will be doing this loop
    ! over atoms. This is one reason for non-scalability.
    ! And what happens if there is no supercell? How do we count
    ! out-of-unit-cell interactions?
    ! ... they are automatically accounted for, in the same way as the Hmu_nu
    ! terms themselves.

    natoms_k_over = 0
    max_nno_used  = 0
    do ka = 1, na
      ! Only the atoms within the proper distance of a unit cell orbital (in
      ! our process) should be considered, not the whole supercell.

      if (.not. in_kb_orb_u_range(ka)) cycle
      ks = isa(ka)

      ! cycle also if ghost-orbital species...
      if (is_floating(ks)) cycle

      ! Find neighbour atoms
      call mneighb( scell, rmax, na, xa, ka, 0, nna )

      nno = 0
      do ina = 1, nna
        rki = sqrt(r2ki(ina))
        ia  = iana(ina)
        is  = isa(ia)

        ! Early exit if too far. This duplicates the test in hsparse.
        if ( rki - rkbmax(ks) - rorbmax(is) > 0.d0 ) cycle

        ! Loop over orbitals close enough to overlap
        ! We only calculate those orbitals in this MPI task.
        do io = lastpr(ia-1)+1, lastpr(ia)
          if ( .not. listedall(io) ) cycle
          ioa = iprimit(io)
          ig  = orb_gindex(is,ioa)

          ! Find if orbital is within range, using rkbmax(ks).
          within = ( (rki - rkbmax(ks)) < rcut(is,ioa) )
          if ( .not. within ) cycle

          ! Find overlap between neighbour orbitals and KB projectors
          if ( nno == maxno ) then
            maxno = maxno + 10
            call re_alloc( iano, 1, maxno, 'iano', 'nlefsm_prim', .true. )
            call re_alloc( iono, 1, maxno, 'iono', 'nlefsm_prim', .true. )
            call re_alloc( xno , 1,      3, 1, maxno, 'xno', &
                            'nlefsm_prim', .true. )
            call re_alloc( Ski , 1, maxkba, 1, maxno, 'Ski', &
                            'nlefsm_prim', .true. )
            call re_alloc( grSki, 1, 3, 1, maxkba, 1, maxno, 'grSki', &
                            'nlefsm_prim', .true. )
          endif

          nno = nno + 1  ! Update number of overlaps to keep
          iono(nno) = io
          iano(nno) = ia
          do ix = 1, 3
            xno(ix,nno) = xki(ix,ina)
          enddo

          ! For each overlap family we keep the individual KB-orb
          ! matrix elements. This will store some zeros sometimes,
          ! as some of the KBs might not actually overlap. We could
          ! re-check the distances... but it's not worth it, as then
          ! we would have different numbers of matrix elements for
          ! different orbitals, and the bookeeping would get messy.

          ikb = 0
          do ko = lastkb(ka-1)+1, lastkb(ka)
            koa = iphKB(ko)
            ikb = ikb + 1

            kg = kbproj_gindex(ks,koa)
            call new_MATEL( 'S', kg, ig, xki(1:3,ina), Ski(ikb,nno), &
                            grSki(1:3,ikb,nno) )
          enddo
        enddo ! loop over orbitals
      enddo ! loop over neighbor atoms

      ! Now we check which of the overlaps of our atom's KB's involve
      ! two orbitals: one in the unit cell, and handled by our process,
      ! and the other unrestricted
      max_nno_used = max( max_nno_used, nno )
      do ino = 1,nno    ! loop over overlaps
        ia = iano(ino)
        if ( ia > nua ) cycle  ! We want the 1st orb to be in the unit cell

        ! Note that if ia is in the unit cell, io is <= nuo,
        ! so that this call makes sense
        io = iono(ino)
        call GlobalToLocalPrim( io, Node, Nodes, iio )
        if ( iio == 0 ) cycle

        !  Scatter filter of desired matrix elements
        do j = 1,numM(iio)
          ind = listMptr(iio) + j
          jo  = listM(ind)
          listed(jo) = .true.
        enddo

        ! Find matrix elements with other neighbour orbitals
        ! Note that several overlaps might contribute to the
        ! same matrix element, hence the additions below (H)

        do jno = 1, nno
          jo = iono(jno)
          ! Check whether there is H_io_jo...
          if ( .not. listed(jo) ) cycle

          ! Loop on KB projectors again. Note that ikb and ko run
          ! in step. ko is only needed for the Epskb factor.
          ! maybe we can store it with the value of the projector.
          ikb = 0
          do ko = lastkb(ka-1)+1, lastkb(ka)
            ikb    = ikb + 1
            koa    = iphKB(ko)
            epsk   = epskb(ks,koa)
            Sik    = Ski(ikb,ino)
            Sjk    = Ski(ikb,jno)
            Vi(jo) = Vi(jo) + epsk * Sik * Sjk
          enddo
        enddo ! loop over second orbitals

        ! Pick up contributions to H and restore Di and Vi
        do j = 1, numM(iio)
          ind = listMptr(iio) + j
          jo  = listM(ind)

          H0(ind) = H0(ind) + Vi(jo)

          Vi(jo)     = 0.0d0
          listed(jo) = .false.
        enddo
      enddo ! loop over 1st orbitals

      natoms_k_over = natoms_k_over + 1
    enddo ! loop over atoms holding KB projectors

    if ( Node == 0 ) then
      ! For future diagnostics, currently only the root process outputs info
      write(6,"(a,2i8)") "No. of atoms with KB's overlaping orbs in proc 0."&
                        &" Max # of overlaps:", natoms_k_over, max_nno_used
    endif

    call reset_neighbour_arrays()
    call de_alloc( grSki    , 'grSki'    , 'nlefsm_prim' )
    call de_alloc( Ski      , 'Ski'      , 'nlefsm_prim' )
    call de_alloc( xno      , 'xno'      , 'nlefsm_prim' )
    call de_alloc( iono     , 'iono'     , 'nlefsm_prim' )
    call de_alloc( iano     , 'iano'     , 'nlefsm_prim' )
    call de_alloc( listedall, 'listedall', 'nlefsm_prim' )
    call de_alloc( listed   , 'listed'   , 'nlefsm_prim' )
    call de_alloc( Vi       , 'Vi'       , 'nlefsm_prim' )
    deallocate( rkbmax, rorbmax )

    call timer( 'nlefsm_prim', 2 )
  end subroutine nlefsm_prim


  subroutine nlefsm_prim_SO_off( scell, nua, na, isa, xa, maxnM, lastkb, &
                                 lastpr, iphKB, iprimit, numM, listMptr, &
                                 listM, H0, H0_off, ill_defined_sr_so_split )
    !! nlefsm_SO_off calculates the KB elements to the total Hamiltonian (including the
    !! SO contribution) when Off-Site Spin Orbit is included in the calculation.
    !! Calculates non-local (NL) pseudopotential contribution to Hamiltonian
    !! matrix elements. And adapted from nlefsm_SO_off.
    !
    ! Input:
    !   scell(3,3)             : Supercell vectors SCELL(IXYZ,IVECT).
    !   nua                    : Number of atoms in unit cell.
    !   na                     : Number of atoms in supercell.
    !   isa(na)                : Species index of each atom.
    !   xa(3,na)               : Atomic positions in cartesian coordinates.
    !   maxnM                  : First dimension of H and listM.
    !   lastkb(0:na)           : Position of last KB projector of each atom.
    !   lastpr(0:na)           : Position of last primitive orbital of each atom.
    !   iphKB(nokb)            : Index of each KB projector in its atom,
    !                            where nokb=lastkb(na).
    !   iprimit(npr)           : Primitive orbital index of each orbital in its atom,
    !                            where npr=lastpr(na).
    !   numM(nuo)              : Number of nonzero elements of each row of the
    !                            hamiltonian matrix.
    !   listMptr(nuo)          : Pointer to the start of each row (-1) of the
    !                            hamiltonian matrix.
    !   listM(maxnM)           : Nonzero hamiltonian-matrix element column
    !                            indexes for each matrix row.
    ! Input/Output:
    !   H0(maxnM)              : NL Hamiltonian (added to input H)
    !   H0_off(maxnM,1)        : NL off-site Hamiltonian (added to input H)
    !   ill_defined_sr_so_split: Indicates whether we have an ill defined
    !                            split for debugging purposes.
    use alloc         , only : re_alloc, de_alloc
    use atmfuncs      , only : rcut, orb_gindex, kbproj_gindex, epskb
    use atm_types     , only : species_info, species
    use atomlist      , only : in_kb_orb_u_range
    use chemical      , only : is_floating
    use m_new_matel   , only : new_matel
    use neighbour     , only : iana=>jan, r2ki=>r2ij, xki=>xij, &
                                mneighb, reset_neighbour_arrays
    use parallel      , only : Node, Nodes
    use parallelsubs  , only : GetNodePrims, LocalToGlobalPrim, GlobalToLocalPrim
    use siesta_options, only : split_sr_so

    implicit none
    real(dp), intent(in)       :: scell(3,3)
      !! Supercell vectors SCELL(IXYZ,IVECT).
    integer,  intent(in)       :: na
      !! Number of atoms in supercell.
    integer,  intent(in)       :: nua
      !! Number of atoms in unit cell.
    real(dp), intent(in)       :: xa(3,na)
      !! Atomic positions in cartesian coordinates.
    integer,  intent(in)       :: isa(na)
      !! Species index of each atom.
    integer,  intent(in)       :: maxnM
      !! First dimension of H and listM.
    integer,  intent(in)       :: lastkb(0:na)
      !! Position of last KB projector of each atom.
    integer,  intent(in)       :: lastpr(0:na)
      !! Position of last primitive orbital of each atom
    integer,  intent(in)       :: iphKB(*)
      !! Index of each KB projector in its atom.
    integer,  intent(in)       :: iprimit(*)
      !! Primitive orbital index of each orbital in its atom.
    integer,  intent(in)       :: numM(*)
      !! Number of nonzero elements of each row of the Hamiltonian matrix.
    integer,  intent(in)       :: listMptr(*)
      !! Pointer to the start of each row (-1) of the Hamiltonian matrix.
    integer,  intent(in)       :: listM(maxnM)
      !! Pointer to the start of each row (-1) of the Hamiltonian matrix.
    real(dp), intent(inout)    :: H0(maxnM)
      !! Non-local Hamiltonian (added to input H).
    complex(dp), intent(inout) :: H0_off(maxnM,4)
      !! Non-local off-site Hamiltonian (added to input H).
    logical    , intent(out)   :: ill_defined_sr_so_split
      !! Indicates whether we have an ill defined split for debugging purposes.

    external ::   timer

    ! maxno  = maximum number of basis orbitals overlapping a KB projector
    integer, save ::  maxno = 2000

    integer  :: ia, ikb, ina, ind, ino, io, iio, ioa, is, ig,  &
                kg, j, jno, jo, ka, ko, koa, ks, nkb, nna, nno, no, nuo, nuotot,&
                maxkba, l, koa1, koa2
    logical  :: within
    real(dp) :: rki, rmax, rmaxkb, rmaxo, epsk(2), Vit, Vit_saved

    complex(dp) :: V_sot(2,2)
    type(species_info), pointer :: spp

    integer    , dimension(:)    , pointer :: iano, iono
    logical    , dimension(:)    , pointer :: listed, listedall
    real(dp)   , dimension(:)    , pointer :: Vi ! This is Vion
    real(dp)   , dimension(:,:)  , pointer :: Ski, xno
    real(dp)   , dimension(:,:,:), pointer :: grSki
    complex(dp), dimension(:,:,:), pointer :: V_so(:,:,:)

    call timer( 'nlefsm_prim_SO_off', 1 )

    ! Find maximum range
    rmaxo  = 0.0d0
    rmaxkb = 0.0d0
    do ia = 1,na
      is = isa(ia)
      do ikb = lastkb(ia-1)+1,lastkb(ia)
        ioa    = iphKB(ikb)
        rmaxkb = max( rmaxkb, rcut(is,ioa) )
      enddo
      do io = lastpr(ia-1)+1,lastpr(ia)
        ioa   = iprimit(io)
        rmaxo = max( rmaxo, rcut(is,ioa) )
      enddo
    enddo
    rmax = rmaxo + rmaxkb

    no     = lastpr(na)
    nuotot = lastpr(nua)
    call GetNodePrims( nuotot, Node, Nodes, nuo )

    ! Initialize arrays Di and Vi only once
    nullify( Vi ) ! This is Vion
    call re_alloc( Vi, 1, no, 'Vi', 'nlefsm_prim_SO_off' )
    Vi(1:no) = 0.0_dp

    nullify( listed )
    call re_alloc( listed, 1, no, 'listed', 'nlefsm_prim_SO_off' )
    listed(1:no) = .false.

    nullify( listedall )
    call re_alloc( listedall, 1, no, 'listedall', 'nlefsm_prim_SO_off' )
    listedall(1:no) = .false.

    allocate( V_so(2,2,no) )

    ! Make list of all orbitals needed for this node
    do io = 1,nuo
      call LocalToGlobalPrim( io, Node, Nodes, iio )
      listedall(iio) = .true.
      do j = 1,numM(io)
        jo = listM(listMptr(io)+j)
        listedall(jo) = .true.
      enddo
    enddo

    ! Find maximum number of KB projectors of one atom = maxkba
    maxkba = 0
    do ka = 1,na
      nkb = lastkb(ka) - lastkb(ka-1)
      maxkba = max( maxkba, nkb )
    enddo

    ! Allocate local arrays that depend on saved parameters
    nullify( iano )
    call re_alloc( iano, 1, maxno, 'iano', 'nlefsm_prim_SO_off' )
    nullify( iono )
    call re_alloc( iono, 1, maxno, 'iono', 'nlefsm_prim_SO_off' )
    nullify( xno )
    call re_alloc( xno , 1,      3, 1, maxno, 'xno', 'nlefsm_prim_SO_off' )
    nullify( Ski )
    call re_alloc( Ski , 1, maxkba, 1, maxno, 'Ski', 'nlefsm_prim_SO_off' )
    nullify( grSki )
    call re_alloc( grSki, 1, 3, 1, maxkba, 1, maxno, 'grSki', &
                   'nlefsm_prim_SO_off' )

    ! Initialize neighbour subroutine
    call mneighb( scell, rmax, na, xa, 0, 0, nna )

    ill_defined_sr_so_split = .false.

    ! Loop on atoms with KB projectors
    do ka = 1, na              ! Supercell atoms
      ! Use info from hsparse to remove "far" atoms, as in nlefsm
      if ( .not. in_kb_orb_u_range(ka) ) cycle
      ks = isa(ka)             ! Species index of atom ka
      if ( is_floating(ks) ) cycle
      nkb = lastkb(ka) - lastkb(ka-1) ! number of KB projs of atom ka

      ! Find neighbour atoms and orbitals
      call mneighb( scell, rmax, na, xa, ka, 0, nna )

      Ski(:,:) = 0.0_dp
      nno      = 0
      iano(:)  = 0
      iono(:)  = 0
      do ina = 1, nna  ! Neighbour atoms
        ia  = iana(ina) ! Atom index of ina (the neighbour to ka)
        is  = isa(ia)   ! Specie index of atom ia
        rki = sqrt(r2ki(ina)) ! Square distance

        do io = lastpr(ia-1)+1, lastpr(ia) ! Orbitals of atom ia
          if ( .not. listedall(io) ) cycle

          ioa = iprimit(io)  ! Orbital index of orbital io in neighbour atom ina
          ig  = orb_gindex(is,ioa)

          ! Find if orbital is within range
          within = .false.
          do ko = lastkb(ka-1)+1, lastkb(ka)
            koa = iphKB(ko)
            if ( rki < (rcut(is,ioa) + rcut(ks,koa)) ) within = .true.
          enddo

          ! Find overlap between neighbour orbitals and KB projectors
          if ( .not. within ) cycle
          if (nno == maxno) then
            maxno = maxno + 100
            call re_alloc( iano, 1, maxno, 'iano', 'nlefsm_prim_SO_off', &
                           .true. )
            call re_alloc( iono, 1, maxno, 'iono', 'nlefsm_prim_SO_off', &
                           .true. )
            call re_alloc( xno, 1,      3, 1, maxno,'xno', &
                           'nlefsm_prim_SO_off', .true.)
            call re_alloc( Ski, 1, maxkba, 1, maxno, 'Ski', &
                           'nlefsm_prim_SO_off', .true. )
            call re_alloc( grSki, 1, 3, 1, maxkba, 1, maxno, 'grSki', &
                           'nlefsm_prim_SO_off', .true. )
          endif

          nno = nno + 1  ! Number of neighbour orbitals
          iono(nno) = io ! io orbital of atom ina (neighbour to ka)
          iano(nno) = ia ! atom index of the neighbour ina
          xno(1:3,nno) = xki(1:3,ina)
          ikb = 0
          do ko = lastkb(ka-1)+1,lastkb(ka) ! Generic positions of kb's
            ikb = ikb + 1
            koa = iphKB(ko)            ! koa = -ikb
            kg  = kbproj_gindex(ks,koa)

            call new_MATEL( 'S', kg, ig, xki(1:3,ina), Ski(ikb,nno), &
                            grSki(1:3,ikb,nno) )
          enddo
        enddo ! neighbour AO
      enddo ! neighbour atoms

      ! Loop on neighbour orbitals
      do ino = 1, nno
        io = iono(ino)
        ia = iano(ino)

        call GlobalToLocalPrim( io, Node, Nodes, iio )

        if ( iio < 1 ) cycle
        if ( ia > nua ) cycle

        ! Scatter filter of desired matrix elements
        do j = 1, numM(iio)
          jo = listM(listMptr(iio) + j)
          listed(jo) = .true.
        enddo

        ! Loading V_ion/V_so
        Vi(1:no) = 0.0_dp
        V_so(1:2,1:2,1:no) = cmplx(0.0d0, 0.0d0, kind = dp)

        ! Find matrix elements with other neighbour orbitals
        do jno = 1, nno
          jo = iono(jno)
          if ( .not. listed(jo) ) cycle

          ! Loop on KB projectors
          ko  = lastkb(ka-1)
          KB_loop: do
            koa = -iphKB(ko+1)
            spp => species(ks)
            l = spp%pj_l(koa)

            ! Compute Vion
            if ( l == 0 ) then
              epsk(1)   = epskb(ks,koa)
              Vit_saved = epsk(1) * Ski(koa,ino) * Ski(koa,jno)

              if ( split_sr_so ) then
                Vit = Vit_saved
              else
                ! Move 'ionic' part to V_so diagonal
                V_so(1,1,jo) = V_so(1,1,jo) + Vit_saved
                V_so(2,2,jo) = V_so(2,2,jo) + Vit_saved
                Vit = 0.0_dp
              endif
              Vi(jo) = Vi(jo) + Vit
              ko     = ko + 1

            ! Compute Vion from j+/-1/2 and V_so
            else  ! l /= 0
              koa1    = -iphKB(ko+1)         ! First proj of l-1/2 block
              koa2    = -iphKB(ko+2*(2*l+1)) ! Last proj of l+1/2 block
              epsk(1) = epskb(ks,koa1)
              epsk(2) = epskb(ks,koa2)

              if ( epsk(1) * epsk(2) < 0 ) ill_defined_sr_so_split = .true.

              call calc_Vj_offsiteSO( l, epsk, Ski(koa1:koa2,ino),        &
                              Ski(koa1:koa2,jno), grSki(:,koa1:koa2,ino), &
                              Vit, V_sot, split_sr_so )
              Vi(jo) = Vi(jo) + Vit
              V_so(1:2,1:2,jo) = V_so(1:2,1:2,jo) + V_sot(1:2,1:2)

              ko = ko + 2 * (2 * l + 1)    ! Point to next group of l-/+ 1/2 blocks
            endif
            if ( ko >= lastkb(ka) ) exit KB_loop
          enddo KB_loop
        enddo ! jno orbitals

        ! Pick up contributions to H and restore Di and Vi
        do j = 1,numM(iio)
          ind = listMptr(iio)+j
          jo  = listM(ind)
          H0(ind) = H0(ind) + Vi(jo)
          H0_off(ind,1) = H0_off(ind,1) + V_so(1,1,jo)
          H0_off(ind,2) = H0_off(ind,2) + V_so(2,2,jo)
          H0_off(ind,3) = H0_off(ind,3) + V_so(1,2,jo)
          H0_off(ind,4) = H0_off(ind,4) + V_so(2,1,jo)

          ! Careful with this Vi()
          Vi(jo)     = 0.0d0
          listed(jo) = .false.
        enddo
      enddo     ! ino AOs
    enddo       ! atoms with KB projectors loop

    call reset_neighbour_arrays()
    call de_alloc( grSki    , 'grSki'    , 'nlefsm_prim_SO_off' )
    call de_alloc( Ski      , 'Ski'      , 'nlefsm_prim_SO_off' )
    call de_alloc( xno      , 'xno'      , 'nlefsm_prim_SO_off' )
    call de_alloc( iono     , 'iono'     , 'nlefsm_prim_SO_off' )
    call de_alloc( iano     , 'iano'     , 'nlefsm_prim_SO_off' )
    call de_alloc( listedall, 'listedall', 'nlefsm_prim_SO_off' )
    call de_alloc( listed   , 'listed'   , 'nlefsm_prim_SO_off' )
    call de_alloc( Vi       , 'Vi'       , 'nlefsm_prim_SO_off' )
    deallocate( V_so )

    call timer( 'nlefsm_prim_SO_off', 2 )
  end subroutine nlefsm_prim_SO_off

  subroutine calc_Vj_offsiteSO( l, epskb, Ski, Skj, grSki, &
                                V_ion, V_so, split_sr_so )
    !! Evaluates:
    !!
    !!    <i|V_NL|j>, where V_NL= Sum_{j,mj} |V,j,mj><V,j,mj|
    !!
    !! Constructs the NL operator from the l+/- 1/2 information, which
    !! is passed in two blocks. Hence the re-dimensioning of the dummy
    !! arguments:
    !!      Ski(-l:l,2) means that there are '2' blocks of 2l+1 values
    !!      and so on.
    !! The two epskb values correspond to the l-1/2 and l+1/2 blocks,
    !! respectively (all the projectors in a block have the same value).
    !!
    !! On output, V_so and V_sr (V_ion) are separated, unless split_sr_so
    !! is false. The force contributions are not separated.
    implicit none
    integer     , intent(in)  :: l
    real(dp)    , intent(in)  :: epskb(2)
    real(dp)    , intent(in)  :: Ski(-l:l,2)
    real(dp)    , intent(in)  :: Skj(-l:l,2)
    real(dp)    , intent(in)  :: grSki(3,-l:l,2)
    logical     , intent(in)  :: split_sr_so
    real(dp)    , intent(out) :: V_ion
    complex(dp) , intent(out) :: V_so(2,2)


    integer     :: J, ij, imj, m, is, facpm
    real(dp)    :: aj, amj, al, a2l1, fac, facm, epskpm, V_iont, cp, cm

    real(dp)    :: cg(2*(2*l+1),2)
    complex(dp) :: u(-l:l,-l:l)
    complex(dp) :: SVi(2), SVj(2), grSVi(3,2)
    external :: die

    ! Set constants and factors
    al   = dble(l)
    a2l1 = dble( 2*l+1 )

    ! Load Flash Gordon (Clebsch-Gordan) coefficients; cg(J,+-)
    ! NOTE that this code will not work for l=0, since in this case
    ! there is a single j subspace (j=0.5)
    if ( l == 0 ) call die("Code in calc_Vj_offsiteSO does not work for l=0")

    J = 0; cg(:,:) = 0.0_dp

    ! ij ranges over the two j subspaces
    ! The loop could have used: 'do ik = -1,1,2' for easier reading
    do ij = 1, 2
      aj = al + (2 * ij -3) * 0.5d0        ! j(ij=1)=l-1/2; j(ij=2)=l+1/2

      ! This way of computing a sign is very fragile. Better below (and integer)
      ! facpm= (-1.0d0)**(aj-al-0.5d0)
      ! +/- sign: j=l-1/2: (-1)**(-1)=-1 ;  j = l+1/2: (-1)**0 = 1
      facpm = 2 * ij - 3

      do imj = 1, nint(2*aj)+1  ! Degeneracy for j: 2j+1. Safe nint as aj is always half integer
        amj = -aj + (imj-1)     ! mj value: -j, -j+1, ..., j-1, j
        J   = J+1               ! Combined (j,mj) index  (great notation!)
        cp  = sqrt( (al +0.5d0 + amj) / a2l1 )
        cm  = sqrt( (al +0.5d0 - amj) / a2l1 )

        if ( ij == 1 ) then
          cg(J,1) =  cm*facpm ! <j-|up>
          cg(J,2) =  cp       ! <j-|down>
        else
          cg(J,1) =  cp*facpm ! <j+|up>
          cg(J,2) =  cm       ! <j+|down>
        endif
      enddo
    enddo

    ! Ski(M)= <l,M|i> ; Si(m)= <l,m|i> = u(m,-M)*Ski(-M) + u(m,M)*Ski(M)
    fac    = 1.0d0 / sqrt(2.0d0)
    u(:,:) = cmplx(0.0d0, 0.0d0, dp)
    u(0,0) = cmplx(1.0d0, 0.0d0, dp)
    do m =  1, l
      facm     =  fac*(-1.0d0)**m
      u(-m,+M) =  cmplx(1.0d0, 0.0d0, dp) * fac
      u(-m,-M) =  cmplx(0.0d0, 1.0d0, dp) * fac
      u(+m,+M) =  cmplx(1.0d0, 0.0d0, dp) * facm
      u(+m,-M) = -cmplx(0.0d0, 1.0d0, dp) * facm
    enddo

    ! Load V_so
    V_so = cmplx(0.0d0,0.0d0,dp)
    J    = 0

    do ij = 1, 2
      aj = al + (2*ij-3)*0.5d0        ! j value

      do imj = 1, nint(2*aj)+1       ! Degeneracy for j
        amj = -aj + imj-1            ! mj value
        J   = J+1                    ! Combined (j,mj) index
        SVi(1:2) = cmplx(0.0d0, 0.0d0, dp)
        SVj(1:2) = cmplx(0.0d0, 0.0d0, dp)
        grSVi(1:3,1:2)= cmplx(0.0d0, 0.0d0, dp)

        do is = 1, 2  ! spin loop
          ! select correct m. Safe nint as amj is always a half-integer
          m = nint(amj+0.5d0)                ! down => m=mj+1/2
          if ( is == 1 ) m = nint(amj-0.5d0) ! up   => m=mj-1/2

          if ( abs(m) <= l ) then
            SVi(is) = Ski(+M,ij) * u(+m,M)
            SVj(is) = Skj(+M,ij) * u(+m,M)
            grSVi(1:3,is) = grSki(1:3,+M,ij) * u(+m,M)

            if ( m /= 0 ) then
              SVi(is) = SVi(is) + Ski(-M,ij) * u(+m,-M)
              SVj(is) = SVj(is) + Skj(-M,ij) * u(+m,-M)
              grSVi(1:3,is) = grSVi(1:3,is) + grSki(1:3,-M,ij) * u(+m,-M)
            endif
            SVi(is) = SVi(is) * cg(J,is)
            SVj(is) = SVj(is) * cg(J,is)

            grSVi(1:3,is) = grSVi(1:3,is) * cg(J,is)
          endif
        enddo ! is

        ! Note that these involve just one epskb at a time.

        ! up-up = <i,+|V,J><V,J|j,+>
        V_so(1,1)  = V_so(1,1)  + SVi(1) * epskb(ij) * conjg(SVj(1))
        ! down-down = <i,-|V,J><V,J|j,->
        V_so(2,2)  = V_so(2,2)  + SVi(2) * epskb(ij) * conjg(SVj(2))
        ! up-down = <i,+|V,J><V,J|j,->
        V_so(1,2)  = V_so(1,2)  + SVi(1) * epskb(ij) * conjg(SVj(2))
        ! down-up= <i,-|V,J><V,J|j,+>
        V_so(2,1)  = V_so(2,1)  + SVi(2) * epskb(ij) * conjg(SVj(1))
      enddo ! mj
    enddo ! ij

    ! Debugging
    if ( abs( V_so(1,2) + conjg(V_so(2,1)) ) > 1.0d-4 ) then
      write(6,'(a,2f12.6)') 'V_so(1,2)=', V_so(1,2)
      write(6,'(a,2f12.6)') 'V_so(2,1)=', V_so(2,1)
      call die('calc_Vj_LS: ERROR')
    endif

    if ( split_sr_so ) then
      ! Attempt to get SR and SO parts of the total lj non-local contribution
      ! (Note that there is an extra contribution to SR coming from l=0, computed
      ! directly in the caller routine)

      ! This is some kind of average, following Hemstreet, of the l+/- 1/2
      ! components. (In contrast to Hamann's more involved procedure)

      !  v_sr = ( (l+1) v_j+ + l v_j- ) / (2l+1)
      !  and the v_j+ and v_j- are "square roots" of the KB projectors

      !!  epskpm = sqrt( epskb(1)*epskb(2) ) ! This sqrt should be guarded with an abs()
      !!  epskpm = sign(epskpm,epskb(1))   ! The value of epskpm with the sign of epskb(1) WHY?

      ! This is the only acceptable solution from symmetry arguments
      ! (and within the fragility of the approach)
      epskpm  = sqrt( abs( epskb(1) * epskb(2) ) )
      if ( epskb(1) * epskb(2) > 0 ) then
        ! same sign
        epskpm  = epskpm * sign( 1.0_dp, epskb(1) )
      else
        ! different sign: this possibility was not taken into account in previous versions,
        ! and probably implies that the Hemstreet ansatz is ill-defined
        ! We now flag this as a warning (logic in caller) instead of accepting this heuristic blindly.
        epskpm  = - epskpm
      endif

      V_ion = 0.0d0
      do M = -l, l
        V_iont = ( l    * l     * Ski(M,1) * epskb(1) * Skj(M,1) &
                 + (l+1)* (l+1) * Ski(M,2) * epskb(2) * Skj(M,2) &
                 + l    * (l+1) * Ski(M,1) * epskpm   * Skj(M,2) &
                 + l    * (l+1) * Ski(M,2) * epskpm   * Skj(M,1) ) / (a2l1 * a2l1)
        V_ion = V_ion + V_iont
      enddo

      !---- substract out V_ion from V_so
      V_so(1,1) = V_so(1,1) - cmplx(1.0d0, 0.0d0, dp) * V_ion
      V_so(2,2) = V_so(2,2) - cmplx(1.0d0, 0.0d0, dp) * V_ion
    else
      !---- Keep all the NL contribution in V_so
      V_ion = 0.0_dp
    endif
  end subroutine calc_Vj_offsiteSO

end module nlefsm_primit_m

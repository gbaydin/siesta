!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module cont_phirphi
  !! Contracted < Phi | r | Phi > 
  !!
  !! This module contains adaptations of routines phirphi and phirphi_opt used
  !! in the calculation of optical properties.
  !!
  !! Please see the original implementations for further detail, the main
  !! change here involves the setup of a "primitive data" calculation, followed
  !! by the contraction itself into the contracted orbitals.
  !!
  !! Basically, new_MATEL operations are done over the primitives and then
  !! those results are contracted using the appropriate coefficients.
contains

  subroutine phirphi_cont( nua, na, nuo, no, scell, xa, rmaxo, maxnh, lasto, iphorb, &
                           isa, numh, listhptr, listh, dk, S )
    !! This is the contracted version of phirphi, adapted from phirphi.F.
    !! Finds the matrix elements of the dk*r between basis orbitals, where dk is a
    !! given vector and r is the position operator.
    !!
    !! S_a,b(R_a,R_b) = 0.5*( <phi_a(r-R_a)|dk*(r-R_b)|phi_b(r-R_b)>
    !!                     +  <phi_b(r-R_b)|dk*(r-R_a)|phi_a(r-R_a)> )
    !!
    ! Input:
    !   nua          : Number of atoms in unit cell.
    !   na           : Number of atoms in supercell.
    !   nuo          : Number of basis orbitals in unit cell.
    !   no           : Number of basis orbitals.
    !   scell(3,3)   : Supercell vectors SCELL(IXYZ,IVECT).
    !   xa(3,na)     : Atomic positions in cartesian coordinates.
    !   rmaxo        : Maximum cutoff for atomic orbitals.
    !   maxnh        : First dimension of listh.
    !   lasto(0:na)  : Last orbital index of each atom.
    !   iphorb(no)   : Orbital index of each orbital in its atom.
    !   isa(na)      : Species index of each atom.
    !   numh(nuo)    : Number of nonzero elements of each row
    !                  of the overlap matrix.
    !   listhptr(nuo): Pointer to the start of each row
    !                  of the overlap matrix.
    !   listh(maxnh) : Column indexes of the nonzero elements
    !                  of each row of the overlap matrix.
    !   dk(3)        : Vector in k-space.
    ! Output:
    !   S(maxnh)     : Sparse overlap matrix.
    use alloc         , only : re_alloc, de_alloc
    use atmfuncs      , only : rcut, orb_gindex, noprims, nofis
    use contract_basis, only : cont_coef
    use parallel      , only : Node, Nodes
    use parallelsubs  , only : GlobalToLocalOrb
    use precision     , only : dp
    use neighbour     , only : jna=>jan, xij, r2ij, mneighb, &
                               reset_neighbour_arrays
    use m_new_matel   , only : new_matel

    implicit none
    integer, intent(in)     :: maxnh
      !! First dimension of listh.
    integer, intent(in)     :: na
      !! Number of atoms in supercell.
    integer, intent(in)     :: no
      !! Number of orbitals in supercell.
    integer, intent(in)     :: nua
      !! Number of atoms in unit cell.
    integer, intent(in)     :: nuo
      !! Number of orbitals in unit cell.
    integer, intent(in)     :: iphorb(no)
      !! Orbital index of each orbital in its atom.
    integer, intent(in)     :: isa(na)
      !! Species index of each atom.
    integer, intent(in)     :: lasto(0:na)
      !! Last orbital index of each atom.
    integer, intent(in)     :: listh(maxnh)
      !! Column indexes of the nonzero elements of each row of
      !! the overlap matrix.
    integer, intent(in)     :: listhptr(nuo)
      !! Pointer to the start of each row of the overlap matrix.
    integer, intent(in)     :: numh(nuo)
      !! Number of nonzero elements of each row of the overlap matrix.
    real(dp), intent(in)    :: scell(3,3)
      !! Supercell vectors SCELL(IXYZ,IVECT).
    real(dp), intent(in)    :: rmaxo
      !! Maximum cutoff for atomic orbitals.
    real(dp), intent(in)    :: dk(3)
      !! Vector in k-space.
    real(dp), intent(in)    :: xa(3,na)
      !! Atomic positions in cartesian coordinates.
    real(dp), intent(inout) :: S(maxnh)
      !! Sparse overlap matrix.

    integer  :: ia, io, ioa, is, ig, ipr, npri, ind, iio, &
                ja, jo, joa, js, jg, jpr, nprj, jn, nnia
    real(dp) :: grSij(3), rij, Sij, xinv(3), ccoef_i
    real(dp), pointer     :: Si(:)
    real(dp), allocatable :: prim_terms(:,:)
    real(dp), parameter   :: tiny = 1.0D-9

    call timer( 'phirphi_cont', 1 )

    ! Initialise neighbour arrays.
    call mneighb( scell, 2.0_dp*rmaxo, na, xa, 0, 0, nnia )

    ! Si contains the overlap between orbital I and all of the
    ! other orbitals J. It is thus reset in every step of the loop
    ! over orbitals io, after the results are stored in S.
    nullify( Si )
    call re_alloc( Si, 1, no, 'Si', 'phirphi_cont' )
    Si(1:no) = 0.0_dp

    do ia = 1, nua
      is = isa(ia)

      ! Calculate neighnours. Then neighbour data such as
      ! jna and rij are taken directly form module variables.
      call mneighb( scell, 2.0_dp*rmaxo, na, xa, ia, 0, nnia )
      npri = noprims(is)

      do io = lasto(ia-1)+1, lasto(ia)
        call GlobalToLocalOrb( io, Node, Nodes, iio )
        if ( iio < 1 ) cycle
        ioa = iphorb(io)

        do jn = 1, nnia
          ja   = jna(jn)
          js   = isa(ja)
          rij  = sqrt( r2ij(jn) )
          nprj = noprims(js)
          xinv(1:3) = -xij(1:3,jn)

          ! We first calculate the terms between the PRIMITVES
          ! of atom ia and atom ja.
          allocate( prim_terms(npri,nprj) )

          do ipr = 1, npri
            ig  = orb_gindex(is,ioa)

            do jpr = 1, nprj
              prim_terms(ipr,jpr) = 0.0_dp

              if ( (rcut(is,ipr) + rcut(js,jpr)) < rij ) cycle
              jg = orb_gindex(js,joa)

              if ( abs(dk(1)) > tiny ) then
                call new_MATEL('X', ig, jg, xij(1:3,jn), Sij, grSij )
                prim_terms(ipr,jpr) = prim_terms(ipr,jpr) + 0.5_dp * Sij * dk(1)

                call new_MATEL('X', jg, ig, xinv, Sij, grSij )
                prim_terms(ipr,jpr) = prim_terms(ipr,jpr) + 0.5_dp * Sij * dk(1)
              endif

              if ( abs(dk(2)) > tiny ) then
                call new_MATEL('Y', ig, jg, xij(1:3,jn), Sij, grSij )
                prim_terms(ipr,jpr) = prim_terms(ipr,jpr) + 0.5_dp * Sij * dk(2)

                call new_MATEL('Y', jg, ig, xinv, Sij, grSij )
                prim_terms(ipr,jpr) = prim_terms(ipr,jpr) + 0.5_dp * Sij * dk(2)
              endif

              if ( abs(dk(3)) > tiny ) then
                call new_MATEL('Z', ig, jg, xij(1:3,jn), Sij, grSij )
                prim_terms(ipr,jpr) = prim_terms(ipr,jpr) + 0.5_dp * Sij * dk(3)

                call new_MATEL('Z', jg, ig, xinv, Sij, grSij )
                prim_terms(ipr,jpr) = prim_terms(ipr,jpr) + 0.5_dp * Sij * dk(3)
              endif
            enddo ! ipr
          enddo ! jpr

          ! After calculating the primitive overlap terms, we then
          ! contract them using the contraction coefficients for orbitals jo
          ! and io.
          do jo =  lasto(ja-1)+1, lasto(ja)
            joa = iphorb(jo)
            Sij = 0.0_dp

            do ipr = 1, npri
              ccoef_i = cont_coef(is,ioa,ipr)

              do jpr = 1, nprj
                Sij = Sij + ccoef_i*cont_coef(js,joa,jpr) * prim_terms(ipr,jpr)
              enddo
            enddo

            Si(jo) = Sij
          enddo ! jo

          ! Deallocate array for use on the next atom.
          deallocate( prim_terms )
        enddo ! jn

        do jn = 1, numh(iio)
          ind    = listhptr(iio) + jn
          jo     = listh(ind)
          S(ind) = Si(jo)
          Si(jo) = 0.0_dp
        enddo
      enddo ! io
    enddo ! ia

    call reset_neighbour_arrays( )
    call de_alloc( Si, 'Si', 'phirphi_cont' )

    call timer( 'phirphi_cont', 2 )
  end subroutine phirphi_cont

  subroutine phirphi_opt_cont( nua, na, nuo, no, scell, xa, maxnh, lasto, &
                               lastkb, iphorb, iphKB, isa, numh, listhptr,&
                               listh, dk, matrix, Sp )
    ! Routine behaviour depends on the value of the single-character input
    ! variable "matrix".
    ! If matrix is 'R':
    !   Finds the matrix elements of the dk*r between basis orbitals, where dk
    !   is a given vector and r is the position operator, or the momentum
    !   operator plus a correction due to the non-local potential in the case
    !   of an infinite solid:
    !
    !        S_a,b(R_a,R_b) = <phi_a(r-R_a-t_a)|dk*r|phi_b(r-R_b-t_b)>
    !
    !   Being R_a and R_b lattice vectors, and t_a and t_b the coordinates of
    !   atoms a and b in the unit cell.
    !
    ! If matrix is 'P':
    !   Finds the matrix elements of the -i*dk*p (i.e. minus dk dot gradient )
    !   between basis orbitals, phi_a(r-R_a) and phi_b(r-R_b), where dk is a
    !   given vector and p is the momentum operator, a correction must be
    !   included due to the use of non-local pseudoptentials:
    !
    !     VNL = |f(r-R_c)> <f(r'-R_c)|
    !
    !     S_a,b(R_a,R_b) = - 2i* < phi_a(r-R_a-t_a) | dk*p | phi_b(r-R_b-t_b) >
    !                          + < phi_a(r-R_a-t_a) | f(r-R_c) >
    !                          * < f(r'-R_c) | dk*(r'-R_c) | phi_b(r'-R_b-t_b) >
    !                          - < phi_a(r-R_a-t_a) | dk*(r-R_c) | f(r-R_c) >
    !                          * < f(r'-R_c) | phi_b(r'-R_b-t_b) >
    !
    !   The factor of two in front of dk*p is related to the use of Ry and
    !   Bohr instead of Ha and Ry. The factor will be canceled out afterwards
    !   when we divide by (E_i-E-j), the energy denominator.
    !
    ! In this routine, the main calculation loop is basically repeated (with
    ! small modifications nevertheless) in the case of matrix = 'P'.
    !
    ! Input:
    !   nua         : Number of atoms in unit cell.
    !   na          : Number of atoms in supercell.
    !   nuo         : Number of basis orbitals in unit cell.
    !   no          : Number of basis orbitals in super cell.
    !   scell(3,3)  : Supercell vectors SCELL(IXYZ,IVECT).
    !   xa(3,na)    : Atomic positions in cartesian coordinates.
    !   maxnh       : First dimension of listh.
    !   lasto(0:na) : Last orbital index of each atom.
    !   lastkb(0:na): Last KB projector index of each atom.
    !   iphorb(no)  : Orbital index of each orbital in its atom.
    !   iphKB(nokb) : KB proj. index of each KB proj. in its atom.
    !   isa(na)     : Species index of each atom.
    !   numh(nuo)   : Number of nonzero elements of each row of the overlap
    !                 matrix.
    !   listh(maxnh): Column indexes of the nonzero elements of each row of
    !                 the overlap matrix.
    !   dk(3)       : Vector in k-space.
    !   matrix      : 'R' -> for molecules or atoms, the matrix elements of
    !                        the position operator are calculated.
    !                 'P' -> for solids, the matrix elements of the momentum
    !                        operator are calculated.
    ! Output:
    !   Sp(maxnh)   : Sparse overlap matrix.
    use alloc         , only : re_alloc, de_alloc
    use atmfuncs      , only : epskb, lofio, mofio, rcut, rphiatm, &
                               orb_gindex, kbproj_gindex, noprims, &
                               nkbfis
    use contract_basis, only : cont_coef, rcut_contracted
    use m_new_matel   , only : new_matel
    use neighbour     , only : jna=>jan, xij, r2ij, mneighb, &
                               reset_neighbour_arrays
    use parallel      , only : Node, Nodes
    use parallelsubs  , only : GlobalToLocalOrb, LocalToGlobalOrb
    use precision     , only : dp
    use sys           , only : die

    implicit none

    integer        , intent(in)   :: maxnh
      !! First dimension of listh.
    integer        , intent(in)   :: na
      !! Number of atoms in supercell.
    integer        , intent(in)   :: no
      !! Number of orbitals in supercell.
    integer        , intent(in)   :: nua
      !! Number of atoms in unit cell.
    integer        , intent(in)   :: nuo
      !! Number of orbitals in unit cell.
    integer        , intent(in)   :: iphorb(no)
      !! Orbital index of each orbital in its atom.
    integer        , intent(in)   :: iphKB(*)
      !! Index of each KB projector in its atom.
    integer        , intent(in)   :: isa(na)
      !! Species index of each atom.
    integer        , intent(in)   :: lasto(0:na)
      !! Last orbital index of each atom.
    integer        , intent(in)   :: lastkb(0:na)
      !! Last KB projector index of each atom.
    integer        , intent(in)   :: listh(maxnh)
      !! Column indexes of the nonzero elements of each row of
      !! the overlap matrix.
    integer        , intent(in)   :: listhptr(nuo)
      !! Pointer to the start of each row of the overlap matrix.
    integer        , intent(in)   :: numh(nuo)
      !! Number of nonzero elements of each row of the overlap matrix.
    real(dp)        , intent(in)  :: scell(3,3)
      !! Supercell vectors SCELL(IXYZ,IVECT).
    real(dp)        , intent(in)  :: rmaxo
      !! Maximum cutoff for atomic orbitals.
    real(dp)        , intent(in)  :: dk(3)
      !! Vector in k-space.
    real(dp)        , intent(in)  :: xa(3,na)
      !! Atomic positions in cartesian coordinates.
    character(len=1), intent(in)  :: matrix
      !! 'R' -> for molecules or atoms, the matrix elements of
      !!        the position operator are calculated.
      !!
      !! 'P' -> for solids, the matrix elements of the momentum
      !!        operator are calculated.
    real(dp)        , intent(out) :: Sp(maxnh)
      !! Sparse overlap matrix.

    external :: intgry, intyyr
    integer  :: ia, iio, ind, io, ioa, is, ja, jn, jo, joa, js, nnia, ka,  &
                ikb, ina, ino, jno, ko, koa, ks, ig, jg, kg, nkb, nna, nno,&
                ilm1, ilm2, npoints, ir, npri, nprj, ipr, jpr, nkba
    logical  :: within, need_atm
    real(dp) :: grSij(3), rij, Sij, xinv(3), sum, epsk, grSki(3), rki, &
                rmax, rmaxkb, rmaxo, Sik, Sjk, Sikr, Sjkr, dintg2(3),  &
                dint1, dint2, dintgmod2, dintg1(3), dintgmod1, phi1,   &
                phi2, dphi1dr, dphi2dr, Sir0, r, sumSki(2), ccoef_i

    integer , pointer, save :: iano(:), iono(:)
    logical , pointer, save :: listed(:), needed(:)
    real(dp), pointer, save :: Si(:), Ski(:,:,:), Vi(:)
    real(dp), allocatable   :: pSki(:,:,:)
    integer , save      :: maxkba = 25, maxno = 1000
    real(dp), parameter :: dx = 0.01_dp, tiny = 1.0d-9

    call timer( 'phirphi_opt_cont', 1 )

    if ( (matrix /= 'P') .and. (matrix /= 'R') ) &
      call die( 'phirphi_opt_cont: matrix only can take values R or P' )

    nullify( listed, needed, Si, Vi, iano, iono, Ski )

    call re_alloc( listed, 1, no   , 'listed', 'phirphi_opt_cont' )
    call re_alloc( needed, 1, no   , 'needed', 'phirphi_opt_cont' )
    call re_alloc( Si,     1, no   , 'Si'    , 'phirphi_opt_cont' )
    call re_alloc( Vi,     1, no   , 'Vi'    , 'phirphi_opt_cont' )
    call re_alloc( iano,   1, maxno, 'iano'  , 'phirphi_opt_cont' )
    call re_alloc( iono,   1, maxno, 'iono'  , 'phirphi_opt_cont' )
    call re_alloc( Ski, 1, 2, 1, maxkba, 1, maxno, 'Ski', 'phirphi_opt_cont' )

    Sp(1:maxnh) = 0.0_dp

    ! Find maximum range
    rmaxo  = 0.0_dp
    rmaxkb = 0.0_dp
    do ia = 1, na
      is = isa(ia)
      do ikb = lastkb(ia-1)+1, lastkb(ia)
        ioa    = iphKB(ikb)
        rmaxkb = max( rmaxkb, rcut(is,ioa) )
      enddo
      do io = lasto(ia-1)+1, lasto(ia)
        ioa   = iphorb(io)
        rmaxo = max( rmaxo, rcut(is,ioa) )
      enddo
    enddo
    rmax = rmaxo + rmaxkb

    ! Correction due to the non-locality of the potential have to be
    ! calculated for the momentum operator matrix elements
    if ( matrix == 'P' ) then

      ! Initialize these arrays only once, then we reset them
      ! within the loops.
      do jo = 1, no
        Vi(jo)     = 0.0_dp
        listed(jo) = .false.
        needed(jo) = .false.
      enddo

      ! Find out which orbitals are needed on this node
      do iio = 1, nuo
        call LocalToGlobalOrb( iio, Node, Nodes, io )
        needed(io) = .true.
        do jpr = 1, numh(iio)
          ind = listhptr(iio) + jpr
          jo  = listh(ind)
          needed(jo) = .true.
        enddo
      enddo

      ! Loop on atoms with KB projectors
      do ka = 1, na
        ks  = isa(ka)
        nkb = lastkb(ka) - lastkb(ka-1)

        if ( nkb > maxkba ) then
          maxkba = nkb + 10
          call re_alloc( Ski, 1, 2, 1, maxkba, 1, maxno, copy = .true., &
                         name = 'Ski', routine = 'phirphi_opt_cont' )
        endif

        call mneighb( scell, rmax, na, xa, ka, 0, nna )

        ! Find neighbouring orbitals
        nno = 0
        do ina = 1,nna
          ia  = jna(ina)
          is  = isa(ia)
          rki = sqrt(r2ij(ina))

          ! We first check if we need any orbital from this atom,
          ! since doing the primitive < k | i > terms might be
          ! costly.
          need_atm = .false.
          do io = lasto(ia-1)+1, lasto(ia)
            if ( needed(io) ) then
              need_atm = .true.
              exit
            endif
          enddo
          if ( .not. need_atm ) cycle

          ! We then calculate the primitive terms < i | k >
          ! (stored in pSki(1,k,i)) and the terms < i | R | k >
          ! (storing them on pSki(2,k,i)).
          npri = noprims(is)
          nkba = nkbfis(ks)
          allocate( pSki(2, nkba, npri) )
          pSki(:,:,:) = 0.0_dp
          xinv(1:3)   = - xij(1:3,ina)

          do ipr = 1, npri
            ig = orb_gindex(is,ipr)

            do koa = 1, nkba
              kg = kbproj_gindex(ks,-koa)
              call new_MATEL('S', ig, kg, xinv, pSki(1,koa,ipr), grSki)

              sum = 0.0_dp
              if ( abs(dk(1)) > tiny ) then
                call new_MATEL( 'X', ig, kg, xinv, Sik, grSki )
                sum = sum + Sik * dk(1)
              endif
              if ( abs(dk(2)) > tiny ) then
                call new_MATEL( 'Y', ig, kg, xinv, Sik, grSki )
                sum = sum + Sik * dk(2)
              endif
              if ( abs(dk(3)) > tiny ) then
                call new_MATEL( 'Z', ig, kg, xinv, Sik, grSki )
                sum = sum + Sik * dk(3)
              endif
              pSki(2,koa,ipr) = sum
            enddo
          enddo

          ! After calculating the primitives, we proceed to contract
          ! the previous results to obtain the terms between projector
          ! ka and orbital io.
          do io = lasto(ia-1)+1, lasto(ia)
            if ( .not. needed(io) ) cycle

            call GlobalToLocalOrb( io, Node, Nodes, iio)
            ioa = iphorb(io)

            ! Find if orbital is within range
            within = .false.
            do koa = 1, nkba
              if ( rki < (rcut_contracted(is) + rcut(ks,-koa)) ) then
                within = .true.
                exit
              endif
            enddo
            if ( .not. within ) cycle

            ! Then we calculate the overlap between neighbouring orbitals
            ! and KB projectors.
            nno = nno + 1
            if ( nno > maxno ) then
              maxno = nno + 500
              call re_alloc( iano, 1, maxno, copy = .true., name = 'iano', &
                              routine = 'phirphi_opt_cont' )
              call re_alloc( iono, 1, maxno, copy = .true., name = 'iono', &
                              routine = 'phirphi_opt_cont' )
              call re_alloc( Ski, 1, 2, 1, maxkba, 1, maxno, copy = .true.,&
                              name = 'Ski', routine = 'phirphi_opt_cont' )
            endif

            iono(nno) = io
            iano(nno) = ia
            ikb = 0
            do koa = 1, nkba
              ikb = ikb + 1
              kg  = kbproj_gindex(ks,-koa)

              ! The contraction itself.
              sumSki(:) = 0.0_dp
              do ipr = 1, npri
                ccoef_i = cont_coef(ia, ioa, ipr)

                sumSki(1) = sumSki(1) + pSki(1,koa,ipr) * ccoef_i
                sumSki(2) = sumSki(2) + pSki(2,koa,ipr) * ccoef_i
              enddo
              Ski(1,ikb,nno) = sumSki(1)
              Ski(2,ikb,nno) = sumSki(2)
            enddo ! ko
          enddo ! io

          deallocate( pSki )
        enddo ! ina

        ! Loop on neighbour orbitals
        do ino = 1, nno
          io = iono(ino)
          call GlobalToLocalOrb( io, Node, Nodes, iio )

          if ( iio < 1 ) cycle
          ia = iano(ino)
          if ( ia > nua ) cycle

          ! Scatter filter of desired matrix elements
          do jpr = 1, numh(iio)
            ind = listhptr(iio) + jpr
            jo  = listh(ind)
            listed(jo) = .true.
          enddo

          ! Find matrix elements with other neighbour orbitals
          do jno = 1, nno
            jo = iono(jno)

            if ( .not. listed(jo) ) cycle

            ikb = 0
            do ko = lastkb(ka-1)+1,lastkb(ka)
              ikb    = ikb + 1
              koa    = iphKB(ko)
              epsk   = epskb(ks,koa)
              Sik    = Ski(1,ikb,ino)
              Sikr   = Ski(2,ikb,ino)
              Sjk    = Ski(1,ikb,jno)
              Sjkr   = Ski(2,ikb,jno)
              Vi(jo) = Vi(jo) + epsk * (Sik * Sjkr - Sikr * Sjk)
            enddo
          enddo

          ! Pick up contributions to H and restore Di and Vi
          do jpr = 1, numh(iio)
            ind        = listhptr(iio) + jpr
            jo         = listh(ind)
            Sp(ind)    = Sp(ind) + Vi(jo)
            Vi(jo)     = 0.0_dp
            listed(jo) = .false.
          enddo

        enddo ! ino
      enddo ! ka
    endif ! matrix == P

    ! Initialize neighb subroutine
    call mneighb( scell, 2.0_dp*rmaxo, na, xa, 0, 0, nnia )
    Si(1:no) = 0.0_dp

    do ia = 1, nua
      is   = isa(ia)
      npri = noprims(is)
      call mneighb( scell, 2.0_dp*rmaxo, na, xa, ia, 0, nnia )

      do io = lasto(ia-1)+1, lasto(ia)
        call GlobalToLocalOrb( io, Node, Nodes, iio )

        if ( iio < 1 ) cycle
        ioa = iphorb(io)
        ig  = orb_gindex(is,ioa)

        do jn = 1, nnia
          xinv(1:3) = - xij(1:3,jn)
          ja   = jna(jn)
          js   = isa(ja)
          nprj = noprims(js)
          rij  = sqrt( r2ij(jn) )

          ! Here we do the same as before: first, obtain the primitive
          ! terms (now between primitives i and j) storing them on
          ! pSki. We will contract them later.
          allocate( pSki(1,npri,nprj) )
          do ipr = 1, npri
            ig = orb_gindex(is,ipr)

            do jpr = 1, nprj
              jg = orb_gindex(js,jpr)
              pSki(1,ipr,jpr) = 0.0_dp

              if ( (rcut(is,ipr) + rcut(js,jpr)) < rij ) cycle

              if ( matrix == 'R' ) then
                call new_MATEL('X', jg, ig, xinv, Sij, grSij )
                sumSki(1) = Sij * dk(1)

                call new_MATEL('Y', jg, ig, xinv, Sij, grSij )
                sumSki(1) = sumSki(1) + Sij * dk(2)

                call new_MATEL('Z', jg, ig, xinv, Sij, grSij )
                sumSki(1) = sumSki(1) + Sij * dk(3)

                call new_MATEL('S', ig, jg, xij(1:3,jn), Sij, grSij )
                sumSki(1) = sumSki(1) + Sij * ( xa(1,ia) * dk(1) + &
                             xa(2,ia) * dk(2) + xa(3,ia) * dk(3) )


              else
                if ( rij < tiny ) then
                  ! Perform the direct computation of the matrix element
                  ! of the momentum within the same atom.

                  ilm1 = lofio(is,ioa)**2 + lofio(is,ioa) + mofio(is,ioa) + 1
                  ilm2 = lofio(is,joa)**2 + lofio(is,joa) + mofio(is,joa) + 1
                  call intgry( ilm1, ilm2, dintg2 )
                  call intyyr( ilm1, ilm2, dintg1 )

                  dintgmod1 = dintg1(1)**2 + dintg1(2)**2 + dintg1(3)**2
                  dintgmod2 = dintg2(1)**2 + dintg2(2)**2 + dintg2(3)**2
                  Sir0 = 0.0_dp

                  if ( (dintgmod2 > tiny) .or. (dintgmod1 > tiny) ) then
                    dint1   = 0.0_dp
                    dint2   = 0.0_dp
                    npoints = int( max( rcut(is,ioa), rcut(is,joa)) / dx ) + 2

                    do ir = 1, npoints
                      r = dx * ( ir-1 )
                      call rphiatm( is, ioa, r, phi1, dphi1dr )
                      call rphiatm( is, joa, r, phi2, dphi2dr )
                      dint1 = dint1 + dx * phi1 * dphi2dr * r**2
                      dint2 = dint2 + dx * phi1 * phi2 * r
                    enddo

                    ! The factor of two because we use Ry for the Hamiltonian
                    Sir0 = -2.0_dp * ( &
                            dk(1) * (dint1 * dintg1(1) + dint2 * dintg2(1)) + &
                            dk(2) * (dint1 * dintg1(2) + dint2 * dintg2(2)) + &
                            dk(3) * (dint1 * dintg1(3) + dint2 * dintg2(3)) )
                  endif ! dintgmods > tiny
                  sumSki(1) = Sir0
                else
                  ! Matrix elements between different atoms are taken from the
                  ! gradient of the overlap. The factor of two is because we
                  ! use Ry for the Hamiltonian

                  call new_MATEL( 'S', ig, jg, xij(1:3,jn),Sij, grSij )
                  sumSki(1) = 2.0_dp * &
                          ( grSij(1)*dk(1) + grSij(2)*dk(2) + grSij(3)*dk(3) )
                endif ! rij < tiny
              endif ! matrix = R

              pSki(1,ipr,jpr) = sumSki(1)
            enddo ! primitive j
          enddo   ! primitive i

          ! We contract the previous results to the contracted orbital
          ! space and store the final result in Si(jo).
          do jo = lasto(ja-1)+1, lasto(ja)
            joa = iphorb(jo)

            sumSki(1) = 0.0_dp
            do ipr = 1, npri
              ccoef_i = cont_coef(ia,ioa,ipr)

              do jpr = 1, nprj
                sumSki(1) = sumSki(1) + &
                         ccoef_i * cont_coef(ja,joa,jpr) * pSki(1,ipr,jpr)
              enddo
            enddo
            Si(jo) = sumSki(1)
          enddo ! jo

          deallocate( pSki )
        enddo ! jn

        do jpr = 1, numh(iio)
          ind     = listhptr(iio) + jpr
          jo      = listh(ind)
          Sp(ind) = Sp(ind) + Si(jo)
          Si(jo)  = 0.0_dp
        enddo
      enddo ! io
    enddo ! ia

    call reset_neighbour_arrays( )
    call de_alloc( Ski,    'Ski',    'phirphi_opt_cont' )
    call de_alloc( iono,   'iono',   'phirphi_opt_cont' )
    call de_alloc( iano,   'iano',   'phirphi_opt_cont' )
    call de_alloc( Vi,     'Vi',     'phirphi_opt_cont' )
    call de_alloc( Si,     'Si',     'phirphi_opt_cont' )
    call de_alloc( needed, 'needed', 'phirphi_opt_cont' )
    call de_alloc( listed, 'listed', 'phirphi_opt_cont' )

    call timer('phirphi_opt_cont',2)
  end subroutine phirphi_opt_cont
end module cont_phirphi
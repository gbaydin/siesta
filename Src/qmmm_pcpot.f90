module qmmm_pcpot_m
   !! This module contains subroutines to calculate the potential
   !! due to solvent molecules at each point of the mesh.
   implicit none
   public :: qmmm_pcpot

   private
contains

  subroutine qmmm_pcpot( qmcell, ntpl, ntml, ntm, rhoatm )
    !! Calculates the potential for a set of partial charges.
    !! This subroutine acts as an interface for the main methods of calculation.
    use alloc         , only : re_alloc, de_alloc
    use mesh          , only : meshLim, nsm
    use precision     , only : dp, grid_p
    use qmmm_core     , only : doing_QMMM, qmmm_coulomb_type, &
                               COULOMB_EWALD, COULOMB_REAL_CUTOFF
    use qmmm_structure, only : mm_charges

    implicit none
    integer     , intent(in) :: ntpl
      !! Total number of grid points.
    integer     , intent(in) :: ntml(3)
      !! Number of mesh points along each axis for this node.
    integer     , intent(in) :: ntm(3)
      !! Number of mesh points along each axis.
    real(dp)    , intent(in) :: qmcell(3,3)
      !! Unit cell vectors.
    real(dp)    , intent(in) :: rhoatm(ntpl)
      !! Atomic density matrix, used to fill the potential grid.

    integer :: box_offset(3)

    if ( .not. doing_QMMM() ) return
    if ( mm_charges%n < 1 ) return

    if ( associated( mm_charges%Vpc ) ) &
      call de_alloc( mm_charges%Vpc, 'Vpc', 'qmmm_pcpot' )

    nullify( mm_charges%Vpc )
    call re_alloc( mm_charges%Vpc, 1, ntpl, 'Vpc'     , 'qmmm_pcpot' )

    box_offset(:) = ( meshLim(1,:) -1 ) * nsm

    select case ( qmmm_coulomb_type() )
    case ( COULOMB_EWALD )
      call pcpot_ewald( mm_charges%n, mm_charges%r, mm_charges%pc, qmcell, &
                        ntpl, ntml, ntm, box_offset, rhoatm, mm_charges%Vpc )
    case ( COULOMB_REAL_CUTOFF )
      call pcpot_direct( mm_charges%n, mm_charges%r, mm_charges%pc, qmcell, &
                         ntpl, ntml, ntm, box_offset, rhoatm, mm_charges%Vpc )
    case default
      call de_alloc( mm_charges%Vpc, 'Vpc', 'qmmm_pcpot' )
      call die( "ERROR: qmmm_mmforces - Wrong type of Coulomb interaction." )
    end select
  end subroutine qmmm_pcpot

  subroutine pcpot_direct( na_mm, rmm, pc, qmcell, ntpl, ntml, ntm, box0, &
                           Rho, Vpc )
    !! Calculates the potential using a cut-off scheme.
    use precision     , only : dp, grid_p
    use qmmm_core     , only : density_rcut
    use qmmm_helper   , only : get_lattice_type, pbc_displ_vector
    use qmmm_neighbour, only : num_mmvecs, grid_veclist, grid_nr

    implicit none
    integer     , intent(in)  :: na_mm
      !! Number of MM atoms.
    integer     , intent(in)  :: ntpl
      !! Total number of grid points.
    integer     , intent(in)  :: box0(3)
      !! The starting mesh cell index for this node.
    integer     , intent(in)  :: ntml(3)
      !! Number of mesh points along each axis for this node.
    integer     , intent(in)  :: ntm(3)
      !! Number of mesh points along each axis.
    real(dp)    , intent(in)  :: rmm(3,na_mm)
      !! Atomic positions.
    real(dp)    , intent(in)  :: pc(na_mm)
      !! Atomic (classical) partial charges.
    real(dp)    , intent(in)  :: qmcell(3,3)
      !! Unit cell vectors.
    real(grid_p), intent(in)  :: Rho(ntpl)
      !! Electron density in the grid.
    real(grid_p), intent(out) :: Vpc(ntpl)
      !! Electrostatic potential for the QM region.

    character :: lattice_type
    integer   :: ix, iy, iz, iat, js, icrd, ivec, imesh, ix0, iy0, iz0
    real(dp)  :: ym, xm, zm, dist, rcut_rho2, rcut_rho_A, drij(3), kcell(3,3)

    Vpc(:) = 0.0_grid_p

    if ( num_mmvecs == 0 ) return

    rcut_rho_A = density_rcut()
    rcut_rho2  = rcut_rho_A * rcut_rho_A
    rcut_rho_A = 1.0_dp / rcut_rho_A
    lattice_type = get_lattice_type( qmcell )
    call reclat( qmcell, kcell, 0 )

    ! Loop over the mesh points
    do iz0 = 0, ntml(3) -1
    do iy0 = 0, ntml(2) -1
    do ix0 = 0, ntml(1) -1
      imesh = 1 + ix0 + ntml(1) * iy0 + ntml(1) * ntml(2) * iz0

      ! Only for grid points where there is density of charge
      if ( abs( Rho(imesh) ) > 0.0_dp ) then
        ix = ix0 + box0(1)
        iy = iy0 + box0(2)
        iz = iz0 + box0(3)

        xm = qmcell(1,1) * ix / ntm(1) + qmcell(1,2) * iy / ntm(2) &
           + qmcell(1,3) * iz / ntm(3)
        ym = qmcell(2,1) * ix / ntm(1) + qmcell(2,2) * iy / ntm(2) &
           + qmcell(2,3) * iz / ntm(3)
        zm = qmcell(3,1) * ix / ntm(1) + qmcell(3,2) * iy / ntm(2) &
           + qmcell(3,3) * iz / ntm(3)

        do iat = 1, num_mmvecs ! Loop over MM atoms
          js = grid_veclist(iat)

          if ( lattice_type == 'D' ) then
            drij(1) = xm - rmm(1,js) + grid_nr(1,iat) * qmcell(1,1)
            drij(2) = ym - rmm(2,js) + grid_nr(2,iat) * qmcell(2,2)
            drij(3) = zm - rmm(3,js) + grid_nr(3,iat) * qmcell(3,3)
          else
            drij(1) = xm - rmm(1,js)
            drij(2) = ym - rmm(2,js)
            drij(3) = zm - rmm(3,js)

            do icrd = 1, 3
            do ivec = 1, 3
              drij(icrd) = drij(icrd) + grid_nr(ivec,iat) * qmcell(icrd,ivec)
            enddo
            enddo
          endif
          call pbc_displ_vector( qmcell, kcell, drij )
          dist = drij(1) * drij(1) + drij(2) * drij(2) + drij(3) * drij(3)

          if ( dist > rcut_rho2 ) then
            ! If our density point and point charge are too close,
            ! this might diverge. Thus, we avoid it.
            dist = 1.0_dp / sqrt( dist )
            Vpc(imesh) = Vpc(imesh) + pc(js) * dist
          else
            Vpc(imesh) = Vpc(imesh) + pc(js) * rcut_rho_A
          endif
        enddo ! MM atoms
      endif   ! abs(Rho(imesh)) > 0

    enddo     ! grid X
    enddo     ! grid Y
    enddo     ! grid Z

    ! Change units to Ry
    Vpc(:) = -2.0_grid_p * Vpc(:)
  end subroutine pcpot_direct

  subroutine pcpot_ewald( na_mm, rmm, pc, qmcell, ntpl, ntml, ntm, box0, &
                          Rho, Vpc )
    !! Calculates the potential using the Ewald summation method.
    use alloc         , only : re_alloc, de_alloc
    use precision     , only : dp, grid_p
    use qmmm_core     , only : density_rcut
    use qmmm_ewald_m  , only : qmmm_ewald, smooth_potential
    use qmmm_helper   , only : vec_norm, get_lattice_type, pbc_displ_vector
    use qmmm_neighbour, only : num_mmvecs, grid_veclist, grid_nr
    use sys           , only : die

    implicit none
    integer     , intent(in)  :: na_mm
      !! Number of MM atoms.
    integer     , intent(in)  :: ntpl
      !! Total number of grid points.
    integer     , intent(in)  :: ntml(3)
      !! Number of mesh points along each axis for this node.
    integer     , intent(in)  :: ntm(3)
      !! Number of mesh points along each axis.
    integer     , intent(in)  :: box0(3)
      !! The starting mesh cell index for this node.
    real(dp)    , intent(in)  :: rmm(3,na_mm)
      !! Atomic positions.
    real(dp)    , intent(in)  :: pc(na_mm)
      !! Atomic (classical) partial charges.
    real(dp)    , intent(in)  :: qmcell(3,3)
      !! Unit cell vectors.
    real(grid_p), intent(in)  :: Rho(ntpl)
      !! Electron density in the grid.
    real(grid_p), intent(out) :: Vpc(ntpl)
      !! Electrostatic potential for the QM region.

    character :: lattice_type
    integer   :: ix, iy, iz, iat, js, icrd, ivec, imesh, n1, n2, n3, ix0, iy0, &
                 iz0, n1max, n2max, n3max, Len_to_Mesh_ele, Len_to_Mesh_smth
    real(dp)  :: ym, xm, zm, dist, rcut_rho2, rcut_rho_A, drij(3), &
                 const2, kmod2, const_sin, kr, twopi, krecip(3),   &
                 kcut2, kcell(3,3), Mesh_to_Length, smooth_plus_electrode

    integer , parameter :: ewald_nmax = 20
    real(dp), pointer   :: S_real(:,:,:), S_imag(:,:,:)

    real(dp), external  :: volcel

    Vpc(:) = 0.0_grid_p
    if ( num_mmvecs == 0 ) return
    nullify( S_real, S_imag )
    call re_alloc( S_real, -ewald_nmax, ewald_nmax, -ewald_nmax, ewald_nmax,&
                  -ewald_nmax, ewald_nmax, 'S_real', 'pcpot_ewald' )
    call re_alloc( S_imag, -ewald_nmax, ewald_nmax, -ewald_nmax, ewald_nmax,&
                  -ewald_nmax, ewald_nmax, 'S_imag', 'pcpot_ewald' )

    rcut_rho_A = density_rcut()
    rcut_rho2  = rcut_rho_A * rcut_rho_A

    twopi  = 2.0_dp * acos( -1.0_dp )
    const2 = 2.0_dp * twopi / volcel( qmcell )

    ! We calculate the reciprocal lattice vectors
    lattice_type = get_lattice_type( qmcell )
    call reclat( qmcell, kcell, 0 )

    drij(:) = kcell(1,:)
    n1max = INT( qmmm_ewald%kcut / ( twopi * vec_norm( drij, 3) ) )
    if ( n1max > ewald_nmax ) call die( 'mmforce_ewald: n1max > ewald_nmax' )

    drij(:) = kcell(2,:)
    n2max = INT( qmmm_ewald%kcut / ( twopi * vec_norm( drij, 3) ) )
    if ( n2max > ewald_nmax ) call die( 'mmforce_ewald: n2max > ewald_nmax' )

    drij(:) = kcell(3,:)
    n3max = INT( qmmm_ewald%kcut / ( twopi * vec_norm( drij, 3) ) )
    if ( n3max > ewald_nmax ) call die( 'mmforce_ewald: n3max > ewald_nmax' )

    kcut2 = qmmm_ewald%kcut * qmmm_ewald%kcut

    ! Real part of the Ewald summation
    ! Loop over the mesh points
!$OMP  PARALLEL DEFAULT(FIRSTPRIVATE)
!$OMP. SHARED(Vpc,S_real,S_imag,Rho)
!$OMP BARRIER
!$OMP CRITICAL
!$OMP END CRITICAL

!$OMP DO SCHEDULE(DYNAMIC,2)
    do iz0 = 0, ntml(3) -1
    do iy0 = 0, ntml(2) -1
    do ix0 = 0, ntml(1) -1
      imesh = 1 + ix0 + ntml(1) * iy0 + ntml(1) * ntml(2) * iz0

      ! We use only grid points where there is density of charge.
      if ( abs(Rho(imesh)) > 0.0_dp ) then
        ix = ix0 + box0(1)
        iy = iy0 + box0(2)
        iz = iz0 + box0(3)

        xm = qmcell(1,1) * ix / ntm(1) + qmcell(1,2) * iy / ntm(2) &
           + qmcell(1,3) * iz / ntm(3)
        ym = qmcell(2,1) * ix / ntm(1) + qmcell(2,2) * iy / ntm(2) &
           + qmcell(2,3) * iz / ntm(3)
        zm = qmcell(3,1) * ix / ntm(1) + qmcell(3,2) * iy / ntm(2) &
           + qmcell(3,3) * iz / ntm(3)

        ! Loop over MM atoms
        do iat = 1, num_mmvecs
          js = grid_veclist(iat)

          if ( lattice_type == 'D' ) then
            drij(1) = xm - rmm(1,js) + grid_nr(1,iat) * qmcell(1,1)
            drij(2) = ym - rmm(2,js) + grid_nr(2,iat) * qmcell(2,2)
            drij(3) = zm - rmm(3,js) + grid_nr(3,iat) * qmcell(3,3)
          else
            drij(1) = xm - rmm(1,js)
            drij(2) = ym - rmm(2,js)
            drij(3) = zm - rmm(3,js)

            do iCrd = 1, 3
            do iVec = 1, 3
              drij(iCrd) = drij(iCrd) + grid_nr(iVec,iat) * qmcell(iCrd,iVec)
            enddo
            enddo
          endif
          call pbc_displ_vector( qmcell, kcell, drij )
          dist = drij(1) * drij(1) + drij(2) * drij(2) + drij(3) * drij(3)

          ! Calculation of the external potential due to point charges plus
          ! Gaussian distributions.

          ! Real-space sum
          if ( dist > rcut_rho2 ) then
            dist       = sqrt( dist )
            Vpc(imesh) = Vpc(imesh) + pc(js) * &
                         erfc( qmmm_ewald%sqalpha * dist ) / dist
          else
            Vpc(imesh) = Vpc(imesh) + pc(js) * &
                         erfc( qmmm_ewald%sqalpha * rcut_rho_A ) / rcut_rho_A
          endif
        enddo ! at sv
      endif   ! abs(Rho(imesh)) > 0
    enddo     ! grid X
    enddo     ! grid Y
    enddo     ! grid Z
!$OMP END DO
!$OMP END PARALLEL

    ! Reciprocal part of the Ewald summation.
    ! Calculate structure factors for atoms.
    S_real(:,:,:) = 0.0_dp
    S_imag(:,:,:) = 0.0_dp

    if ( lattice_type == 'D' ) then
!$OMP   PARALLEL DEFAULT(FIRSTPRIVATE)
!$OMP.  SHARED(Vpc,S_real,S_imag,Rho)
!$OMP DO SCHEDULE(DYNAMIC,2)
      do n1 = -n1max, n1max
      do n2 = -n2max, n2max
      do n3 = -n3max, n3max
        if ( (n1 == 0) .and. (n2 == 0) .and. (n3 == 0) ) cycle

        ! Loop over MM atoms
        krecip(1) = n1 * twopi * kcell(1,1)
        krecip(2) = n2 * twopi * kcell(2,2)
        krecip(3) = n3 * twopi * kcell(3,3)
        kmod2 = krecip(1) * krecip(1) + krecip(2) * krecip(2) &
              + krecip(3) * krecip(3)

        if ( kmod2 > kcut2 ) cycle

        ! Loop over MM atoms
        do iat = 1, na_mm
          kr = krecip(1) * rmm(1,iat) + krecip(2) * rmm(2,iat) &
             + krecip(3) * rmm(3,iat)
          S_real(n1,n2,n3) = S_real(n1,n2,n3) + pc(iat) * cos(kr)
          S_imag(n1,n2,n3) = S_imag(n1,n2,n3) + pc(iat) * sin(kr)
        enddo
      enddo
      enddo
      enddo
!$OMP END DO
!$OMP END PARALLEL
    else ! Lattice
!$OMP   PARALLEL DEFAULT(FIRSTPRIVATE)
!$OMP.  SHARED(Vpc,S_real,S_imag)
!$OMP DO SCHEDULE(DYNAMIC,2)
      do n1 = -n1max, n1max
      do n2 = -n2max, n2max
      do n3 = -n3max, n3max
        if ( (n1 == 0) .and. (n2 == 0) .and. (n3 == 0) ) cycle

        krecip(1) = twopi * ( n1 * kcell(1,1) + n2 * kcell(2,1) &
                            + n3 * kcell(3,1) )
        krecip(2) = twopi * ( n1 * kcell(1,2) + n2 * kcell(2,2) &
                            + n3 * kcell(3,2) )
        krecip(3) = twopi * ( n1 * kcell(1,3) + n2 * kcell(2,3) &
                            + n3 * kcell(3,3) )
        kmod2 = krecip(1) * krecip(1) + krecip(2) * krecip(2) &
              + krecip(3) * krecip(3)

        if ( kmod2 > kcut2 ) cycle

        ! Loop over MM atoms
        do iat = 1, na_mm
          kr = krecip(1) * rmm(1,iat) + krecip(2) * rmm(2,iat) &
             + krecip(3) * rmm(3,iat)
          S_real(n1,n2,n3) = S_real(n1,n2,n3) + pc(iat) * cos(kr)
          S_imag(n1,n2,n3) = S_imag(n1,n2,n3) + pc(iat) * sin(kr)
        enddo
      enddo
      enddo
      enddo
!$OMP END DO
!$OMP END PARALLEL
    endif ! Lattice

    ! Calculate the reciprocal part of the potential on QM grid points.
    ! Loop over the mesh points.
!$OMP   PARALLEL DEFAULT(FIRSTPRIVATE)
!$OMP.  SHARED(Vpc,S_real,S_imag,Rho)
!$OMP.  PRIVATE(imesh)
!$OMP DO SCHEDULE(DYNAMIC,2)
    do iz0 = 0, ntml(3) -1
    do iy0 = 0, ntml(2) -1
    do ix0 = 0, ntml(1) -1
      imesh = 1 + ix0 + ntml(1) * iy0 + ntml(1) * ntml(2) * iz0

      ! We use only grid points where there is density of charge.
      if ( abs(Rho(imesh)) > 0.0_dp ) then
        ix = ix0 + box0(1)
        iy = iy0 + box0(2)
        iz = iz0 + box0(3)

        xm = qmcell(1,1) * ix / ntm(1) + qmcell(1,2) * iy / ntm(2) &
           + qmcell(1,3) * iz / ntm(3)
        ym = qmcell(2,1) * ix / ntm(1) + qmcell(2,2) * iy / ntm(2) &
           + qmcell(2,3) * iz / ntm(3)
        zm = qmcell(3,1) * ix / ntm(1) + qmcell(3,2) * iy / ntm(2) &
           + qmcell(3,3) * iz / ntm(3)


        if ( lattice_type == 'D' ) then
          do n1 = -n1max, n1max
          do n2 = -n2max, n2max
          do n3 = -n3max, n3max
            if ( (n1 == 0) .and. (n2 == 0) .and. (n3 == 0) ) cycle

            krecip(1) = n1 * twopi * kcell(1,1)
            krecip(2) = n2 * twopi * kcell(2,2)
            krecip(3) = n3 * twopi * kcell(3,3)
            kmod2 = krecip(1) * krecip(1) + krecip(2) * krecip(2) &
                  + krecip(3) * krecip(3)

            if ( kmod2 > kcut2 ) cycle
            kr = krecip(1) * xm + krecip(2) * ym + krecip(3) * zm
            Vpc(imesh) = Vpc(imesh) + const2 / kmod2                 &
                       * exp( - kmod2 / (4.0_dp * qmmm_ewald%alpha ) ) &
                       * ( cos(kr) * S_real(n1,n2,n3)                &
                         + sin(kr) * S_imag(n1,n2,n3) )
          enddo
          enddo
          enddo
        else ! Lattice
          do n1 = -n1max, n1max
          do n2 = -n2max, n2max
          do n3 = -n3max, n3max
            if ( (n1 == 0) .and. (n2 == 0) .and. (n3 == 0) ) cycle

            krecip(1) = twopi * ( n1 * kcell(1,1) + n2 * kcell(2,1) &
                                + n3 * kcell(3,1) )
            krecip(2) = twopi * ( n1 * kcell(1,2) + n2 * kcell(2,2) &
                                + n3 * kcell(3,2) )
            krecip(3) = twopi * ( n1 * kcell(1,3) + n2 * kcell(2,3) &
                                + n3 * kcell(3,3) )
            kmod2 = krecip(1) * krecip(1) + krecip(2) * krecip(2) &
                  + krecip(3) * krecip(3)

            if ( kmod2 > kcut2 ) cycle
            kr = krecip(1) * xm + krecip(2) * ym + krecip(3) * zm
            Vpc(imesh) = Vpc(imesh) + const2 / kmod2                   &
                       * exp( - kmod2 / (4.0_dp * qmmm_ewald%alpha ) ) &
                       * ( cos(kr) * S_real(n1,n2,n3)                  &
                         + sin(kr) * S_imag(n1,n2,n3) )
          enddo
          enddo
          enddo
        endif ! Lattice
      endif   ! abs(Rho(imesh)) > 0
    enddo     ! grid X
    enddo     ! grid Y
    enddo     ! grid Z
!$OMP END DO
!$OMP END PARALLEL

    !  Potential smoothing around the electrodes, if present.
    ! The smoothing makes some assumptions about the system:
    !
    !  * iz is the number of mesh points in z direction, and in this case, 360.
    !  * The electrode is in the region between points 1-60 and 300-360.
    !  * The smoothing is done by multiplying the final mesh by a quarter of
    !    a trigonometric function (going from 0 to 1).
    !  * The potential is set strictly to zero in the electrode region.
    !  * The size of the smoothing region is half of the electrode.
    if ( smooth_potential%on ) then
      write(6,*) "siesta-qmmm: WARNING: To use the smoothing function "//&
                 "the electrodes must be in the extremes of the box."
      write(6,*)

      Len_to_Mesh_ele  = &
        INT( smooth_potential%lelectrode * ntm(3) / qmcell(3,3) )
      Len_to_Mesh_smth = &
        INT( smooth_potential%lsmooth    * ntm(3) / qmcell(3,3) )
      smooth_plus_electrode = smooth_potential%lelectrode + &
                              smooth_potential%lsmooth

      const_sin = twopi / ( 4.0_dp * Len_to_Mesh_smth )
!$OMP   PARALLEL DEFAULT(FIRSTPRIVATE)
!$OMP.  SHARED(Vpc,S_real,S_imag,Rho)
!$OMP DO SCHEDULE(DYNAMIC,2)
      do iz0 = 0, ntml(3) -1
      do iy0 = 0, ntml(2) -1
      do ix0 = 0, ntml(1) -1
        imesh = 1 + ix0 + ntml(1) * iy0 + ntml(1) * ntml(2) * iz0

        iz = iz0 + box0(3)

        Mesh_to_Length = iz * qmcell(3,3) / ntm(3)

        if ( ( Mesh_to_Length < smooth_plus_electrode ) .and. &
             ( Mesh_to_Length > smooth_potential%lelectrode ) ) &
          Vpc(imesh) = Vpc(imesh) * ( sin( const_sin * &
                       (iz - Len_to_Mesh_ele) ) ) ** 2

        if ( ( Mesh_to_Length < (qmcell(3,3) - smooth_potential%lelectrode ) )&
          .and. ( Mesh_to_Length > (qmcell(3,3) - smooth_plus_electrode) ) )  &
          Vpc(imesh) = Vpc(imesh) * ( sin( const_sin * &
                       (iz - ntm(3) -1 + Len_to_Mesh_ele) ) ) ** 2

        if ( ( Mesh_to_Length < smooth_potential%lelectrode ) .or. &
             ( Mesh_to_Length > (qmcell(3,3) - smooth_potential%lelectrode) )) &
          Vpc(imesh) = 0.0_grid_p
      enddo
      enddo
      enddo
!$OMP END DO
!$OMP END PARALLEL
      write(6,*) "siesta-qmmm: The Vext was smoothed out at the region"//&
                 " of the electrodes."
      write(6,*)
    endif ! smooth_potential%on

    ! Fix units
    Vpc(:) = -2.0_grid_p * Vpc(:)

    call de_alloc( S_real, 'S_real', 'pcpot_ewald' )
    call de_alloc( S_imag, 'S_imag', 'pcpot_ewald' )
  end subroutine pcpot_ewald
end module qmmm_pcpot_m

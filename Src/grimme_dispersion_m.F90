!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module grimme_dispersion
  ! This module acts as an interface for Grimme's DFT-D3 (and
  ! soon D4) libraries.
  use dftd3_api, only : dftd3_calc
  use precision, only : dp
  implicit none

  public :: dftd3_initialize
  public :: dftd3_energy_forces

  private

  type dftd3_data_t
    real(dp) :: s6       = 1.0_dp
    real(dp) :: rs6      = 1.0_dp
    real(dp) :: s18      = 1.0_dp
    real(dp) :: rs18     = 1.0_dp
    real(dp) :: alp      = 14.0_dp
    integer  :: version  = 4
    logical  :: doing_d3 = .false.
  end type dftd3_data_t

  type(dftd3_calc)   :: grimme_d3_dat
  type(dftd3_data_t) :: siesta_d3_dat

contains

  subroutine dftd3_initialize( )
    use dftd3_api, only : dftd3_input, dftd3_set_params, dftd3_init
    use fdf      , only : fdf_get
    use siestaXC , only : getXC

    implicit none
    integer           :: n_xc
    type(dftd3_input) :: inputs
    real(dp)          :: param_array(5)
    character(len=20), allocatable :: fun_type(:), fun_author(:)

    if ( .not. fdf_get("DFTD3", .false.) ) return
    siesta_d3_dat%doing_d3 = .true.

    if ( fdf_get("DFTD3.UseXCDefaults", .true.) ) then

      call getXC( n = n_xc )
      if ( n_xc > 1 ) &
        call die( 'DFT-D3 functional initialization is not supported'&
                &' for mixed functionals.'  )

      allocate( fun_type(n_xc), fun_author(n_xc) )
      call getXC( n = n_xc, func = fun_type, auth = fun_author ) 

      if ( fun_type(1) == 'LDA' ) &
        call die( 'DFT-D3 functional initialization is not supported'&
                &' for LDA.' )
      if ( fun_type(1) == 'VDW' ) &
        call die( 'DFT-D3 functional initialization is not supported'&
                &' for VDW functionals.' )

      select case ( fun_author(1) )
        ! BJ is s6 a1 s18 a2
      case ( 'PBE', 'pbe' )
        siesta_d3_dat%s6  = 1.0_dp
        siesta_d3_dat%rs6 = 1.217_dp
        siesta_d3_dat%s18 = 0.722_dp
        ! BJ 1.000 	0.4289 	0.7875 	4.4407
      case ( 'PBESOL', 'pbesol', 'PBEsol' )
        siesta_d3_dat%s6  = 1.0_dp
        siesta_d3_dat%rs6 = 1.345_dp
        siesta_d3_dat%s18 = 0.612_dp
        ! BJ 1.000 	0.4466 	2.9491 	6.1742
      case ( 'REVPBE', 'revpbe', 'revPBE' )
        siesta_d3_dat%s6  = 1.0_dp
        siesta_d3_dat%rs6 = 0.923_dp
        siesta_d3_dat%s18 = 1.01_dp
        ! BJ 1.000 	0.5238 	2.3550 	3.5016
      case ( 'BLYP', 'LYP', 'blyp', 'lyp' )
        siesta_d3_dat%s6  = 1.0_dp
        siesta_d3_dat%rs6 = 1.094_dp
        siesta_d3_dat%s18 = 1.682_dp
        ! BJ 1.000 	0.4298 	2.6996 	4.2359
      case default
        if ( allocated(fun_type)   ) deallocate( fun_type   )
        if ( allocated(fun_author) ) deallocate( fun_author )
        call die( 'This functional is not available with DFT-D3 '&
                &'functional initialization')
      end select

      if ( allocated(fun_type)   ) deallocate( fun_type   )
      if ( allocated(fun_author) ) deallocate( fun_author )
    endif

    ! We overwrite parameters with custom values if present in the fdf.
    siesta_d3_dat%s6   = fdf_get('DFTD3.s6'   , siesta_d3_dat%s6  )
    siesta_d3_dat%rs6  = fdf_get('DFTD3.rs6'  , siesta_d3_dat%rs6 )
    siesta_d3_dat%s18  = fdf_get('DFTD3.s18'  , siesta_d3_dat%s18 )
    siesta_d3_dat%rs18 = fdf_get('DFTD3.rs18' , siesta_d3_dat%rs18)
    siesta_d3_dat%alp  = fdf_get('DFTD3.alpha', siesta_d3_dat%alp )

    ! We now set the defaults for the inputs and overwrite them in
    ! the same manner if needed, except for numgrad.
    inputs%threebody = .true.
    inputs%numgrad   = .false. 

    ! These should be in atomic units.
    inputs%cutoff    = 40.0_dp
    inputs%cutoff_cn = 10.0_dp

    inputs%threebody = fdf_get( 'DFTD3.IncludeThreeBody'  , inputs%threebody )
    inputs%cutoff    = fdf_get( 'DFTD3.CutOff'            , inputs%cutoff    )
    inputs%cutoff_cn = fdf_get( 'DFTD3.CoordinationCutoff', inputs%cutoff_cn )

    ! We now copy values to a temporary array in order to initialize
    ! the structures within the D3 library. grimme_d3_dat will then
    ! contain a backup of those parameters among many other things.
    param_array(1) = siesta_d3_dat%s6
    param_array(2) = siesta_d3_dat%rs6
    param_array(3) = siesta_d3_dat%s18
    param_array(4) = siesta_d3_dat%rs18
    param_array(5) = siesta_d3_dat%alp

    call dftd3_init( grimme_d3_dat, inputs )
    call dftd3_set_params( grimme_d3_dat, param_array, siesta_d3_dat%version )

  end subroutine dftd3_initialize

  subroutine dftd3_energy_forces( natoms, atm_crd, iza, lattice_vecs, &
                                  Edisp, Gdisp, stress )
    use alloc    , only : re_alloc, de_alloc
    use dftd3_api, only : dftd3_pbc_dispersion

    implicit none
    integer , intent(in)    :: natoms
    real(dp), intent(in)    :: atm_crd(3, natoms)
    integer , intent(in)    :: iza(natoms)
    real(dp), intent(in)    :: lattice_vecs(3,3)
    real(dp), intent(out)   :: Edisp
    real(dp), intent(inout) :: Gdisp(3, natoms)
    real(dp), intent(inout) :: stress(3,3)

    integer           :: ii, jj
    real(dp), pointer :: Gdisp_tmp(:,:), stress_tmp(:,:)

    if ( .not. siesta_d3_dat%doing_d3 ) return

    nullify( Gdisp_tmp, stress_tmp )
    call re_alloc( Gdisp_tmp , 1, 3, 1, natoms, 'Gdisp_tmp' , &
                   'dftd3_energy_forces' )
    call re_alloc( stress_tmp, 1, 3, 1,      3, 'stress_tmp', &
                   'dftd3_energy_forces' )

    Edisp = 0.0_dp
    call dftd3_pbc_dispersion( grimme_d3_dat, atm_crd, iza, lattice_vecs, &
                               Edisp, Gdisp_tmp, stress_tmp )

    ! The *2 factor is due to the conversion from Rydberg to atomic energy
    ! units.
    Edisp = Edisp * 2.0_dp

    do jj = 1, 3
    do ii = 1, 3
      stress(ii,jj) = stress(ii,jj) + stress_tmp(ii,jj) * 2.0_dp
    enddo
    enddo

    do jj = 1, natoms
    do ii = 1, 3
      Gdisp(ii,jj) = Gdisp(ii,jj) + Gdisp_tmp(ii,jj) * 2.0_dp
    enddo
    enddo

    call de_alloc( Gdisp_tmp , 'Gdisp_tmp' , 'dftd3_energy_forces' )
    call de_alloc( stress_tmp, 'stress_tmp', 'dftd3_energy_forces' )
  end subroutine dftd3_energy_forces

end module grimme_dispersion

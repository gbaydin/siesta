!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module grimme_dispersion
  !! This module acts as an interface for Grimme's DFT-D3 library.
  !! We only need to call initalization once, and then energies and
  !! forces are calculated after SCF convergence.
  !!
  !! For ease of reading, we will present here three of the equations
  !! present in Grimme's work (DOI: 10.1063/1.3382344). Equation numbers
  !! correspond to those in the paper.
  !!
  !! (2) E(D3) = E(2-body) + E(3-body)
  !!
  !! (3) E(2-body) = sum_{A,B} ( s6 * C6AB / (rAB)^6 ) * f6(rAB)
  !!               + sum_{A,B} ( s8 * C8AB / (rAB)^8 ) * f8(rAB)
  !!
  !! Where A,B are atoms, sn and CnAB are parameters, rAB the distance
  !! between atoms, and fn a damping function:
  !!
  !! (4) fn(rAB) = 1 / ( 1 + 6 * ( rAB / (Srn * R0AB))^(-alp_n) )
  !!
  !! Where Srn, R0AB and alp_n are more parameters. Only CnAB and R0AB
  !! depend on the atoms, while Srn, Sn, and alp_n depend only on the DFT
  !! functional chosen.
  !!
  !! The 3-body term is a bit more complicated but at the same time
  !! requires less parametrization:
  !!
  !! (14) E(3-body) = Sum_{A,B,C} f3(rABC) * E(ABC)
  !!
  !! (11) E(ABC) = C9ABC * (3* cos(Ta) * cos(Tb) * cos(Tc) + 1) /
  !!                       (rAB * rBC * rCA)^3
  !!
  !! (13) C9ABC = - sqrt( C6AB * C6BC * C6AC )
  !!
  !! Where the value of C9ABC is, in truth, an approximation. Ta, Tb
  !! and Tc are the angles of the triangle formed by A, B and C, and
  !! the damping function f3 uses a value of 16 for alp and 4/3 for Sr.
#ifdef DFTD3
  use dftd3_api, only : dftd3_calc
#endif
  use precision, only : dp
  implicit none

  public :: dftd3_initialize
  public :: dftd3_energy_forces

  private

  type dftd3_data_t
    !! Datatype to contain all of the SIESTA
    !! input data for D3. s18 and rs18 are kept with those names
    !! (instead of s8 and rs8) for consistency with the D3 library.
    real(dp) :: s6       = 1.0_dp
      !! S6 coefficient that pre-multiplies all
      !! of the two-body C6 terms. (eq 3)
    real(dp) :: rs6      = 1.0_dp
      !! S_{r6} prefactor in the damping factor quotient. (eq 4)
    real(dp) :: s18      = 1.0_dp
      !! S8 coefficient that pre-multiplies all
      !! of the two-body C8 terms. (eq 3)
    real(dp) :: rs18     = 1.0_dp
      !! S_{r8} prefactor in the damping factor quotient.
      !! Usually set to 1.0. (eq 4)
    real(dp) :: alp      = 14.0_dp
      !! Exponent for the C6 damping factor. The C8 factor is alp + 2.0.
    integer  :: version  = 4
      !! Version of D3 to use. Do not touch unless you know what you are doing.
    logical  :: doing_d3 = .false.
      !! Whether we are using D3 corrections or not.
  end type dftd3_data_t
  ! A note on the variable "version". =1 and =2 equal to the older D and D2
  ! versions of Grimme corrections. 3 to 6 equal to D3, with 3 and 5 being
  ! zero-damping and 4/6 using BJ damping. 5 and 6 use different sets of
  ! parameters which are technically better.

#ifdef DFTD3
  type(dftd3_calc)   :: grimme_d3_dat
    !! A datatype within the Grimme library that contains almost all of the
    !! relevant data for D3, including the C6 coefficients.
#endif
  type(dftd3_data_t) :: siesta_d3_dat
    !! All of the SIESTA input data that is passed to the D3 library.

contains

  subroutine dftd3_initialize( )
    !! Reads input data and initializes the D3 library.
    use fdf      , only : fdf_get

#ifdef DFTD3
    use dftd3_api, only : dftd3_input, dftd3_set_params, dftd3_init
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
                &'functional initialization. Set DFTD3.UseXCDefaults '&
                &'to false and add custom parameters for s6, rs6 and s18.')
      end select

      if ( allocated(fun_type)   ) deallocate( fun_type   )
      if ( allocated(fun_author) ) deallocate( fun_author )
    endif

    ! We overwrite parameters with custom values if present in the fdf.
    siesta_d3_dat%s6   = fdf_get( 'DFTD3.s6'   , siesta_d3_dat%s6   )
    siesta_d3_dat%rs6  = fdf_get( 'DFTD3.rs6'  , siesta_d3_dat%rs6  )
    siesta_d3_dat%s18  = fdf_get( 'DFTD3.s8'   , siesta_d3_dat%s18  )
    siesta_d3_dat%rs18 = fdf_get( 'DFTD3.rs8'  , siesta_d3_dat%rs18 )
    siesta_d3_dat%alp  = fdf_get( 'DFTD3.alpha', siesta_d3_dat%alp  )

    ! We now set the defaults for the inputs and overwrite them in
    ! the same manner if needed, except for numgrad.
    inputs%threebody = .true.
    inputs%numgrad   = .false.

    ! These should be in atomic units.
    inputs%cutoff    = 40.0_dp
    inputs%cutoff_cn = 10.0_dp

    inputs%threebody = fdf_get( 'DFTD3.IncludeThreeBody'  , inputs%threebody )
    inputs%cutoff    = fdf_get( 'DFTD3.CutOff'            , inputs%cutoff    ,&
                                'Bohr' )
    inputs%cutoff_cn = fdf_get( 'DFTD3.CoordinationCutoff', inputs%cutoff_cn ,&
                                'Bohr' )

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
#else
    ! When not compiled with D3 support.
    if ( .not. fdf_get("DFTD3", .false.) ) return

    call die( "ERROR: DFT-D3 calculation required, but SIESTA is not "//&
              "compiled with D3 support.")
#endif
  end subroutine dftd3_initialize

  subroutine dftd3_energy_forces( natoms, atm_crd, iza, lattice_vecs, &
                                  Edisp, Frc, stress )
    !! Calculates D3 corrections to energies and forces.
    use alloc    , only : re_alloc, de_alloc
#ifdef DFTD3
    use dftd3_api, only : dftd3_pbc_dispersion
#endif

    implicit none
    integer , intent(in)    :: natoms
      !! Number of atoms in unit cell.
    real(dp), intent(in)    :: atm_crd(3, natoms)
      !! Atom coordinates.
    integer , intent(in)    :: iza(natoms)
      !! Atomic numbers.
    real(dp), intent(in)    :: lattice_vecs(3,3)
      !! Cell vectors.
    real(dp), intent(out)   :: Edisp
      !! Dispersion correction to energies.
    real(dp), intent(inout) :: Frc(3, natoms)
      !! Dispersion correction to forces.
    real(dp), intent(inout) :: stress(3,3)
      !! Dispersion correction to stress.

    integer           :: ii, jj
    real(dp), pointer :: Gdisp(:,:), Gstress(:,:)

    if ( .not. siesta_d3_dat%doing_d3 ) return

    nullify( Gdisp, Gstress )
    call re_alloc( Gdisp  , 1, 3, 1, natoms, 'Gdisp' , &
                   'dftd3_energy_forces' )
    call re_alloc( Gstress, 1, 3, 1,      3, 'Gstress', &
                   'dftd3_energy_forces' )

    Edisp        = 0.0_dp
    Gdisp(:,:)   = 0.0_dp
    Gstress(:,:) = 0.0_dp

#ifdef DFTD3
    call dftd3_pbc_dispersion( grimme_d3_dat, atm_crd, iza, lattice_vecs, &
                               Edisp, Gdisp, Gstress )
#endif
    ! The *2 factor is due to the conversion from Rydberg to atomic energy
    ! units.
    Edisp = Edisp * 2.0_dp

    do jj = 1, 3
    do ii = 1, 3
      stress(ii,jj) = stress(ii,jj) - Gstress(ii,jj) * 2.0_dp
    enddo
    enddo

    do jj = 1, natoms
    do ii = 1, 3
      Frc(ii,jj) = Frc(ii,jj) - Gdisp(ii,jj) * 2.0_dp
    enddo
    enddo

    call de_alloc( Gdisp  , 'Gdisp'  , 'dftd3_energy_forces' )
    call de_alloc( Gstress, 'Gstress', 'dftd3_energy_forces' )
  end subroutine dftd3_energy_forces
end module grimme_dispersion

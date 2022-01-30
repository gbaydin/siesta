!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module grimme_dispersion_m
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
#ifdef SIESTA__DFTD3
  use dftd3    , only : d3_param, rational_damping_param, zero_damping_param
#endif
  use precision, only : dp
  implicit none

  public :: dftd3_initialize
  public :: dftd3_energy_forces

  private
  logical  :: doing_d3 = .false.
    !! Whether we are using D3 corrections or not.

  type dftd3_data_t
    !! Datatype to contain all of the SIESTA
    !! input data for D3. s8 and rs8 are kept with those names
    !! (instead of s8 and rs8) for consistency with the D3 library.
    real(dp) :: s6       = 1.0_dp
      !! S6 coefficient that pre-multiplies all
      !! of the two-body C6 terms. (eq 3)
    real(dp) :: rs6      = 1.0_dp
      !! S_{r6} prefactor in the damping factor quotient. (eq 4)
    real(dp) :: s8       = 1.0_dp
      !! S8 coefficient that pre-multiplies all
      !! of the two-body C8 terms. (eq 3)
    real(dp) :: rs8      = 1.0_dp
      !! S_{r8} prefactor in the damping factor quotient.
      !! Usually set to 1.0. (eq 4)
    real(dp) :: s9       = 1.0_dp
      !! Weight for 3-body interaction terms. When zero, no 3-body
      !! terms are calculated.
    real(dp) :: a1       = 0.4_dp
      !! First parameter in Becke-Johnson damping
    real(dp) :: a2       = 5.0_dp
      !! First parameter in Becke-Johnson damping
    real(dp) :: alp      = 14.0_dp
      !! Exponent for the C6 damping factor. The C8 factor is alp + 2.0.
    logical  :: BJ_damp  = .true.
      !! Whether we use Becke-Johnson damping or zero damping variants.
    real(dp) :: cutoff_cn = 10.0_dp
      !! Cut-off for coordination.
    real(dp) :: cutoff_2b = 60.0_dp
      !! Cut-off for 2-body interactions.
    real(dp) :: cutoff_3b = 40.0_dp
      !! Cut-off for 3-body interactions.
  end type dftd3_data_t

#ifdef SIESTA__DFTD3
  type(d3_param)      :: grimme_d3_dat
    !! A datatype within the external library that contains all relevant D3
    !! parameters.
  type(rational_damping_param) :: grimme_d3_dparam
    !! Contains damping information in the case of rational BJ damping.
  type(zero_damping_param) :: grimme_d3_zparam
    !! Contains damping information in the case of zero damping.
  type(dftd3_data_t) :: siesta_d3_dat
    !! All of the SIESTA input data that is passed to the D3 library.
#endif

contains

  subroutine dftd3_initialize( )
    !! Reads input data and initializes the D3 library.
    use fdf      , only : fdf_get

#ifdef SIESTA__DFTD3
    use dftd3    , only : get_rational_damping, get_zero_damping, &
                          new_rational_damping, new_zero_damping
    use mctc_env , only : error_type
    use gridXC ,   only : getXC => gridxc_getxc

    implicit none
    integer           :: n_xc
    type(error_type) , allocatable :: d3_error
    character(len=20), allocatable :: fun_type(:), fun_author(:)

    if ( .not. fdf_get("DFTD3", .false.) ) return
    doing_d3 = .true.
    siesta_d3_dat%BJ_damp = fdf_get( 'DFTD3.BJdamping', siesta_d3_dat%BJ_damp )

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
      case ( 'PBE', 'pbe', 'PBESOL', 'pbesol', 'PBEsol', 'REVPBE', 'revpbe',&
             'revPBE', 'BLYP', 'LYP', 'blyp', 'lyp' )
        write( 6, '(A)') 'DFT-D3: loading default parameters for functional ' &
                         // trim(fun_author(1)) // '.'
      case default
        if ( allocated(fun_type)   ) deallocate( fun_type   )
        if ( allocated(fun_author) ) deallocate( fun_author )
        call die( 'This functional is not available with DFT-D3 '&
                &'functional initialization. Set DFTD3.UseXCDefaults '&
                &'to false and add custom parameters for s6, rs6 and s8.')
      end select

      siesta_d3_dat%s9 = fdf_get( 'DFTD3.s9', siesta_d3_dat%s9 )
      if ( siesta_d3_dat%BJ_damp ) then
        call get_rational_damping( grimme_d3_dat, fun_author(1), d3_error, &
                                   s9 = siesta_d3_dat%s9 )
      else
        call get_zero_damping( grimme_d3_dat, fun_author(1), d3_error, &
                               s9 = siesta_d3_dat%s9 )
      endif
      if ( allocated( d3_error ) ) return

      if ( allocated(fun_type)   ) deallocate( fun_type   )
      if ( allocated(fun_author) ) deallocate( fun_author )
    endif

    ! We overwrite parameters with custom values if present in the fdf.
    siesta_d3_dat%s6  = fdf_get( 'DFTD3.s6'   , siesta_d3_dat%s6  )
    siesta_d3_dat%rs6 = fdf_get( 'DFTD3.rs6'  , siesta_d3_dat%rs6 )
    siesta_d3_dat%s8  = fdf_get( 'DFTD3.s8'   , siesta_d3_dat%s8  )
    siesta_d3_dat%rs8 = fdf_get( 'DFTD3.rs8'  , siesta_d3_dat%rs8 )
    siesta_d3_dat%a1  = fdf_get( 'DFTD3.a1'   , siesta_d3_dat%a1  )
    siesta_d3_dat%a2  = fdf_get( 'DFTD3.a2'   , siesta_d3_dat%a2  )
    siesta_d3_dat%alp = fdf_get( 'DFTD3.alpha', siesta_d3_dat%alp )
    siesta_d3_dat%s9  = fdf_get( 'DFTD3.s9'   , siesta_d3_dat%s9  )

    grimme_d3_dat%s6  = siesta_d3_dat%s6
    grimme_d3_dat%rs6 = siesta_d3_dat%rs6
    grimme_d3_dat%s8  = siesta_d3_dat%s8
    grimme_d3_dat%s9  = siesta_d3_dat%s9
    grimme_d3_dat%rs8 = siesta_d3_dat%rs8
    grimme_d3_dat%a1  = siesta_d3_dat%a1
    grimme_d3_dat%a2  = siesta_d3_dat%a2
    grimme_d3_dat%alp = siesta_d3_dat%alp
    if ( siesta_d3_dat%BJ_damp ) then
      call new_rational_damping( grimme_d3_dparam, grimme_d3_dat )
    else
      call new_zero_damping( grimme_d3_zparam, grimme_d3_dat )
    endif

    ! These should be in atomic units.
    siesta_d3_dat%cutoff_cn = fdf_get( 'DFTD3.CoordinationCutoff', &
                                       siesta_d3_dat%cutoff_cn , 'Bohr' )
    siesta_d3_dat%cutoff_2b = fdf_get( 'DFTD3.2BodyCutoff', &
                                       siesta_d3_dat%cutoff_2b , 'Bohr' )
    siesta_d3_dat%cutoff_3b = fdf_get( 'DFTD3.3BodyCutoff', &
                                       siesta_d3_dat%cutoff_3b , 'Bohr' )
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
    use alloc         , only : re_alloc, de_alloc
#ifdef SIESTA__DFTD3
    use dftd3         , only : new_d3_model, get_dispersion, d3_model, &
                               realspace_cutoff
    use mctc_io       , only : structure_type, new_structure
    use periodic_table, only : symbol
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

    integer                       :: ii, jj
    real(dp), pointer, contiguous :: Gdisp(:,:), Gstress(:,:)

#ifdef SIESTA__DFTD3
    type(realspace_cutoff)        :: cuts
    logical                       :: isperiodic(3)
    character(len=4), pointer     :: atsyms(:)

    type(structure_type)          :: molec
      ! Stores molecule information and PBC.
    type(d3_model)                :: grimme_d3_model
      ! Stores all coefficients and pre-calculations needed for the D3 model.
#endif

    if ( .not. doing_d3 ) return
    nullify( Gdisp, Gstress )
    call re_alloc( Gdisp  , 1, 3, 1, natoms, 'Gdisp' , &
                   'dftd3_energy_forces' )
    call re_alloc( Gstress, 1, 3, 1,      3, 'Gstress', &
                   'dftd3_energy_forces' )

#ifdef SIESTA__DFTD3
    nullify( atsyms )
    call re_alloc( atsyms, 1, natoms, 'atsyms' , 'dftd3_energy_forces' )

    do jj = 1, natoms
      atsyms(jj) = adjustl( symbol( iza(jj) ) )
    enddo

    isperiodic(1:3) = .true.
    call new_structure( molec, iza, atsyms, atm_crd, lattice = lattice_vecs, &
                        periodic = isperiodic )

    call new_d3_model( grimme_d3_model, molec )

    cuts%cn    = siesta_d3_dat%cutoff_cn
    cuts%disp2 = siesta_d3_dat%cutoff_2b
    cuts%disp3 = siesta_d3_dat%cutoff_3b

    if ( siesta_d3_dat%BJ_damp ) then
      call get_dispersion( molec, grimme_d3_model, grimme_d3_dparam,        &
                           cuts, Edisp, gradient = Gdisp, sigma = Gstress )
    else
      call get_dispersion( molec, grimme_d3_model, grimme_d3_zparam,        &
                           cuts, Edisp, gradient = Gdisp, sigma = Gstress )
    endif

    call de_alloc( atsyms, 'atsyms' , 'dftd3_energy_forces' )
#else
    Edisp        = 0.0_dp
    Gdisp(:,:)   = 0.0_dp
    Gstress(:,:) = 0.0_dp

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
end module grimme_dispersion_m

module qmmm_core
  !! This module contains data structures and general options regarding
  !! QM/MM calculations using SIESTA as the QM code.
  use precision, only: dp

  implicit none
  public :: doing_QMMM
  public :: using_external_driver
  public :: set_QMMM
  public :: density_rcut
  public :: qmmm_cutoff
  public :: set_qmmm_cutoff
  public :: qmmm_coulomb_type
  public :: set_qmmm_coulomb_type
  public :: initialize_qmmm
  public :: qmmm_end

  ! These constants are used for reference in qmmm_coulomb.
  integer, public, parameter :: COULOMB_EWALD       = 1
  integer, public, parameter :: COULOMB_REAL_CUTOFF = 2

  private
  logical :: QMMM_on = .false.
    !! Whether we are doing a QM/MM calculation.

  logical :: QMMM_driver = .false.
    !! Whether we are using an external MM program as driver.

  real(dp) :: rho_rcut = 1.0e-6_dp
    !! Used to avoid summing density points that are too close to
    !! partial charges; if not, summations might diverge.

  real(dp) :: qmmm_cut = 20.0_dp
    !! Cut-off for real-space QM/MM interactions.

  integer  :: qmmm_coulomb = COULOMB_EWALD
    !! Sets the algorithm for Coulomb interactions:
    !!   1 - Ewald.
    !!   2 - Direct summation with cut-off scheme.
contains

  function doing_QMMM() result( areWe )
    !! Returns whether we are doing a QMMM calculation.
    implicit none
    logical :: areWe

    areWe = QMMM_on
  end function doing_QMMM

  function using_external_driver() result( areWe )
    !! Returns whether we are using an external MM driver for MD.
    implicit none
    logical :: areWe

    areWe = QMMM_driver
  end function using_external_driver

  subroutine set_QMMM( QMMM_input )
    !! Sets whether we are doing a QMMM calculation.
    implicit none
    logical, intent(in) :: QMMM_input

    QMMM_on = QMMM_input
  end subroutine set_QMMM

  function density_rcut( ) result( d_rcut )
    !! Returns the distance for which a given point is too close
    !! to a density point.
    use precision, only : dp
    implicit none
    real(dp) :: d_rcut

    d_rcut = rho_rcut
  end function density_rcut

  function qmmm_cutoff( ) result( d_rcut )
    !! Returns the cut-off distance for QM/MM real-space interactions.
    use precision, only : dp
    implicit none
    real(dp) :: d_rcut

    d_rcut = qmmm_cut
  end function qmmm_cutoff

  subroutine set_qmmm_cutoff( cutoff_in )
    !! Sets the cut-off distance for QM/MM real-space interactions.
    use precision, only : dp
    implicit none
    real(dp), intent(in) :: cutoff_in
      !! Cut-off distance in Bohr.

    qmmm_cut = cutoff_in
  end subroutine set_qmmm_cutoff

  function qmmm_coulomb_type( ) result( coul_type )
    !! Returns an integer indicating the current algorithm used of
    !! QM-MM Coulomb interaction. See qmmm_coulomb for possible values.
    integer :: coul_type

    coul_type = qmmm_coulomb
  end function qmmm_coulomb_type

  subroutine set_qmmm_coulomb_type( coulomb_in )
    !! Sets the type of algorithm for QM-MM Coulomb interactions.
    implicit none
    integer, intent(in) :: coulomb_in
      !! See qmmm_coulomb for the definition of this variable.

    qmmm_coulomb = coulomb_in
  end subroutine set_qmmm_coulomb_type

  subroutine initialize_qmmm( use_external_driver )
    !! Initializes the QMMM module and Ewald summation if necessary.
    use fdf           , only : fdf_get
    use precision     , only : dp
    use qmmm_interface, only : qmmm_communication_setup
    use qmmm_ewald_m  , only : set_qmmm_ewald

    implicit none
    logical, intent(in) :: use_external_driver

    if ( use_external_driver ) then
      QMMM_on     = .true.
      QMMM_driver = .true.
      call qmmm_communication_setup( )
    endif
    QMMM_on = fdf_get( 'QMMM.Enabled', QMMM_on )

    qmmm_coulomb = fdf_get( 'QMMM.CoulombType', qmmm_coulomb )
    qmmm_cut     = fdf_get( 'QMMM.Cutoff'     , qmmm_cut    , 'Bohr' )
    rho_rcut     = fdf_get( 'QMMM.DensityCut' , rho_rcut    , 'Bohr' )

    if ( qmmm_coulomb == COULOMB_EWALD ) call set_qmmm_ewald( )

  end subroutine initialize_qmmm

  subroutine qmmm_end( )
    !! Closes all interface pipes/sockets and deallocates arrays in
    !! structures.
    use qmmm_interface, only : qmmm_communication_close
    implicit none

    call qmmm_communication_close( )
  end subroutine qmmm_end
end module qmmm_core
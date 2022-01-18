module qmmm_core
  !! This module contains data structures and general options regarding
  !! QM/MM calculations using SIESTA as the QM code.
  use precision, only: dp

  implicit none
  public :: doing_QMMM
  public :: set_QMMM
  public :: density_rcut
  public :: qmmm_cutoff
  public :: set_qmmm_cutoff
  public :: qmmm_coulomb_type
  public :: set_qmmm_coulomb_type

  ! These constants are used for reference in qmmm_coulomb.
  integer, public, parameter :: COULOMB_EWALD       = 1
  integer, public, parameter :: COULOMB_REAL_CUTOFF = 2

  private
  logical :: QMMM_on = .false.
    !! Whether we are doing a QM/MM calculation.

  real(dp) :: rho_rcut = 1.0e-6_dp
    !! Used to avoid summing density points that are too close to
    !! partial charges; if not, summations might diverge.

  real(dp) :: qmmm_cut = 30.0_dp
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

  subroutine initialize_qmmm( qmmm_cut_in, ewald_cut_in )
    !! Initializes the QMMM module and Ewald summation if necessary.
    use fdf      , only : fdf_get
    use precision, only : dp

    implicit none
    real(dp), intent(in) :: qmmm_cut_in
      !! Input value for the QM-MM interaction cut-off.
      !! Overwritten if present in the fdf.
    real(dp), intent(in) :: ewald_cut_in
      !! Input value for the Ewald cut-off for summations in the
      !! direct space. Overwritten if present in the fdf.

    !! If this is called, it means we ARE in a QM/MM calculation.
    QMMM_on = .true.

    qmmm_coulomb = fdf_get( 'QMMM.CoulombType', qmmm_coulomb )
    qmmm_cut     = fdf_get( 'QMMM.Cutoff'     , qmmm_cut    , 'Bohr' )
    rho_rcut     = fdf_get( 'QMMM.DensityCut' , rho_rcut    , 'Bohr' )

    if ( qmmm_coulomb == COULOMB_EWALD ) call set_qmmm_ewald( ewald_cut_in )

  end subroutine initialize_qmmm
end module qmmm_core
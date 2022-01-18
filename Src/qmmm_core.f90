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

  type(qmmm_ewald_t) , public :: qmmm_ewald
  type(qmmm_smooth_t), public :: smooth_potential

  private
  logical :: QMMM_on = .false.
    !! Whether we are doing a QM/MM calculation.

  real(dp) :: rho_rcut = 1.0e-6_dp
    !! Used to avoid summing density points that are too close to
    !! partial charges; if not, summations might diverge.

  real(dp) :: qmmm_cut = 30.0_dp
    !! Cut-off for real-space QM/MM interactions.

  type qmmm_ewald_t
    !! Contains all the information regarding QM-MM Ewald
    !! summation for Coulomb interactions.
    real(dp) :: rcut  = 10.0_dp
      !! Ewald radius that separates direct and reciprocal
      !! summations. Used to set alpha and k-cutoff.
    real(dp) :: alpha = 0.0_dp
      !! Ewald alpha exponential coefficient.
    real(dp) :: sqalpha = 0.0_dp
      !! Squared root of the Ewald alpha exponential coefficient.
    real(dp) :: kcut  = 0.0_dp
      !! Ewald cut-off radius in the reciprocal space.
  contains
    procedure :: calc_coef => calc_ewald_coeff
  end type qmmm_ewald_t

  type qmmm_smooth_t
    !! Smooth potential options for electrodes.
    logical  :: on = .false.
      !! Whether potential smoothing is activated.
    real(dp) :: lelectrode = 0.0_dp
      !! Electrode length
    real(dp) :: lsmooth    = 0.0_dp
      !! Smoothing length
  end type qmmm_smooth_t

  ! NOTE: The smoothing makes some assumptions about the system:
  !  * iz is the number of mesh points in z direction, and in this case, 360.
  !  * The electrode is in the region between points 1-60 and 300-360.
  !  * The smoothing is done by multiplying the final mesh by a quarter of
  !    a trigonometric function (going from 0 to 1).
  !  * The potential is set strictly to zero in the electrode region.
  !  * The size of the smoothing region is half of the electrode.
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

  subroutine calc_ewald_coeff( this )
    !! Computes Ewald's summation coefficients based on the cut-off radius
    !! passed in the fdf at the begining of the run.
    use precision, only: dp

    implicit none
    class(qmmm_ewald_t), intent(inout) :: this
      !! Ewald data structure.
    real(dp) :: sfactor

    sfactor = 2.6_dp
    this%alpha   = sfactor * sfactor / ( this%rcut * this%rcut )
    this%sqalpha = sqrt( this%alpha )
    this%kcut    = 2.0_dp * sfactor * this%sqalpha
  end subroutine calc_ewald_coeff

  !! TO-DO: En el input de variables, tener cuidado de que esté todo en
  !! bohr, en particular el cutoff de ewald y el de density.
end module qmmm_core
module qmmm_ewald_m
  !! This module contains data structures and general options regarding
  !! Ewald summation in QM/MM calculations using SIESTA as the QM code.
  use precision, only: dp

  implicit none
  public :: set_qmmm_ewald

  private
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
    procedure :: calc_coef => calc_ewald_coef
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

  type(qmmm_ewald_t) , public :: qmmm_ewald
  type(qmmm_smooth_t), public :: smooth_potential
contains

  subroutine set_qmmm_ewald( ewald_cutoff_in )
    !! Initialises Ewald summation variables and reads inputs.
    use fdf      , only : fdf_get
    use precision, only : dp

    implicit none
    real(dp), intent(in) :: ewald_cutoff_in
      !! Ewald cutoff for the separation between direct and reciprocal
      !! space sums. It is overwritten if the option is also present in
      !! the fdf file.

    qmmm_ewald%rcut = fdf_get( 'QMMM.Ewald.rcut', ewald_cutoff_in, 'Bohr' )
    call qmmm_ewald%calc_coef()

    smooth_potential%on = fdf_get( 'QMMM.SmoothElectrode', smooth_potential%on )
    if ( smooth_potential%on ) then
      smooth_potential%lelectrode = &
        fdf_get( 'QMMM.SmoothElectrode.Electrode', smooth_potential%lelectrode,&
                 'Bohr' )
      smooth_potential%lsmooth = &
        fdf_get( 'QMMM.SmoothElectrode.Smooth', smooth_potential%lsmooth, &
                 'Bohr' )
    endif
  end subroutine set_qmmm_ewald

  subroutine calc_ewald_coef( this )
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
  end subroutine calc_ewald_coef

  !! TO-DO: En el input de variables, tener cuidado de que esté todo en
  !! bohr, en particular el cutoff de ewald y el de density.
end module qmmm_ewald_m
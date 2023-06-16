

module ewald
  !! This module contains data related to Ewald summations.
  implicit none

  public :: ewald_coeff
contains

  subroutine ewald_coeff( rcut_ew, ewald_alpha, kewald_cutoff )
    !! Computes Ewald's summation coefficients based on the cut-off radius
    !! passed in the fdf at the begining of the run.
    use precision, only : dp
    use units    , only : pi

    implicit none
    real(dp), intent(in)  :: rcut_ew
      !! Cut off radius for Ewald summations.
    real(dp), intent(out) :: ewald_alpha
      !! Ewald coefficient in the real space.
    real(dp), intent(out) :: kewald_cutoff
      !! Ewald coefficient in the reciprocal space.

    real(dp) :: sfactor

    sfactor = 2.6_dp
    ewald_alpha = ( sfactor / rcut_ew ) **2
    kewald_cutoff = 2.0_dp * sfactor * sqrt( ewald_alpha )
  end subroutine ewald_coeff
end module ewald
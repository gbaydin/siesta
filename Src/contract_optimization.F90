module m_contract_optimization

  implicit none
  private
  public :: calc_dEda


contains

  subroutine calc_dEda(Dmat, Emat)
  ! This subroutine calculates the energy derivative with respect to
  ! contraction coefficients a_iq.
  ! This is done as:
  !
  ! dE/da_iq = 2 * SUM_j ( Dij < prim_q | H | orb_j >  - Eij < prim_q | orb_j >)
  !
  ! Where Dij is the density matrix in the contracted orbital basis, and Eij is
  ! the energy density matrix in that same basis.  We obtain the other terms
  ! from H in the primitive basis and S in the primitive basis, respectively.
  ! We also abuse the fact that Dij and Eij are symmetrical.

    implicit none

    integer , intent(in) :: nSpin
    real(dp), intent(in) :: Dmat(:,nSpin) ! Density matrix elements
    real(dp), intent(in) :: Emat(:,nSpin) ! Energy density matrix elements

    integer :: io, iio

    real(dp) :: Etmp, Dtmp


  end subroutine calc_dEda

end module m_contract_optimization
! ---
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt .
! See Docs/Contributors.txt for a list of contributors.
! ---
module m_siesta_forces_cont
  implicit none
  private
  public :: siesta_forces_contracted


contains

subroutine siesta_forces_contracted(istep)
  use m_siesta_forces, only: siesta_forces

  implicit none
  integer, intent(in) :: istep


  logical :: adjust_contractions, converged
  integer :: niter, iter

  adjust_contractions = .false.
  ! Add a verification for istep and set the above
  ! variable accordingly.

  ! Early return if we do not need to re-
  ! calculate the contraction coefficients.
  if (.not. adjust_contractions) then
    call siesta_forces(istep)
    return
  endif

  niter = 50
  iter  = 0
  converged = .false.
  do while (iter < niter)
    iter = iter +1

    call siesta_forces(istep)
    ! call setup_primitive_data()                  ! Calculate S and H
    ! call advance_coefficients(H, S, Dmat, EDmat) ! Advances coefficients, and checks convergence.

    if (converged) exit
  enddo

end subroutine siesta_forces_contracted


subroutine setup_primitive_data()
  implicit none

end subroutine setup_primitive_data

end module m_siesta_forces_cont
! ---
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt .
! See Docs/Contributors.txt for a list of contributors.
! ---
!
module contract_diis
  !! This module contains routines to optimise orbital contraction coefficients
  !! using the Direct Inversion of the Iterative Subspace method, using the
  !! dEda gradients as the error. The original idea comes from the OpenMX
  !! software.
  !!   This method is currently NOT recommended, since CG and, in particular,
  !! LBFGS work MUCH better. But it is kept here in case a difficult case needs
  !! it.
  !!
  !! Relevant input options are:
  !!
  !!   * Basis.Contraction.DIIS (false): If true, enables DIIS instead of
  !!                                     other optimisers.
  !!   * Basis.Contraction.nDIIS (5): The number of arrays to keep in the DIIS
  !!                                  history; also, the size of the DIIS
  !!                                  matrix Emat (DIIS_mat)
  !!   * Basis.Contraction.DIISstart (3): Do this number of steepest descent
  !!                                      steps before starting DIIS (minus 1).
  !!   * Basis.Contraction.DIISstep (0.5): This value moderates the derivative
  !!                                       contribution when building coefficients
  !!                                       after this. Touching it is not
  !!                                       recommended in general.
  use precision, only: dp
  implicit none

  public :: coef_diis_advance       ! Store matrices, get new coefficients.
  public :: coef_diis_end           ! Deallocate all arrays.
  public :: do_coef_diis            ! Checks if we are doing DIIS or not.
  public :: set_coef_diis           ! Reads input options.

  private
  logical :: advance_with_diis = .false.
    !! Are we doing DIIS?
  integer :: diis_dim   = 5
    !! Size of the DIIS arrays.
  integer :: diis_dim2  = 1
    !! Min( n_iterations, diis_dim )
  integer :: diis_start = 3
    !! Start DIIS at this step.
  real(dp):: diis_step  = 0.5_dp
    !! Gradient contribution to final coefficients.
  integer :: coef_size  = 0
    !! Total number of coefficients.

  real(dp), pointer, dimension(:,:) :: coef_hist
    !! Coefficient history.
  real(dp), pointer, dimension(:,:) :: deriv_hist
    !! Derivative history.
  real(dp), pointer, dimension(:,:) :: DIIS_mat
    !! DIIS Matrix to solve.
  real(dp), pointer, dimension(:)   :: ccoef
    !! New (extrapolated) coefficients.

contains
  function do_coef_diis() result( do_diis )
    !! Checks if we are using DIIS.
    implicit none
    logical :: do_diis
    do_diis = advance_with_diis
  end function do_coef_diis

  subroutine set_coef_diis()
    !! Reads input options for DIIS.
    use fdf, only : fdf_get
    implicit none
    advance_with_diis = fdf_get( 'Basis.Contraction.DIIS', advance_with_diis )

    if ( do_coef_diis() ) then
      diis_dim   = fdf_get( 'Basis.Contraction.nDIIS'    , diis_dim   )
      diis_start = fdf_get( 'Basis.Contraction.DIISstart', diis_start )
      diis_step  = fdf_get( 'Basis.Contraction.DIISstep' , diis_step  )
    endif
  end subroutine set_coef_diis

  subroutine coef_diis_end()
    !! Deallocates all arrays and resets diis_dim2.
    use alloc, only : de_alloc
    implicit none
    diis_dim2 = 1
    call de_alloc( coef_hist , "coef_hist" , "coef_diis_end" )
    call de_alloc( deriv_hist, "deriv_hist", "coef_diis_end" )
    call de_alloc( DIIS_mat  , "DIIS_mat"  , "coef_diis_end" )
    call de_alloc( ccoef     , "ccoef"     , "coef_diis_end" )
  end subroutine coef_diis_end

  subroutine coef_diis_advance( )
    !! Main subroutine, stores old coefficients and solves the
    !! DIIS problem to obtain the new ones.
    use contract_basis_c, only : set_coefs_by_array
    use m_svd           , only : solve_with_svd
    use precision       , only : dp
    implicit none
    integer               :: idim, jdim, info
    real(dp), allocatable :: Emat(:,:), Bvec(:), DIIS_coefs(:)

    call coef_diis_store()
    call coef_build_diis_mat()
    ccoef(1:coef_size) = 0.0_dp

    ! We don't have enough matrices stored, to we just
    ! move by steepest descent.
    if ( diis_dim2 <= diis_dim ) diis_dim2 = diis_dim2 +1
    if ( diis_dim2 < diis_start )  then
      ccoef(1:coef_size) = coef_hist(1:coef_size, diis_dim2-1)
      do jdim = 1, coef_size
        ccoef(jdim) = ccoef(jdim) - diis_step * deriv_hist(jdim, diis_dim2-1)
      enddo
      call set_coefs_by_array( ccoef )
      return
    endif

    ! We need to solve the DIIS problem.
    ! For this we create an auxiliary matrix, which should
    ! be the same as the error matrix (DIIS_mat) but with
    ! an additional row and column containing -1, and 0 in the
    ! diagonal.
    allocate( Emat(diis_dim2, diis_dim2) )
    do idim = 1, diis_dim2-1
      do jdim = 1, diis_dim2-1
        Emat(idim, jdim) = DIIS_mat(idim, jdim)
      enddo

      Emat(idim, diis_dim2) = -1.0_dp
      Emat(diis_dim2, idim) = -1.0_dp
    enddo
    Emat(diis_dim2, diis_dim2) = 0.0_dp

    ! We then create the B solution vector, which should be 0
    ! except in the last position, which should be -1.
    allocate( Bvec(diis_dim2) )
    Bvec(1:diis_dim2-1) =  0.0_dp
    Bvec(diis_dim2)     = -1.0_dp

    ! Then we need to solve EMAT * C = B, with C being the
    ! final coefficient vector.
    allocate( DIIS_coefs(diis_dim2) )
    call solve_with_svd( Emat, Bvec, DIIS_coefs, info, rcond = 1d-8 )

    ! Finally, we update the contraction coefficients.
    do idim = 1, diis_dim2 -1
      do jdim = 1, coef_size
        ! I'm not sure why we are involving the derivative here,
        ! but the guys at openMx also do it. Some tests indicated that
        ! DIIS may get stuck if we do not include that component.
        ccoef(jdim) = ccoef(jdim) + coef_hist(jdim, idim) * DIIS_coefs(idim) &
                     - diis_step * deriv_hist(jdim, idim) * DIIS_coefs(idim)
      enddo
    enddo
    call set_coefs_by_array( ccoef )

    deallocate( Bvec, Emat, DIIS_coefs )
  end subroutine coef_diis_advance

  ! PRIVATE SUBROUTINES
  subroutine coef_diis_start()
    !! Allocates DIIS arrays and matrices.
    use alloc           , only : re_alloc, de_alloc
    use contract_basis_c, only : get_total_coefs
    use precision       , only : dp

    implicit none
    coef_size = get_total_coefs()

    nullify( coef_hist, deriv_hist, DIIS_mat, ccoef )
    call re_alloc( coef_hist , 1, coef_size, 1, diis_dim, "coef_hist" , &
                  "coef_diis_start" )
    call re_alloc( deriv_hist, 1, coef_size, 1, diis_dim, "deriv_hist", &
                  "coef_diis_start" )
    call re_alloc( DIIS_mat  , 1, diis_dim , 1, diis_dim, "DIIS_mat"  , &
                  "coef_diis_start" )
    call re_alloc( ccoef     , 1, coef_size, "ccoef", "coef_diis_start" )

    coef_hist  = 0.0_dp
    deriv_hist = 0.0_dp
    DIIS_mat   = 0.0_dp
  end subroutine coef_diis_start

  subroutine coef_diis_store()
    !! We store here the current contraction coefficients.
    use contract_basis_c, only : cpy_coefs_to_array, cpy_deriv_to_array
    implicit none
    integer :: idim

    if ( diis_dim2 == 1 ) call coef_diis_start()

    if ( diis_dim2 <= diis_dim ) then
      call cpy_coefs_to_array( coef_hist(:, diis_dim2)  )
      call cpy_deriv_to_array( deriv_hist(:, diis_dim2) )
    else
      do idim = 1, diis_dim -1
        coef_hist(:,idim)  = coef_hist(:,idim+1)
        deriv_hist(:,idim) = deriv_hist(:,idim+1)
      enddo

      call cpy_coefs_to_array( coef_hist (:, diis_dim) )
      call cpy_deriv_to_array( deriv_hist(:, diis_dim) )
    endif
  end subroutine coef_diis_store

  subroutine coef_build_diis_mat( )
    !! We build the DIIS matrix we need to solve later.
    use precision       , only: dp
    implicit none
    integer  :: icoef, idim, jdim
    real(dp) :: mat_elem

    if ( diis_dim2 <= diis_dim ) then
      ! We just update the last row/column
      do idim = 1, diis_dim2
        mat_elem = 0.0_dp

        do icoef = 1, coef_size
          mat_elem = mat_elem + &
                     deriv_hist(icoef, idim) * deriv_hist(icoef, diis_dim2)
        enddo

        DIIS_mat(idim, diis_dim2) = mat_elem
        DIIS_mat(diis_dim2, idim) = mat_elem
      enddo
    else
      ! We first move/reaccomodate previous results.
      do idim = 1, diis_dim -1
        do jdim = idim, diis_dim -1
          DIIS_mat(idim, jdim) = DIIS_mat(idim+1, jdim+1)
          DIIS_mat(jdim, idim) = DIIS_mat(jdim+1, idim+1)
        enddo
      enddo

      ! Then we calculate the last contribution.
      do idim = 1, diis_dim
        mat_elem = 0.0_dp

        do icoef = 1, coef_size
          mat_elem = mat_elem + &
                     deriv_hist(icoef, idim) * deriv_hist(icoef, diis_dim)
        enddo

        DIIS_mat(idim, diis_dim) = mat_elem
        DIIS_mat(diis_dim, idim) = mat_elem
      enddo
    endif
  end subroutine coef_build_diis_mat
end module contract_diis
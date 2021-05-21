module m_contract_diis
  use precision, only: dp
  implicit none

  private
  integer :: diis_dim  = 10
  integer :: diis_dim2 = 1
  integer :: coef_size = 0
  logical :: diis_started = .false.
  real(dp), pointer, dimension(:,:) :: coef_hist
  real(dp), pointer, dimension(:,:) :: deriv_hist
  real(dp), pointer, dimension(:,:) :: DIIS_mat

  public :: coef_diis_advance
contains

  subroutine coef_diis_start()
    use alloc         , only : re_alloc, de_alloc
    use contract_basis, only : get_total_coefs
    use precision     , only : dp

    implicit none
    coef_size = get_total_coefs()

    nullify( coef_hist, deriv_hist, DIIS_mat )
    call re_alloc( coef_hist , 1, coef_size, 1, diis_dim, "coef_hist" , &
                  "coef_diis_start" )
    call re_alloc( deriv_hist, 1, coef_size, 1, diis_dim, "deriv_hist", &
                  "coef_diis_start" )
    call re_alloc( DIIS_mat  , 1, diis_dim , 1, diis_dim, "DIIS_mat"  , &
                  "coef_diis_start" )

    coef_hist  = 0.0_dp
    deriv_hist = 0.0_dp
    DIIS_mat   = 0.0_dp
  end subroutine coef_diis_start

  subroutine coef_diis_store()
    use contract_basis, only : backup_coefs, backup_derivs
    implicit none
    integer :: idim

    if ( diis_dim2 == 1 ) call coef_diis_start()

    if ( diis_dim2 <= diis_dim ) then
      call backup_coefs ( coef_hist(:, diis_dim2)  )
      call backup_derivs( deriv_hist(:, diis_dim2) )
    else
      do idim = 1, diis_dim -1
        coef_hist(:,idim)  = coef_hist(:,idim+1)
        deriv_hist(:,idim) = deriv_hist(:,idim+1)
      enddo

      call backup_coefs ( coef_hist (:, diis_dim) )
      call backup_derivs( deriv_hist(:, diis_dim) )
    endif

    call coef_build_diis_mat()
  end subroutine coef_diis_store

  subroutine coef_build_diis_mat()
    use precision, only: dp
    use contract_basis, only: move_coefs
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

  subroutine coef_diis_advance( deriv_sum )
    use contract_basis, only : move_coefs, set_coef_by_array
    use m_svd         , only : solve_with_svd
    use precision     , only : dp
    implicit none
    real(dp), intent(in) :: deriv_sum

    integer :: idim, jdim, info
    real(dp), allocatable :: Emat(:,:), Bvec(:), DIIS_coefs(:), ccoef(:)

    call coef_diis_store()
    call coef_build_diis_mat()

    ! We don't have enough matrices stored, to we just
    ! move by steepest descent.
    if ( diis_dim2 <= diis_dim ) diis_dim2 = diis_dim2 +1
    if ( diis_dim2 <= 2 )  then
      call move_coefs( 0.1_dp )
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
    allocate( ccoef( coef_size ) )
    ccoef(:) = 0.0_dp
    do idim = 1, diis_dim2 -1
      do jdim = 1, coef_size
        ! I'm not sure why we are involving the derivative here,
        ! but the guys at openMx also do it.
        ccoef(jdim) = ccoef(jdim) + coef_hist(jdim, idim) * DIIS_coefs(idim) &
                         - 0.5_dp * deriv_hist(jdim, idim) * DIIS_coefs(idim)
      enddo
    enddo
    call set_coef_by_array( ccoef )

    deallocate( Bvec, Emat, DIIS_coefs, ccoef )
  end subroutine coef_diis_advance
end module m_contract_diis
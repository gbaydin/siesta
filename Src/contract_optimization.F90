module m_contract_opt
  use precision, only: dp
  ! This module loans heavily from contract communication, even though the
  ! purpose is entirely different.
  ! In this case, we need to transfer data FROM the contracted space TO
  ! the primitive in order to calculate energy derivatives of the energy
  ! with respect to the contracction coefficients, to then calculate
  ! the new coefficients after an outer SCF cycle.
  implicit none
  public :: advance_coefficients       ! Performs a coefficient move step.
  public :: cont_minimizer_end
  public :: set_minimizer
  public :: needs_preconditioner

  real(dp), pointer, dimension(:), public :: LinearPrec

  private
  real(dp), pointer, dimension(:)   :: Xvec
  real(dp), pointer, dimension(:)   :: Xvec_old
  real(dp), pointer, dimension(:)   :: Gvec
  real(dp), pointer, dimension(:)   :: Gvec_old
  ! Descent direction (calculation depends on method).
  real(dp), pointer, dimension(:)   :: D_direction

  ! Only used in BFGS
  real(dp), pointer, dimension(:,:) :: BFGS_aux
  real(dp), pointer, dimension(:,:) :: BFGS_H
  real(dp), pointer, dimension(:)   :: BFGS_s
  real(dp), pointer, dimension(:)   :: BFGS_y

  ! Only used in LBFGS
  real(dp), pointer, dimension(:,:) :: LBFGS_y
  real(dp), pointer, dimension(:,:) :: LBFGS_s

  type min_control_base
    logical  :: init     = .false.
    logical  :: first    = .true.
    logical  :: use_prec = .true. ! Use preconditioner
    integer  :: icontrol = 0
    integer  :: nelems   = 0
    integer  :: mintype  = 0  ! 0 = mixed, 1 = CG, 2 = LBFGS, 3 = BFGS
    integer  :: LBFGSm   = 15 ! Amount LBFGS history to hold
    integer  :: LBFGSn   = 0  ! Current amout of LBFGS searches
    real(dp) :: CGtoN= 0.5_dp ! Threshold for CG->BFGS switch
    real(dp) :: gmod = 0.0_dp
    real(dp) :: x1   = 0.0_dp
    real(dp) :: x2   = 0.0_dp
    real(dp) :: x0   = 0.0_dp
    real(dp) :: y1   = 0.0_dp
    real(dp) :: y2   = 0.0_dp
    real(dp) :: hmod = 0.0_dp
    real(dp) :: hmax = 0.0_dp
    real(dp) :: dx   = 0.0_dp
  end type min_control_base
  type(min_control_base) :: minctrl

contains

  subroutine cont_minimizer_end( )
    use alloc, only : de_alloc
    implicit none
    call de_alloc( Xvec       , 'Xvec'       , 'cont_minimizer_reset' )
    call de_alloc( Xvec_old   , 'Xvec_old'   ,  'cont_minimizer_reset' )
    call de_alloc( Gvec       , 'Gvec'       , 'cont_minimizer_reset' )
    call de_alloc( Gvec_old   , 'Gvec_old'   , 'cont_minimizer_reset' )
    call de_alloc( D_direction, 'D_direction', 'cont_minimizer_reset' )
    call de_alloc( LinearPrec , 'LinearPrec' , 'cont_minimizer_reset' )

    call de_alloc( BFGS_aux   , 'BFGS_aux'   , 'cont_minimizer_reset' )
    call de_alloc( BFGS_H     , 'BFGS_H'     , 'cont_minimizer_reset' )
    call de_alloc( BFGS_s     , 'BFGS_s'     , 'cont_minimizer_reset' )
    call de_alloc( BFGS_y     , 'BFGS_y'     , 'cont_minimizer_reset' )

    call de_alloc( LBFGS_s    , 'LBFGS_s'    , 'cont_minimizer_reset' )
    call de_alloc( LBFGS_y    , 'LBFGS_y'    , 'cont_minimizer_reset' )
  end subroutine cont_minimizer_end

  subroutine set_minimizer()
    use alloc           , only : re_alloc
    use contract_basis_c, only : get_total_coefs
    use fdf             , only : fdf_get
    implicit none
    integer :: CG_size
    minctrl%mintype  = fdf_get( "Basis.Contraction.Minimizer", 2 )
    minctrl%use_prec = fdf_get( "Basis.Contraction.Preconditioner", .true. )

    if ( minctrl%mintype == 0 ) &
         minctrl%CGtoN = fdf_get( "Basis.Contraction.Min.CGtoN", 0.1_dp )

    if ( minctrl%mintype == 0 .or. minctrl%mintype == 2 ) &
         minctrl%LBFGSm = fdf_get( "Basis.Contraction.Min.LBFGSm", 15 )

    if ( .not. minctrl%init ) then
      CG_size           = get_total_coefs()
      minctrl%nelems    = CG_size
      minctrl%init      = .true.

      nullify( D_direction, Xvec, Gvec, Gvec_old )
      call re_alloc( D_direction, 1, CG_size, 'D_direction', &
                      'advance_coefficients')
      call re_alloc( Xvec    , 1, CG_size, 'Xvec'    , 'advance_coefficients' )
      call re_alloc( Gvec    , 1, CG_size, 'Gvec'    , 'advance_coefficients' )
      call re_alloc( Gvec_old, 1, CG_size, 'Gvec_old', 'advance_coefficients' )

      if ( minctrl%use_prec ) then
        call re_alloc( LinearPrec, 1, CG_size, 'Gvec_old', 'advance_coefficients' )
        LinearPrec(:) = 0.0_dp
      endif

      if ( minctrl%mintype /= 1 ) then
        nullify( Xvec_old )
        call re_alloc( Xvec_old, 1, CG_size, 'Xvec_old', &
                        'advance_coefficients' )

        if ( minctrl%mintype == 3 ) then
          call init_BFGS( minctrl%nelems )
        else
          call init_LBFGS( minctrl%nelems )
        endif
      endif
    endif
  end subroutine set_minimizer

  function needs_preconditioner() result ( needIt )
    implicit none
    logical :: needIt
    needIt = minctrl%use_prec
  end function needs_preconditioner

  subroutine advance_coefficients( nuat, isa, doing_lm, max_deriv )
    use atmfuncs      , only : nofis, noprims
    use contract_basis, only : cont_deriv, cont_coef, set_coef
    use precision     , only : dp

#ifdef MPI
    use mpi_siesta, only : MPI_COMM_WORLD, MPI_ALLREDUCE, MPI_double_precision, &
                           MPI_sum
    use parallel  , only : nodes
    use precision , only : dp
#endif

    implicit none
    integer , intent(in)  :: nuat
    integer , intent(in)  :: isa(*)
    real(dp), intent(in)  :: max_deriv
    logical , intent(out) :: doing_lm

    real(dp), external :: ddot
    integer  :: ipr, ioa, is, ia, jpc
    logical  :: init_h = .false., switch_CG = .false.

#ifdef MPI
    integer :: MPI_error
#endif

    call timer('advance_coefficients', 1)

    if ( minctrl%use_prec ) then
#ifdef MPI
      Gvec(:) = LinearPrec(:)
      call MPI_ALLREDUCE( Gvec, LinearPrec, minctrl%nelems, &
                          MPI_double_precision, MPI_sum, MPI_COMM_WORLD, &
                          MPI_error )
#endif
      ! In the preconditioner should be the INVERSE of the hessian,
      ! so we take that into account here. Also, we turn values of zero
      ! to 1 to avoid calculation issues.
      do jpc = 1, minctrl%nelems
        if ( abs(LinearPrec(jpc)) < 1D-5 ) then
          LinearPrec(jpc) = 1.0_dp
        else
          LinearPrec(jpc) = 2.0_dp / LinearPrec(jpc)
        endif
      enddo
    endif

    ! We set the CG coordinates and gradients.
    jpc = 0
    do ia = 1, nuat
      is = isa(ia)

      do ioa = 1, nofis(is)
      do ipr = 1, noprims(is)
        jpc = jpc +1
        Xvec(jpc) =  cont_coef(ia, ioa, ipr)
        Gvec(jpc) = -cont_deriv(ia, ioa, ipr)
      enddo
      enddo
    enddo

    doing_lm = .true.
    if ( minctrl%first ) then
      doing_lm      = .false.
      minctrl%first = .false.
      D_direction   = Gvec
      Gvec_old      = Gvec
      minctrl%gMod  = ddot( minctrl%nelems, Gvec, 1, Gvec, 1 )

      if ( minctrl%mintype /= 1 ) then
        Xvec_old = Xvec
        init_h = .true.
      endif
    endif
    switch_CG = (( minctrl%mintype == 0 ) .and. ( max_deriv < minctrl%CGtoN ))
    if ( switch_CG .and. ( minctrl%icontrol == 0 ) ) then
      Xvec_old = Xvec
      minctrl%mintype = 2
    endif

    call get_deltaX( minctrl%nelems, Xvec, D_direction, Gvec, 1.0_dp )
    if ( minctrl%icontrol == 0 ) then
      doing_lm = .false.

      select case ( minctrl%mintype )
      case ( 0, 1 )
        call get_CG_dir()
      case ( 2 )
        call get_LBFGS_dir( minctrl%nelems )
      case ( 3 )
        call get_BFGS_dir( minctrl%nelems, init_h )
      end select
      call get_deltaX( minctrl%nelems, Xvec, D_direction, Gvec, 1.0_dp )
    endif

    jpc = 0
    do ia = 1, nuat
      is = isa(ia)

      do ioa = 1, nofis(is)
      do ipr = 1, noprims(is)
        jpc = jpc +1

        call set_coef(ia, ioa, ipr, Xvec(jpc))
      enddo
      enddo
    enddo

    if ( minctrl%use_prec ) LinearPrec(:) = 0.0_dp
    call timer('advance_coefficients', 2)
  end subroutine advance_coefficients

  subroutine get_deltaX( Nsize, x_vec, h_vec, g_vec, dxMax )
    implicit none
    integer , intent(in)    :: Nsize
    real(dp), intent(in)    :: h_vec(Nsize)
    real(dp), intent(in)    :: g_vec(Nsize)
    real(dp), intent(in)    :: dxMax
    real(dp), intent(inout) :: x_vec(Nsize)

    real(dp), PARAMETER :: FACTOR = 1.6D0
    real(dp) :: ddot
    external :: ddot

    integer  :: icount
    logical  :: get_x
    real(dp) :: xc, yc ! Current x, y


    yc = ddot( Nsize, g_vec, 1, h_vec, 1 )
    xc = minctrl%x0

    get_x = .false.
    select case ( minctrl%icontrol )
    case (0)
      ! First call, initialize everything.
      ! Then prepare things for second call.
      minctrl%y1 = yc
      minctrl%x1 = 0.0_dp
      minctrl%x0 = 0.0_dp

      if ( abs(minctrl%dx) < 1d-16 ) minctrl%dx = dxMax

      minctrl%hMod = sqrt( ddot(Nsize, h_vec, 1, h_vec, 1) )

      do icount = 1, Nsize
        minctrl%hMax = max( minctrl%hMax, abs( h_vec(icount) ) )
      enddo
      xc = min( minctrl%dx / minctrl%hMod, dxMax / minctrl%hMax )

      minctrl%icontrol = 1
    case (1)
      ! INITIALIZE X2,Y2 ON SECOND CALL
      minctrl%x2 = xc ; minctrl%y2 = yc
      minctrl%icontrol = 2
      get_x = .true.
    case (2,4)
      ! SHIFT INTERVAL USING NEW POINT
      minctrl%x1 = minctrl%x2 ; minctrl%x2 = xc
      minctrl%y1 = minctrl%y2 ; minctrl%y2 = yc
      get_x = .true.
    case (3)
      ! IF ROOT WAS FOUND IN LAST CALL, ALL IS DONE NOW
      minctrl%icontrol = 0
    end select

    if ( get_x ) then
      if ( minctrl%y2 > 0.0_dp ) then
        ! ROOT NOT BRACKETED YET. TRY NEW RIGHT BRACKET
        xc = minctrl%x2 &
          + min( FACTOR * ( minctrl%x2 - minctrl%x1 ), dxMax / minctrl%hMax )
        minctrl%icontrol = 4
      else
        ! INTERPOLATE FOR ROOT AND RETURN TO CALCULATE LAST GRADIENT
        xc = ( minctrl%x1 * minctrl%y2 - minctrl%x2 * minctrl%y1 ) &
           / ( minctrl%y2 - minctrl%y1 )
        minctrl%icontrol = 3
      endif
    endif

    ! STORE CONTROL PARAMETERS AND SET NEW POINT
    x_vec(:) = x_vec(:) + h_vec(:) * ( xc - minctrl%x0 )

    minctrl%dx = abs(xc) * minctrl%hMod
    minctrl%x0 = xc
  end subroutine get_deltaX

  subroutine get_CG_dir( )
    use precision, only : dp

    implicit none
    real(dp), external :: ddot
    real(dp) :: gamma_CG, tmp

    tmp      = ddot( minctrl%nelems, Gvec, 1, Gvec, 1 )
    gamma_CG = ( tmp - ddot( minctrl%nelems, Gvec_old, 1, Gvec, 1 ) ) &
                / minctrl%gMod

    if ( gamma_CG < 0.0_dp ) gamma_CG = 0.0_dp
    minctrl%gMod   = tmp
    D_direction(:) = Gvec(:) + gamma_CG * D_direction(:)
    Gvec_old(:)    = Gvec(:)
  end subroutine get_CG_dir

  subroutine init_BFGS( Nsize )
    use alloc, only: re_alloc
    implicit none
    integer , intent(in)    :: Nsize

    nullify( BFGS_H, BFGS_aux, BFGS_y, BFGS_s )
    call re_alloc( BFGS_H  , 1, Nsize, 1, Nsize, 'BFGS_H', 'init_BFGS' )
    call re_alloc( BFGS_aux, 1, Nsize, 1, Nsize, 'BFGS_a', 'init_BFGS' )
    call re_alloc( BFGS_y  , 1, Nsize, 'BFGS_y'  , 'init_BFGS' )
    call re_alloc( BFGS_s  , 1, Nsize, 'BFGS_s'  , 'init_BFGS' )

    BFGS_H(:,:)   = 0.0_dp
    BFGS_aux(:,:) = 0.0_dp
    BFGS_y(:)     = 0.0_dp
    BFGS_s(:)     = 0.0_dp
  end subroutine init_BFGS

  subroutine get_BFGS_dir( Nsize, init_hess )
    use precision       , only : dp

    implicit none
    integer , intent(in)    :: Nsize
    logical , intent(in)    :: init_hess

    external :: ddot
    integer  :: jpc
    real(dp) :: rho_N, ddot

    jpc = 0
    do jpc = 1, Nsize
      BFGS_s(jpc)   = Xvec(jpc) - Xvec_old(jpc)
      Xvec_old(jpc) = Xvec(jpc)

      BFGS_y(jpc)   = Gvec_old(jpc) - Gvec(jpc)
      Gvec_old(jpc) = Gvec(jpc)
    enddo

    rho_N = 1.0_dp / ddot( Nsize, BFGS_y, 1, BFGS_s, 1 )

    if ( init_hess ) then
      do jpc = 1, Nsize
        BFGS_H(jpc,jpc) = 1.0_dp
      enddo
    endif

    ! Right hand side term: RHS = I - r * y * s^T
    BFGS_aux = - rho_N * matmul( &
                  reshape(BFGS_y, (/Nsize,1/)), reshape(BFGS_s, (/1,Nsize/)) )
    do jpc = 1, Nsize
      BFGS_aux(jpc,jpc) = BFGS_aux(jpc,jpc) + 1.0_dp
    enddo

    ! TMP = H(k-1) * RHS
    BFGS_H = matmul( BFGS_H, BFGS_aux )

    ! Left hand side: LHS = I - r * s * y^T
    BFGS_aux = - rho_N * matmul( &
                  reshape(BFGS_s, (/Nsize,1/)), reshape(BFGS_y, (/1,Nsize/)) )
    do jpc = 1, Nsize
      BFGS_aux(jpc,jpc) = BFGS_aux(jpc,jpc) + 1.0_dp
    enddo

    ! TMP = LHS * H(k-1) * RHS
    BFGS_H = matmul( BFGS_aux, BFGS_H )

    ! Final step H(k) = LHS * H(k-1) * RHS + r * s * s^T
    BFGS_aux = rho_N * matmul( &
                reshape(BFGS_s, (/Nsize,1/)), reshape(BFGS_s, (/1,Nsize/)) )
    BFGS_H = BFGS_H + BFGS_aux

    ! And now, we update the direction.
    D_direction = matmul( BFGS_H, Gvec )
  end subroutine get_BFGS_dir

  subroutine init_LBFGS( Nsize )
    use alloc, only: re_alloc
    implicit none
    integer , intent(in)    :: Nsize

    nullify( LBFGS_y, LBFGS_s )
    call re_alloc( LBFGS_y , 1, Nsize, 1, minctrl%LBFGSm, &
                  'LBFGS_y', 'init_LBFGS' )
    call re_alloc( LBFGS_s , 1, Nsize, 1, minctrl%LBFGSm, &
                  'LBFGS_s', 'init_LBFGS' )

    LBFGS_y(:,:) = 0.0_dp
    LBFGS_s(:,:) = 0.0_dp
  end subroutine init_LBFGS

  subroutine get_LBFGS_dir( Nsize )
    use precision       , only : dp

    implicit none
    integer , intent(in) :: Nsize

    external :: ddot
    integer  :: jpc, idim
    real(dp) :: rho_inv, tmp, ddot
    real(dp), allocatable :: alpha_i(:)

    ! Update S and Y matrices.
    if ( minctrl%LBFGSn < minctrl%LBFGSm ) then
      minctrl%LBFGSn = minctrl%LBFGSn +1

      jpc = 0
      do jpc = 1, Nsize
        LBFGS_s(jpc, minctrl%LBFGSn) = Xvec(jpc) - Xvec_old(jpc)
        LBFGS_y(jpc, minctrl%LBFGSn) = Gvec_old(jpc) - Gvec(jpc)
      enddo
    else
      do idim = 1, minctrl%LBFGSm -1
        LBFGS_s(:,idim) = LBFGS_s(:,idim+1)
        LBFGS_y(:,idim) = LBFGS_y(:,idim+1)
      enddo

      do jpc = 1, Nsize
        LBFGS_s(jpc, minctrl%LBFGSm) = Xvec(jpc) - Xvec_old(jpc)
        LBFGS_y(jpc, minctrl%LBFGSm) = Gvec_old(jpc) - Gvec(jpc)
      enddo
    endif

    Xvec_old(:) = Xvec(:)
    Gvec_old(:) = Gvec(:)

    if ( minctrl%LBFGSn == 1 ) then
      D_direction(:) = Gvec(:)
      return
    endif

    allocate( alpha_i(minctrl%LBFGSn -1) )

    ! Build Q vector
    D_direction(:) = Gvec(:)
    do idim = minctrl%LBFGSn -1, 1, -1
      rho_inv = ddot( Nsize, LBFGS_y(:,idim), 1, LBFGS_s(:,idim), 1 )
      tmp     = ddot( Nsize, LBFGS_s(:,idim), 1, D_direction(:), 1 ) / rho_inv
      alpha_i(idim) = tmp

      D_direction(:) = D_direction(:) - tmp * LBFGS_y(:,idim)
    enddo

    ! In the original BFGS algorithm, we get the -Direction and use
    ! the gradient G, while here we have -G. We hide this differences
    ! in the sign of the "tmp" variable in the follwing lines.
    idim = minctrl%LBFGSn -1
    tmp =   ddot( Nsize, LBFGS_y(:,idim), 1, LBFGS_y(:,idim), 1 )
    tmp = - ddot( Nsize, LBFGS_s(:,idim), 1, LBFGS_y(:,idim), 1 ) / tmp

    ! We begin R vector as R = H0 * Q, where H0 is an approximation
    ! to the inverse Hessian.
    if ( minctrl%use_prec ) then
      ! The preconditioner here is the H0 aproximation itself, which
      ! is a diagonal matrix.
      do jpc = 1, Nsize
        D_direction(jpc)  = LinearPrec(jpc) * D_direction(jpc)
      enddo
    else
      ! Without preconditioner, we choose the inverse Hessian
      ! approximation as gamma_k * I. Therefore, the result is
      ! the same as multiplying Q by an scalar gamma_k.

      D_direction(:) = tmp * D_direction(:)
    endif

    ! We now construct the R vector in a similar way as Q.
    do idim = 1, minctrl%LBFGSn -1
      rho_inv = ddot( Nsize, LBFGS_y(:,idim), 1, LBFGS_s(:,idim), 1 )
      tmp     = ddot( Nsize, LBFGS_y(:,idim), 1, D_direction(:), 1 )

      tmp = alpha_i(idim) - tmp / rho_inv
      D_direction(:) = D_direction(:) + tmp * LBFGS_s(:,idim)
    enddo
    D_direction(:) = - D_direction(:)
    deallocate( alpha_i )
  end subroutine get_LBFGS_dir
end module m_contract_opt

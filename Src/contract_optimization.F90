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

  private
  real(dp), pointer, dimension(:)   :: CG_x
  real(dp), pointer, dimension(:)   :: CG_x_old
  real(dp), pointer, dimension(:)   :: CG_g
  real(dp), pointer, dimension(:)   :: CG_g_old
  real(dp), pointer, dimension(:)   :: CG_direction

  real(dp), pointer, dimension(:,:) :: NEWT_aux
  real(dp), pointer, dimension(:,:) :: NEWT_H
  real(dp), pointer, dimension(:)   :: NEWT_s
  real(dp), pointer, dimension(:)   :: NEWT_y

  type min_control_base
    logical  :: init     = .false.
    logical  :: first    = .true.
    integer  :: icontrol = 0
    integer  :: nelems   = 0
    integer  :: mintype  = 0 ! 1 = CG, 2 = BFGS, 3 = mixed
    real(dp) :: CGtoN= 0.5_dp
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
    call de_alloc( CG_x        , 'CG_x'        , 'cont_minimizer_reset' )
    call de_alloc( CG_x_old    , 'CG_x_old    ', 'cont_minimizer_reset' )
    call de_alloc( CG_g        , 'CG_g        ', 'cont_minimizer_reset' )
    call de_alloc( CG_g_old    , 'CG_g_old    ', 'cont_minimizer_reset' )
    call de_alloc( CG_direction, 'CG_direction', 'cont_minimizer_reset' )
    call de_alloc( NEWT_aux    , 'NEWT_aux    ', 'cont_minimizer_reset' )
    call de_alloc( NEWT_H      , 'NEWT_H      ', 'cont_minimizer_reset' )
    call de_alloc( NEWT_s      , 'NEWT_s      ', 'cont_minimizer_reset' )
    call de_alloc( NEWT_y      , 'NEWT_y      ', 'cont_minimizer_reset' )
  end subroutine cont_minimizer_end

  subroutine set_minimizer()
    use fdf, only : fdf_get
    implicit none
    if ( minctrl%mintype == 0 ) &
         minctrl%mintype = fdf_get( "Basis.Contraction.Minimizer", 3 )

    if ( minctrl%mintype == 3 ) &
         minctrl%CGtoN = fdf_get( "Basis.Contraction.Min.CGtoN", 0.5_dp )
  end subroutine set_minimizer

  subroutine advance_coefficients( nuat, isa, doing_lm, max_deriv )
    use atmfuncs        , only : nofis, noprims
    use alloc           , only : re_alloc
    use contract_basis  , only : cont_deriv, cont_coef, set_coef
    use contract_basis_c, only : get_total_coefs
    ! use parallel      , only : Node, Nodes
    ! use parallelsubs  , only : GlobalToLocalPrim
    use precision       , only : dp

    implicit none
    integer , intent(in)  :: nuat
    integer , intent(in)  :: isa(*)
    real(dp), intent(in)  :: max_deriv
    logical , intent(out) :: doing_lm

    real(dp), external :: ddot
    integer  :: ipr, ioa, is, ia, jpc, CG_size
    real(dp) :: xtol

    call timer('advance_coefficients', 1)

    if ( .not. minctrl%init ) then
      CG_size        = get_total_coefs()
      minctrl%nelems = CG_size
      minctrl%init   = .true.

      nullify( CG_direction, CG_x, CG_g, CG_g_old )
      call re_alloc( CG_direction, 1, CG_size, 'CG_direction', &
                     'advance_coefficients')
      call re_alloc( CG_x    , 1, CG_size, 'CG_x'    , 'advance_coefficients' )
      call re_alloc( CG_g    , 1, CG_size, 'CG_g'    , 'advance_coefficients' )
      call re_alloc( CG_g_old, 1, CG_size, 'CG_g_old', 'advance_coefficients' )

      if ( minctrl%mintype > 1 ) then
        nullify( CG_x_old )
        call re_alloc( CG_x_old, 1, CG_size, 'CG_x_old', 'advance_coefficients' )
      endif
    endif

    ! We set the CG coordinates and gradients.
    jpc = 0
    do ia = 1, nuat
      is = isa(ia)

      do ioa = 1, nofis(is)
      do ipr = 1, noprims(is)
        jpc = jpc +1
        CG_x(jpc) =  cont_coef(ia, ioa, ipr)
        CG_g(jpc) = -cont_deriv(ia, ioa, ipr)
      enddo
      enddo
    enddo

    doing_lm = .true.
    if ( minctrl%first ) then
      doing_lm      = .false.
      minctrl%first = .false.
      CG_direction  = CG_g
      CG_g_old      = CG_g
      minctrl%gMod  = ddot( minctrl%nelems, CG_g, 1, CG_g, 1 )

      if ( minctrl%mintype == 2 ) then
        call get_BFGS_dir( nuat, isa, minctrl%nelems, .true. )
        CG_x_old = CG_x
      endif
    endif
    if ( minctrl%mintype == 3 ) then
      if ( max_deriv < minctrl%CGtoN .and. minctrl%icontrol == 0 ) then
        minctrl%mintype = 2
        call get_BFGS_dir( nuat, isa, minctrl%nelems, .true. )
        CG_x_old = CG_x
      endif
    endif

    xtol = 1.0_dp
    if ( max_deriv < 0.1_dp )    xtol = xtol * 5.0_dp
    if ( max_deriv < 0.001_dp )  xtol = xtol * 10.0_dp
    if ( minctrl%icontrol == 4 ) xtol = xtol * 10.0_dp

    call get_deltaX( minctrl%nelems, CG_x, CG_direction, CG_g, xtol )
    if ( minctrl%icontrol == 0 ) then
      doing_lm = .false.
      select case ( minctrl%mintype )
      case ( 1, 3 )
        call get_CG_dir()
      case ( 2 )
        call get_BFGS_dir( nuat, isa, minctrl%nelems, .false. )
      end select
      call get_deltaX( minctrl%nelems, CG_x, CG_direction, CG_g, xtol )
    endif

    jpc = 0
    do ia = 1, nuat
      is = isa(ia)

      do ioa = 1, nofis(is)
      do ipr = 1, noprims(is)
        jpc = jpc +1

        call set_coef(ia, ioa, ipr, CG_x(jpc))
      enddo
      enddo
    enddo

    call timer('advance_coefficients', 2)
  end subroutine advance_coefficients

  subroutine get_CG_dir( )
    use precision, only : dp

    implicit none
    real(dp), external :: ddot
    real(dp) :: gamma_CG, tmp

    tmp      = ddot( minctrl%nelems, CG_g, 1, CG_g, 1 )
    gamma_CG = ( tmp - ddot( minctrl%nelems, CG_g_old, 1, CG_g, 1 ) ) &
                / minctrl%gMod

    if ( gamma_CG < 0.0_dp ) gamma_CG = 0.0_dp
    minctrl%gMod = tmp
    CG_direction(:) = CG_g(:) + gamma_CG * CG_direction(:)
    CG_g_old(:)     = CG_g(:)
  end subroutine get_CG_dir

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

  subroutine get_BFGS_dir( nuat, isa, Nsize, only_start )
    use alloc           , only : re_alloc
    use atmfuncs        , only : nofis, noprims
    use contract_basis  , only : cont_deriv, cont_coef
    use contract_basis_c, only : get_total_coefs
    use precision       , only : dp

    implicit none
    integer , intent(in)    :: nuat
    integer , intent(in)    :: Nsize
    logical , intent(in)    :: only_start
    integer , intent(in)    :: isa(*)

    external :: ddot
    integer  :: ipr, ioa, is, ia, jpc
    real(dp) :: rho_N, tmp, ddot


    if ( only_start ) then
      nullify( NEWT_H, NEWT_aux, NEWT_y, NEWT_s )
      call re_alloc( NEWT_H  , 1, Nsize, 1, Nsize, 'NEWT_H', 'get_BFGS_dir' )
      call re_alloc( NEWT_aux, 1, Nsize, 1, Nsize, 'NEWT_a', 'get_BFGS_dir' )
      call re_alloc( NEWT_y  , 1, Nsize, 'NEWT_y'  , 'get_BFGS_dir' )
      call re_alloc( NEWT_s  , 1, Nsize, 'NEWT_s'  , 'get_BFGS_dir' )

      NEWT_H(:,:)   = 0.0_dp
      NEWT_aux(:,:) = 0.0_dp
      NEWT_y(:)     = 0.0_dp
      NEWT_s(:)     = 0.0_dp

      jpc = 0
      do ia = 1, nuat
        is = isa(ia)

        do ioa = 1, nofis(is)
        do ipr = 1, noprims(is)
          jpc = jpc +1
          NEWT_H(jpc,jpc) = 1.0_dp
        enddo
        enddo
      enddo
      return
    else

      jpc = 0
      do ia = 1, nuat
        is = isa(ia)

        do ioa = 1, nofis(is)
        do ipr = 1, noprims(is)
          jpc = jpc +1

          tmp = cont_coef(ia, ioa, ipr)
          NEWT_s(jpc)   = CG_x(jpc) - CG_x_old(jpc)
          CG_x_old(jpc) = CG_x(jpc)

          tmp = cont_deriv(ia, ioa, ipr)
          NEWT_y(jpc)   = CG_g_old(jpc) - CG_g(jpc)
          CG_g_old(jpc) = CG_g(jpc)
        enddo
        enddo
      enddo

      rho_N = 1.0_dp / ddot( Nsize, NEWT_y, 1, NEWT_s, 1 )

      ! Right hand side term: RHS = I - r * y * s^T
      NEWT_aux = - rho_N * matmul( &
                   reshape(NEWT_y, (/Nsize,1/)), reshape(NEWT_s, (/1,Nsize/)) )
      do jpc = 1, Nsize
        NEWT_aux(jpc,jpc) = NEWT_aux(jpc,jpc) + 1.0_dp
      enddo

      ! TMP = H(k-1) * RHS
      NEWT_H = matmul( NEWT_H, NEWT_aux )

      ! Left hand side: LHS = I - r * s * y^T
      NEWT_aux = - rho_N * matmul( &
                   reshape(NEWT_s, (/Nsize,1/)), reshape(NEWT_y, (/1,Nsize/)) )
      do jpc = 1, Nsize
        NEWT_aux(jpc,jpc) = NEWT_aux(jpc,jpc) + 1.0_dp
      enddo

      ! TMP = LHS * H(k-1) * RHS
      NEWT_H = matmul( NEWT_aux, NEWT_H )

      ! Final step H(k) = LHS * H(k-1) * RHS + r * s * s^T
      NEWT_aux = rho_N * matmul( &
                 reshape(NEWT_s, (/Nsize,1/)), reshape(NEWT_s, (/1,Nsize/)) )
      NEWT_H = NEWT_H + NEWT_aux

      ! And now, we update the direction.
      CG_direction = matmul( NEWT_H, CG_g )
    endif
  end subroutine get_BFGS_dir
end module m_contract_opt

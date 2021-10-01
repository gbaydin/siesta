!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module m_contract_opt
  !   This module contains routines to advance the contraction coefficients
  ! each coefficient minimisation step.
  !   We can do so using two possible minimisers: CG (conjugate gradients)
  ! or LBFGS (Limited memory Broyden Fletcher Goldfarb Shanno algorithm).
  ! A very good description and fundamentation of both can be found in the
  ! book Numerical Optimization, by Nocedal and Wright.
  !
  !   The routines here draw a bit from conjr module, mainly the get_deltaX
  ! subroutine and the minctrl data structure. Essentialy, we do not change
  ! the descent direction every step, but rather only once we found the
  ! minimum in the previous given direction. CG and LBFGS only change the
  ! way said descent direction is calculated, and have no power whatsoever
  ! over how the minimum is found in that direction.
  !
  ! A summary of relevant input options is given below:
  !  * Basis.Contraction.Minimizer (2) can be 2 (LBFGS), 1 (CG) or 0, which
  !                                    starts from CG and then switches to
  !                                    LBFGS.
  !  * Basis.Contraction.Min.Preconditioner: indicates whether we use or not
  !                                          the linear H0 preconditioner.
  !                                          Defaults to true if LBFGS is
  !                                          chosen, and to false in CG.
  !  * Basis.Contraction.Min.CGtoN (0.1): In the case of using mixed (0)
  !                                       minimisation, this indicates the
  !                                       threshold value for the maximum
  !                                       gradient at which we change CG for
  !                                       LBFGS.
  !  * Basis.Contraction.Min.LBFGSm (15): The amount of previous information
  !                                       to store in LBFGS arrays.
  use precision, only: dp

  implicit none
  public :: advance_coefficients    ! Performs a coefficient minimisation step.

  public :: cont_minimizer_end      ! Deallocates arrays and resets variables.

  public :: set_minimizer           ! Reads input options regarding contraction
                                    ! coefficient minimisation.

  public :: reset_minimizer         ! Resets minimiser options and arrays
                                    ! to the starting configuration.

  public :: needs_preconditioner    ! Indicates whether we need to calculate
                                    ! the H0 preconditioner in
                                    ! siesta_forces contracted.

  real(dp), pointer, public :: LinearPrec(:) ! H0 preconditioner array

  private
  real(dp), pointer :: Xvec(:)      ! Current coefficients
  real(dp), pointer :: Xvec_old(:)  ! Previous step's coefficients.
  real(dp), pointer :: Gvec(:)      ! Current "- Gradient"
  real(dp), pointer :: Gvec_old(:)  ! Previous " - Gradient".

  ! Descent direction (calculation depends on method).
  real(dp), pointer :: D_direction(:)

  ! Only used in LBFGS
  real(dp), pointer :: LBFGS_y(:,:)
  real(dp), pointer :: LBFGS_s(:,:)

  type min_control_base
    logical  :: init     = .false. ! Arrays are initialised.
    logical  :: first    = .true.  ! This is the first call.
    logical  :: use_prec = .true.  ! Use preconditioner
    integer  :: icontrol = 0       ! Controls get_deltaX.
    integer  :: nelems   = 0       ! Number of coefficients.
    integer  :: mintype  = 0       ! 0 = mixed, 1 = CG, 2 = LBFGS.
    integer  :: LBFGSm   = 15      ! Amount LBFGS history to hold.
    integer  :: LBFGSn   = 0       ! Current amout of LBFGS searches.
    real(dp) :: CGtoN= 0.5_dp      ! Threshold for CG->BFGS switch.
    real(dp) :: gmod = 0.0_dp      ! Current gradient norm. Then all
    real(dp) :: x1   = 0.0_dp      !  of the following are basically
    real(dp) :: x2   = 0.0_dp      !  used by get_deltaX in order to
    real(dp) :: x0   = 0.0_dp      !  find the minimum in each direction.
    real(dp) :: y1   = 0.0_dp
    real(dp) :: y2   = 0.0_dp
    real(dp) :: hmod = 0.0_dp
    real(dp) :: hmax = 0.0_dp
    real(dp) :: dx   = 0.0_dp
  end type min_control_base

  type(min_control_base) :: minctrl     ! Minimisation control structure.
  type(min_control_base) :: minctrl_bak ! Backup for minimisation reset.
contains
  ! PUBLIC ROUTINES

  subroutine cont_minimizer_end( )
    ! Deallocates all arrays.
    use alloc         , only : de_alloc
    use contract_fixed, only : contract_fixed_fin

    implicit none
    call de_alloc( Xvec       , 'Xvec'       , 'cont_minimizer_reset' )
    call de_alloc( Xvec_old   , 'Xvec_old'   , 'cont_minimizer_reset' )
    call de_alloc( Gvec       , 'Gvec'       , 'cont_minimizer_reset' )
    call de_alloc( Gvec_old   , 'Gvec_old'   , 'cont_minimizer_reset' )
    call de_alloc( D_direction, 'D_direction', 'cont_minimizer_reset' )
    call de_alloc( LinearPrec , 'LinearPrec' , 'cont_minimizer_reset' )

    call de_alloc( LBFGS_s    , 'LBFGS_s'    , 'cont_minimizer_reset' )
    call de_alloc( LBFGS_y    , 'LBFGS_y'    , 'cont_minimizer_reset' )

    call contract_fixed_fin()
  end subroutine cont_minimizer_end

  subroutine set_minimizer( nuat, isa, iza )
    ! Reads input options and sets up the control structure
    ! minctrl and its reset backup.
    use alloc           , only : re_alloc
    use contract_basis_c, only : get_total_coefs
    use contract_fixed  , only : contract_fixed_init
    use fdf             , only : fdf_get

    implicit none
    integer, intent(in) :: nuat
    integer, intent(in) :: isa(*)
    integer, intent(in) :: iza(*)

    integer :: CG_size

    minctrl%mintype  = fdf_get( "Basis.Contraction.Minimizer", 2 )

    if ( minctrl%mintype == 1 ) minctrl%use_prec = .false.
    minctrl%use_prec = fdf_get( "Basis.Contraction.Min.Preconditioner", &
                                minctrl%use_prec )

    if ( minctrl%mintype == 0 ) &
         minctrl%CGtoN = fdf_get( "Basis.Contraction.Min.CGtoN", 0.1_dp )

    if ( minctrl%mintype == 0 .or. minctrl%mintype == 2 ) &
         minctrl%LBFGSm = fdf_get( "Basis.Contraction.Min.LBFGSm", 15 )

    if ( .not. minctrl%init ) then
      CG_size           = get_total_coefs()
      minctrl%nelems    = CG_size
      minctrl%init      = .true.

      nullify( D_direction, Xvec, Gvec, Gvec_old )
      call re_alloc( D_direction, 1, CG_size, 'D_direction', 'set_minimizer' )
      call re_alloc( Xvec       , 1, CG_size, 'Xvec'       , 'set_minimizer' )
      call re_alloc( Gvec       , 1, CG_size, 'Gvec'       , 'set_minimizer' )
      call re_alloc( Gvec_old   , 1, CG_size, 'Gvec_old'   , 'set_minimizer' )
      D_direction = 0.0_dp
      Xvec        = 0.0_dp
      Gvec        = 0.0_dp
      Gvec_old    = 0.0_dp

      if ( minctrl%use_prec ) then
        call re_alloc( LinearPrec, 1, CG_size, 'LinearPrec', 'set_minimizer' )
        LinearPrec(:) = 0.0_dp
      endif

      if ( minctrl%mintype /= 1 ) then
        nullify( Xvec_old )
        call re_alloc( Xvec_old, 1, CG_size, 'Xvec_old', 'set_minimizer' )
        Xvec_old = 0.0_dp                
        call init_LBFGS( minctrl%nelems )
      endif
      
      call contract_fixed_init( nuat, isa, iza )
    endif

    minctrl_bak = minctrl
  end subroutine set_minimizer

  subroutine reset_minimizer()
    ! Just reset the minimisation process by reseting the
    ! control structure.
    minctrl = minctrl_bak
  end subroutine reset_minimizer

  function needs_preconditioner() result ( needIt )
    ! Indicates whether we need to calculate the H0
    ! preconditioner in siesta_forces_contracted.
    implicit none
    logical :: needIt
    needIt = minctrl%use_prec
  end function needs_preconditioner

  subroutine advance_coefficients( nuat, isa, doing_lm, max_deriv )
    ! Performs a coefficient minimisation step.
    !   First we store the coefficients and its gradients in the Xvec
    ! and Gvec arrays, and set other stuff up if needed.
    !   Then we move the coefficients according to get_deltaX. If
    ! we already found the minimum, we get a new descent direction
    ! and move coefficients again.
    !   Finally, we store the new coefficients via set_coef.
    !
    ! Inputs:
    !   nuat     : Number of atoms in unit cell.
    !   isa(*)   : Array containing the atom species index for each atom.
    !   max_deriv: Maximum absolute value of the gradients in this step.
    !
    ! Outputs:
    !   doing_lm : Indicates whether we just performed a linear minimisation
    !              moving only X (true) or if we also calculated a new
    !              descent direction (false).
    !
    !   Coefficients are stored via set_coef. Also, other variables such
    ! as Xvec/Gvec/Xvec_old/Gvec_old and control structures are stored
    ! internally in this module.
    use atmfuncs      , only : nofis, noprims
    use contract_basis, only : cont_deriv, cont_coef, set_coef
    use contract_fixed, only : is_contraction_fixed, contract_fixed_init
    use precision     , only : dp

    implicit none
    integer , intent(in)  :: nuat
    integer , intent(in)  :: isa(*)
    real(dp), intent(in)  :: max_deriv
    logical , intent(out) :: doing_lm

    real(dp), external :: ddot
    integer  :: ipr, ioa, is, ia, jpc
    logical  :: init_h, switch_CG

    call timer('advance_coefficients', 1)

    ! We set the CG coordinates and gradients.
    jpc = 0
    do ia = 1, nuat
      is = isa(ia)

      do ioa = 1, nofis(is)
      do ipr = 1, noprims(is)
        jpc = jpc +1

        if ( is_contraction_fixed(ia) ) cycle
        Xvec(jpc) =  cont_coef( ia, ioa, ipr)
        Gvec(jpc) = -cont_deriv(ia, ioa, ipr)
      enddo
      enddo
    enddo

    ! If we are in the first step, we just perform a gradient descent.
    doing_lm = .true.
    init_h   = .false.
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

    ! Check whether we switch from CG to LBFGS in mixed minimisation.
    switch_CG = (( minctrl%mintype == 0 ) .and. ( max_deriv < minctrl%CGtoN ))
    if ( switch_CG .and. ( minctrl%icontrol == 0 ) ) then
      Xvec_old = Xvec
      minctrl%mintype = 2
    endif

    ! Advance coefficients.
    call get_deltaX( minctrl%nelems, Xvec, D_direction, Gvec, 0.1_dp )

    ! Calculate a new search direction if needed and advance again.
    if ( minctrl%icontrol == 0 ) then
      doing_lm = .false.

      select case ( minctrl%mintype )
      case ( 0, 1 )
        call get_CG_dir( minctrl%nelems )
      case ( 2 )
        call get_LBFGS_dir( minctrl%nelems )
      end select
      call get_deltaX( minctrl%nelems, Xvec, D_direction, Gvec, 0.1_dp )
    endif

    ! Store new contraction coefficients.
    jpc = 0
    do ia = 1, nuat
      is = isa(ia)

      do ioa = 1, nofis(is)
      do ipr = 1, noprims(is)
        jpc = jpc +1

        if ( is_contraction_fixed(ia) ) cycle
        call set_coef(ia, ioa, ipr, Xvec(jpc))
      enddo
      enddo
    enddo

    if ( minctrl%use_prec ) LinearPrec(:) = 0.0_dp
    call timer('advance_coefficients', 2)
  end subroutine advance_coefficients

  ! PRIVATE ROUTINES

  subroutine get_deltaX( Nsize, x_vec, h_vec, g_vec, dxMax )
    ! Gets the new coefficient array in a given step.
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

  subroutine get_CG_dir( Nsize )
    ! Calcualtes the new CG direction using the Polak-Ribiere approach.
    ! Also applies preconditioner if required.
    use precision, only : dp

    implicit none
    integer, intent(in) :: Nsize

    real(dp), external :: ddot
    real(dp) :: gamma_CG, tmp
    integer  :: jpc

    tmp      = ddot( Nsize, Gvec, 1, Gvec, 1 )
    gamma_CG = ( tmp - ddot( Nsize, Gvec_old, 1, Gvec, 1 ) ) &
                / minctrl%gMod

    if ( gamma_CG < 0.0_dp ) gamma_CG = 0.0_dp
    minctrl%gMod   = tmp
    D_direction(:) = Gvec(:) + gamma_CG * D_direction(:)
    Gvec_old(:)    = Gvec(:)

    if ( minctrl%use_prec ) then
      ! The preconditioner here is the H0 aproximation itself, which
      ! is a diagonal matrix.
      do jpc = 1, Nsize
        D_direction(jpc) = LinearPrec(jpc) * D_direction(jpc)
      enddo
    endif
  end subroutine get_CG_dir

  subroutine init_LBFGS( Nsize )
    ! Allocates and initialises LBFGS arrays.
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
    ! Performs the LBFGS direction calculation.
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
    ! in the sign of the "tmp" variable in the following lines.

    ! We begin R vector as R = H0 * Q, where H0 is an approximation
    ! to the inverse Hessian.
    if ( minctrl%use_prec ) then
      do jpc = 1, Nsize
        D_direction(jpc)  = LinearPrec(jpc) * D_direction(jpc)
      enddo
    else
      ! Without preconditioner, we choose the inverse Hessian
      ! approximation as gamma_k * I. Therefore, the result is
      ! the same as multiplying Q by an scalar gamma_k.
      idim = minctrl%LBFGSn -1
      tmp =   ddot( Nsize, LBFGS_y(:,idim), 1, LBFGS_y(:,idim), 1 )
      tmp = - ddot( Nsize, LBFGS_s(:,idim), 1, LBFGS_y(:,idim), 1 ) / tmp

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

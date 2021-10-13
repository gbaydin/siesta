!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module contract_opt
  !!   This module contains routines to advance the contraction coefficients
  !! each coefficient minimisation step.
  !!   We can do so using two possible minimisers: CG (conjugate gradients)
  !! or LBFGS (Limited memory Broyden Fletcher Goldfarb Shanno algorithm).
  !! A very good description and fundamentation of both can be found in the
  !! book Numerical Optimization, by Nocedal and Wright.
  !!
  !!   The routines here draw a bit from conjr module, mainly the get_deltaX
  !! subroutine and the minctrl data structure. Essentialy, we do not change
  !! the descent direction every step, but rather only once we found the
  !! minimum in the previous given direction. CG and LBFGS only change the
  !! way said descent direction is calculated, and have no power whatsoever
  !! over how the minimum is found in that direction.
  !!
  !! A summary of relevant input options is given below:
  !!  * Basis.Contraction.Minimizer (2) can be 2 (LBFGS), 1 (CG) or 0, which
  !!                                    starts from CG and then switches to
  !!                                    LBFGS.
  !!
  !!  * Basis.Contraction.Min.Preconditioner: indicates whether we use or not
  !!                                          the linear H0 preconditioner.
  !!                                          Defaults to true if LBFGS is
  !!                                          chosen, and to false in CG.
  !!
  !!  * Basis.Contraction.Min.CGtoN (0.1): In the case of using mixed (0)
  !!                                       minimisation, this indicates the
  !!                                       threshold value for the maximum
  !!                                       gradient at which we change CG for
  !!                                       LBFGS.
  !!
  !!  * Basis.Contraction.Min.LBFGSm (15): The amount of previous information
  !!                                       to store in LBFGS arrays.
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

  real(dp), pointer, public :: LinearPrec(:)
    !! H0 preconditioner array

  private
  real(dp), pointer :: Xvec(:)      
    !! Current coefficients
  real(dp), pointer :: Xvec_old(:)  
    !! Previous step's coefficients.
  real(dp), pointer :: Gvec(:)      
    !! Current Gradient, with negative sign.
  real(dp), pointer :: Gvec_old(:)
    !! Previous Gradient, with negative sign.
  real(dp), pointer :: D_direction(:)
    !! Descent direction (calculation depends on method). 
  real(dp), pointer :: LBFGS_y(:,:)
    !! Y vector (related to gradients) in LBFGS.
  real(dp), pointer :: LBFGS_s(:,:)
    !! S vector (related to coefficients) in LBFGS.

  type min_control_t
    !! Structure to control the whole minimization process.
    logical  :: init     = .false.
      !! Arrays are initialised.
    logical  :: first    = .true.
      !! If this is the first call.
    logical  :: use_prec = .true.
      !! Use preconditioner.
    integer  :: icontrol = 0
      !! Controls get_deltaX subroutine.
    integer  :: nelems   = 0
      !! Total number of coefficients.
    integer  :: mintype  = 0
      !! Type of minimization: 0 = mixed, 1 = CG, 2 = LBFGS.
    integer  :: LBFGSm   = 15
      !! Amount of LBFGS history to hold.
    integer  :: LBFGSn   = 0
      !! Current amout of LBFGS searches.
    real(dp) :: CGtoN= 0.5_dp
      !! Threshold for CG->BFGS switch in mixed minimizations.
    real(dp) :: gmod = 0.0_dp
      !! Current gradient norm.
    real(dp) :: x1   = 0.0_dp
      !! Storage variable for get_deltaX.
    real(dp) :: x2   = 0.0_dp
      !! Storage variable for get_deltaX.
    real(dp) :: x0   = 0.0_dp
      !! Storage variable for get_deltaX.
    real(dp) :: y1   = 0.0_dp
      !! Storage variable for get_deltaX.
    real(dp) :: y2   = 0.0_dp
      !! Storage variable for get_deltaX.
    real(dp) :: hmod = 0.0_dp
      !! Storage variable for get_deltaX.
    real(dp) :: hmax = 0.0_dp
      !! Storage variable for get_deltaX.
    real(dp) :: dx   = 0.0_dp
      !! Storage variable for get_deltaX.
  end type min_control_t

  type(min_control_t) :: minctrl     
    !! Minimization control structure.
  type(min_control_t) :: minctrl_bak
    !! Backup used for minimization reset.
contains
  ! PUBLIC ROUTINES

  subroutine cont_minimizer_end( )
    !! Deallocates all arrays.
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
    !! Reads input options and sets up the control structure
    !! minctrl and its reset backup.
    use alloc           , only : re_alloc
    use contract_basis_c, only : get_total_coefs
    use contract_fixed  , only : contract_fixed_init
    use fdf             , only : fdf_get

    implicit none
    integer, intent(in) :: nuat
      !! Number of unit cell atoms.
    integer, intent(in) :: isa(*)
      !! Atom species index.
    integer, intent(in) :: iza(*)
      !! Atomic number for a given atom.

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
      else
        ! We allocate this as a size-1 array to avoid overloading or optional
        ! arguments in CG_dir or LBFGS_dir.
        call re_alloc( LinearPrec, 1, 1, 'LinearPrec', 'set_minimizer' )
      endif
      LinearPrec(:) = 0.0_dp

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
    !! Just reset the minimisation process by reseting the
    !! control structure.
    minctrl = minctrl_bak
  end subroutine reset_minimizer

  function needs_preconditioner() result ( needIt )
    !! Indicates whether we need to calculate the H0
    !! preconditioner in siesta_forces_contracted.
    implicit none
    logical :: needIt
    needIt = minctrl%use_prec
  end function needs_preconditioner

  subroutine advance_coefficients( nuat, isa, doing_lm, max_deriv )
    !! Performs a coefficient minimisation step.
    !!   First we store the coefficients and its gradients in the Xvec
    !! and Gvec arrays, and set other stuff up if needed.
    !!   Then we move the coefficients according to get_deltaX. If
    !! we already found the minimum, we get a new descent direction
    !! and move coefficients again.
    !!   Finally, we store the new coefficients via set_coef.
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
      !! Number of atoms in unit cell.
    integer , intent(in)  :: isa(*)
      !! Array containing the atom species index for each atom.
    real(dp), intent(in)  :: max_deriv
      !! Maximum absolute value of the gradients in this step.
    logical , intent(out) :: doing_lm
      !! Indicates whether we just performed a linear minimisation 
      !! moving only X (true) or if we also calculated a new
      !! descent direction (false).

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
    call get_deltaX( minctrl%nelems, Xvec, D_direction, Gvec, 0.1_dp, minctrl )

    ! Calculate a new search direction if needed and advance again.
    if ( minctrl%icontrol == 0 ) then
      doing_lm = .false.

      select case ( minctrl%mintype )
      case ( 0, 1 )
        call get_CG_dir( minctrl%nelems, Gvec, Gvec_old, D_direction, &
                         LinearPrec, minctrl )
      case ( 2 )
        call get_LBFGS_dir( minctrl%nelems, minctrl%LBFGSm, Gvec, Xvec,       &
                            LinearPrec, Gvec_old, Xvec_old, LBFGS_s, LBFGS_y, &
                            D_direction, minctrl )
      end select
      call get_deltaX( minctrl%nelems, Xvec, D_direction, Gvec, 0.1_dp, &
                       minctrl )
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

  subroutine get_deltaX( Nsize, x_vec, h_vec, g_vec, dxMax, m_ctrl )
    !! Gets the new coefficient array in a given step, performing
    !! a linear search of sorts.
    implicit none
    integer            , intent(in)    :: Nsize
      !! Size of the independent vector.
    real(dp)           , intent(in)    :: h_vec(Nsize)
      !! Descent direction.
    real(dp)           , intent(in)    :: g_vec(Nsize)
      !! Gradient vector with negative sign.
    real(dp)           , intent(in)    :: dxMax
      !! Maximum allowed displacement.
    real(dp)           , intent(inout) :: x_vec(Nsize)
      !! Vector with the indepentent variable.
    type(min_control_t), intent(inout) :: m_ctrl
      !! Minimization control structure

    real(dp), PARAMETER :: FACTOR = 1.6D0
    real(dp) :: ddot
    external :: ddot

    integer  :: icount
    logical  :: get_x
    real(dp) :: xc, yc ! Current x, y

    yc    = ddot( Nsize, g_vec, 1, h_vec, 1 )
    xc    = m_ctrl%x0

    get_x = .false.
    select case ( m_ctrl%icontrol )
    case (0)
      ! First call, initialize everything.
      ! Then prepare things for second call.
      m_ctrl%y1 = yc
      m_ctrl%x1 = 0.0_dp
      m_ctrl%x0 = 0.0_dp

      if ( abs(m_ctrl%dx) < 1d-16 ) m_ctrl%dx = dxMax

      m_ctrl%hMod = sqrt( ddot(Nsize, h_vec, 1, h_vec, 1) )

      do icount = 1, Nsize
        m_ctrl%hMax = max( m_ctrl%hMax, abs( h_vec(icount) ) )
      enddo
      xc = min( m_ctrl%dx / m_ctrl%hMod, dxMax / m_ctrl%hMax )

      m_ctrl%icontrol = 1
    case (1)
      ! INITIALIZE X2,Y2 ON SECOND CALL
      m_ctrl%x2 = xc ; m_ctrl%y2 = yc
      m_ctrl%icontrol = 2
      get_x = .true.
    case (2,4)
      ! SHIFT INTERVAL USING NEW POINT
      m_ctrl%x1 = m_ctrl%x2 ; m_ctrl%x2 = xc
      m_ctrl%y1 = m_ctrl%y2 ; m_ctrl%y2 = yc
      get_x = .true.
    case (3)
      ! IF ROOT WAS FOUND IN LAST CALL, ALL IS DONE NOW
      m_ctrl%icontrol = 0
    end select

    if ( get_x ) then
      if ( m_ctrl%y2 > 0.0_dp ) then
        ! ROOT NOT BRACKETED YET. TRY NEW RIGHT BRACKET
        xc = m_ctrl%x2 &
          + min( FACTOR * ( m_ctrl%x2 - m_ctrl%x1 ), dxMax / m_ctrl%hMax )
          m_ctrl%icontrol = 4
      else
        ! INTERPOLATE FOR ROOT AND RETURN TO CALCULATE LAST GRADIENT
        xc = ( m_ctrl%x1 * m_ctrl%y2 - m_ctrl%x2 * m_ctrl%y1 ) &
           / ( m_ctrl%y2 - m_ctrl%y1 )
        m_ctrl%icontrol = 3
      endif
    endif

    ! STORE CONTROL PARAMETERS AND SET NEW POINT
    x_vec(:) = x_vec(:) + h_vec(:) * ( xc - m_ctrl%x0 )

    m_ctrl%dx = abs(xc) * m_ctrl%hMod
    m_ctrl%x0 = xc
  end subroutine get_deltaX

  subroutine get_CG_dir( Nsize, Gv, Gv_old, Ddir, LPrec, m_ctrl )
    !! Calculates the new CG direction using the Polak-Ribiere approach.
    !! Also applies preconditioner if required.
    use precision, only : dp

    implicit none
    integer            , intent(in)    :: Nsize
      !! Size of the independent vector.
    real(dp)           , intent(in)    :: Gv(Nsize)
      !! Gradient vector with negative sign.
    real(dp)           , intent(in)    :: LPrec(*)
      !! Linear preconditioner.
    real(dp)           , intent(inout) :: Gv_old(Nsize)
      !! Gradient vector with negative sign from previous step.
    real(dp)           , intent(inout) :: Ddir(Nsize)
      !! Descent direction.
    type(min_control_t), intent(inout) :: m_ctrl
      !! Minimization control structure.

    real(dp), external :: ddot
    real(dp) :: gamma_CG, tmp
    integer  :: jpc

    tmp      = ddot( Nsize, Gv, 1, Gv, 1 )
    gamma_CG = ( tmp - ddot( Nsize, Gv_old, 1, Gv, 1 ) ) &
                / minctrl%gMod

    if ( gamma_CG < 0.0_dp ) gamma_CG = 0.0_dp
    minctrl%gMod = tmp
    Ddir(:)      = Gv(:) + gamma_CG * Ddir(:)
    Gv_old(:)    = Gv(:)

    if ( minctrl%use_prec ) then
      ! The preconditioner here is the H0 aproximation itself, which
      ! is a diagonal matrix.
      do jpc = 1, Nsize
        Ddir(jpc) = LinearPrec(jpc) * Ddir(jpc)
      enddo
    endif
  end subroutine get_CG_dir

  subroutine init_LBFGS( Nsize )
    !! Allocates and initialises LBFGS arrays.
    use alloc, only: re_alloc
    implicit none
    integer , intent(in)    :: Nsize
      !! Size for LBFGS arrays.

    nullify( LBFGS_y, LBFGS_s )
    call re_alloc( LBFGS_y , 1, Nsize, 1, minctrl%LBFGSm, &
                  'LBFGS_y', 'init_LBFGS' )
    call re_alloc( LBFGS_s , 1, Nsize, 1, minctrl%LBFGSm, &
                  'LBFGS_s', 'init_LBFGS' )

    LBFGS_y(:,:) = 0.0_dp
    LBFGS_s(:,:) = 0.0_dp
  end subroutine init_LBFGS

  subroutine get_LBFGS_dir( Nsize, Msize, Gv, Xv, H0, Gv_old, Xv_old, &
                            LBFGSs, LBFGSy, Ddir, m_ctrl )
    !! Performs the LBFGS direction calculation. Considers H0 to be
    !! the identity matrix unless preconditioner is enabled.
    use precision, only : dp

    implicit none
    integer            , intent(in)    :: Nsize
      !! Size of arrays.
    integer            , intent(in)    :: Msize
      !! Size of LBFGS memory.
    real(dp)           , intent(in)    :: Gv(Nsize)
      !! Gradient vector with negative sign.
    real(dp)           , intent(in)    :: Xv(Nsize)
      !! Vector with the independent variable.
    real(dp)           , intent(in)    :: H0(*)
      !! H0 preconditioner as a vector, meaning only
      !! diagonal terms are present.
    real(dp)           , intent(inout) :: Gv_old(Nsize)
      !! Gradient vector with negative sign from previous step.
    real(dp)           , intent(inout) :: Xv_old(Nsize)
      !! Vector with the independent variable from previous step.
    real(dp)           , intent(inout) :: LBFGSs(Nsize,Msize)
      !! LBFGS S vector.
    real(dp)           , intent(inout) :: LBFGSy(Nsize,Msize)
      !! LBFGS Y vector.
    real(dp)           , intent(inout) :: Ddir(Nsize)
      !! Descent direction.
    type(min_control_t), intent(inout) :: m_ctrl
      !! Minimization control structure.

    external :: ddot
    integer  :: jpc, idim
    real(dp) :: rho_inv, tmp, ddot
    real(dp), allocatable :: alpha_i(:)

    ! Update S and Y matrices.
    if ( m_ctrl%LBFGSn < m_ctrl%LBFGSm ) then
      m_ctrl%LBFGSn = m_ctrl%LBFGSn +1

      jpc = 0
      do jpc = 1, Nsize
        LBFGSs(jpc, m_ctrl%LBFGSn) = Xv(jpc) - Xv_old(jpc)
        LBFGSy(jpc, m_ctrl%LBFGSn) = Gv_old(jpc) - Gv(jpc)
      enddo
    else
      do idim = 1, m_ctrl%LBFGSm -1
        LBFGSs(:,idim) = LBFGSs(:,idim+1)
        LBFGSy(:,idim) = LBFGSy(:,idim+1)
      enddo

      do jpc = 1, Nsize
        LBFGSs(jpc, m_ctrl%LBFGSm) = Xv(jpc) - Xv_old(jpc)
        LBFGSy(jpc, m_ctrl%LBFGSm) = Gv_old(jpc) - Gv(jpc)
      enddo
    endif

    Xv_old(:) = Xv(:)
    Gv_old(:) = Gv(:)

    if ( m_ctrl%LBFGSn == 1 ) then
      Ddir(:) = Gv(:)
      return
    endif

    allocate( alpha_i(m_ctrl%LBFGSn -1) )

    ! Build Q vector
    Ddir(:) = Gv(:)
    do idim = m_ctrl%LBFGSn -1, 1, -1
      rho_inv = ddot( Nsize, LBFGSy(:,idim), 1, LBFGSs(:,idim), 1 )
      tmp     = ddot( Nsize, LBFGSs(:,idim), 1, Ddir(:), 1 ) / rho_inv
      alpha_i(idim) = tmp

      Ddir(:) = Ddir(:) - tmp * LBFGSy(:,idim)
    enddo

    ! In the original BFGS algorithm, we get the -Direction and use
    ! the gradient G, while here we have -G. We hide this differences
    ! in the sign of the "tmp" variable in the following lines.

    ! We begin R vector as R = H0 * Q, where H0 is an approximation
    ! to the inverse Hessian.
    if ( m_ctrl%use_prec ) then
      do jpc = 1, Nsize
        Ddir(jpc)  = H0(jpc) * Ddir(jpc)
      enddo
    else
      ! Without preconditioner, we choose the inverse Hessian
      ! approximation as gamma_k * I. Therefore, the result is
      ! the same as multiplying Q by an scalar gamma_k.
      idim = m_ctrl%LBFGSn -1
      tmp =   ddot( Nsize, LBFGSy(:,idim), 1, LBFGSy(:,idim), 1 )
      tmp = - ddot( Nsize, LBFGSs(:,idim), 1, LBFGSy(:,idim), 1 ) / tmp

      Ddir(:) = tmp * Ddir(:)
    endif

    ! We now construct the R vector in a similar way as Q.
    do idim = 1, m_ctrl%LBFGSn -1
      rho_inv = ddot( Nsize, LBFGSy(:,idim), 1, LBFGSs(:,idim), 1 )
      tmp     = ddot( Nsize, LBFGSy(:,idim), 1, Ddir(:), 1 )

      tmp = alpha_i(idim) - tmp / rho_inv
      Ddir(:) = Ddir(:) + tmp * LBFGSs(:,idim)
    enddo
    Ddir(:) = - Ddir(:)
    deallocate( alpha_i )
  end subroutine get_LBFGS_dir
end module contract_opt

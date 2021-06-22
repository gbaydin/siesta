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
  public :: orthogonalize_coefficients ! Renormalizes coefficients if needed.
  public :: normalize_coefficients
  public :: add_constraints
  public :: write_atom_matrix

  private

  integer :: n_constraints = 0
  real(dp), pointer, dimension(:) :: lagr_mults

  real(dp), pointer, dimension(:)   :: CG_x
  real(dp), pointer, dimension(:)   :: CG_x_old
  real(dp), pointer, dimension(:)   :: CG_g
  real(dp), pointer, dimension(:)   :: CG_g_old
  real(dp), pointer, dimension(:)   :: CG_direction
  real(dp), pointer, dimension(:,:) :: CG_h
  real(dp), pointer, dimension(:)   :: CG_control

  real(dp), pointer, dimension(:,:) :: NEWT_aux
  real(dp), pointer, dimension(:,:) :: NEWT_H
  real(dp), pointer, dimension(:)   :: NEWT_s
  real(dp), pointer, dimension(:)   :: NEWT_y

  type min_control_base
    logical  :: init     = .false.
    logical  :: first    = .true.
    logical  :: extern   = .false.
    integer  :: icontrol = 0
    integer  :: nelems   = 0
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

  subroutine advance_coefficients( nuat, isa, cont_iter, max_deriv, not_lm )
    use atmfuncs      , only : nofis, noprims
    use alloc         , only : re_alloc
    use contract_basis, only : cont_deriv, cont_coef, set_coef, &
                               get_total_coefs, move_coefs, &
                               backup_coefs, backup_derivs
    use parallel      , only : Node, Nodes
    use parallelsubs  , only : GlobalToLocalPrim
    use precision     , only : dp
    use m_conjgr_old  , only : conjgr

    implicit none
    integer , intent(in)  :: nuat
    integer , intent(in)  :: cont_iter
    integer , intent(in)  :: isa(*)
    real(dp), intent(in)  :: max_deriv
    logical , intent(out) :: not_lm

    real(dp), external :: ddot
    integer  :: ipr, ioa, is, ia, jpc, CG_size
    real(dp) :: tmp, step

    if ( .not. minctrl%init ) then
      CG_size        = get_total_coefs()
      minctrl%nelems = CG_size
      minctrl%init   = .true.

      if ( minctrl%extern ) then
        nullify( CG_x, CG_g, CG_control, CG_h )
        call re_alloc(CG_h, 1, CG_size, 1, 2, 'CG_h', 'advance_coefficients')
        call re_alloc(CG_x, 1, CG_size, 'CG_x', 'advance_coefficients')
        call re_alloc(CG_g, 1, CG_size, 'CG_g', 'advance_coefficients')
        call re_alloc(CG_control, 0, 19, 'CG_control', 'advance_coefficients')

        CG_h(1:CG_size,1:2) = 0.0_dp
        CG_control(0:19) = 0.0_dp
      else
        nullify( CG_direction, CG_x, CG_g, CG_g_old )
        call re_alloc(CG_direction, 1, CG_size, 'CG_direction', &
                      'advance_coefficients')
        call re_alloc(CG_x, 1, CG_size, 'CG_x', 'advance_coefficients')
        call re_alloc(CG_g, 1, CG_size, 'CG_g', 'advance_coefficients')
        call re_alloc(CG_g_old, 1, CG_size, 'CG_g_old', 'advance_coefficients')

      endif
    endif

    !tmp = add_constraints( cont_iter, nuat, isa )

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

    if ( minctrl%extern ) then
      not_lm = .true.
      call conjgr( minctrl%nelems, CG_x, CG_g, 1.0_dp, 1.0D-7, CG_control, CG_h )
    else
      not_lm = .false.
      if ( minctrl%first ) then
        not_lm        = .true.
        minctrl%first = .false.
        CG_direction  = CG_g
        CG_g_old      = CG_g
        minctrl%gMod  = ddot( minctrl%nelems, CG_g, 1, CG_g, 1 )
        !call get_BFGS_dir( nuat, isa, minctrl%nelems, .true. )
        !CG_x_old = CG_x
      endif

      call get_deltaX( minctrl%nelems, CG_x, CG_direction, CG_g, 1.0_dp )
      if ( minctrl%icontrol == 0 ) then
        not_lm = .true.
        call get_CG_dir()
        !call get_BFGS_dir( nuat, isa, minctrl%nelems, .false. )
        call get_deltaX( minctrl%nelems, CG_x, CG_direction, CG_g, 1.0_dp )
      endif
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

    !if ( not_lm )
    call orthogonalize_coefficients( nuat, isa, .true. )
  end subroutine advance_coefficients

  subroutine get_CG_dir( )
    use precision, only : dp

    implicit none
    real(dp), external :: ddot
    integer  :: ipr, ioa, is, ia, jpc
    real(dp) :: gamma_CG, tmp

    tmp      = ddot( minctrl%nelems, CG_g, 1, CG_g, 1 )
    gamma_CG = ( tmp - ddot( minctrl%nelems, CG_g_old, 1, CG_g, 1 ) ) &
                / minctrl%gMod

    if ( gamma_CG < 0.0_dp ) then
      print*, "Negative Gamma in CG"
      gamma_CG = 0.0_dp
    endif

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

    integer  :: icount, tmp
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
    case (2)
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
    use atmfuncs      , only : nofis, noprims
    use alloc         , only : re_alloc
    use contract_basis, only : cont_deriv, cont_coef, get_total_coefs
    use precision     , only : dp

    implicit none
    integer , intent(in)    :: nuat
    integer , intent(in)    :: Nsize
    logical , intent(in)    :: only_start
    integer , intent(in)    :: isa(*)

    external :: ddot
    integer  :: ipr, ioa, is, ia, jpc
    logical  :: reset_CG
    real(dp) :: rho_N, tmp, ddot


    if ( only_start ) then
      nullify( NEWT_H, NEWT_aux, NEWT_y, NEWT_s, CG_x_old )
      call re_alloc( NEWT_H  , 1, Nsize, 1, Nsize, 'NEWT_H', 'get_BFGS_dir' )
      call re_alloc( NEWT_aux, 1, Nsize, 1, Nsize, 'NEWT_a', 'get_BFGS_dir' )
      call re_alloc( NEWT_y,   1, Nsize, 'NEWT_y', 'get_BFGS_dir' )
      call re_alloc( NEWT_s,   1, Nsize, 'NEWT_s', 'get_BFGS_dir' )
      call re_alloc( CG_x_old, 1, Nsize, 'CG_x_old', 'get_BFGS_dir' )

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

  subroutine orthogonalize_coefficients( n_atoms, isa, normalize )
    use alloc         , only: re_alloc, de_alloc
    use precision     , only: dp
    use contract_basis, only: cont_coef, spec_S, set_coef
    use parallel      , only: Node, Nodes
    use parallelsubs  , only: GlobalToLocalOrb
    use atmfuncs      , only: nofis, noprims

    implicit none
    integer , intent(in) :: n_atoms
    integer , intent(in) :: isa(*)
    logical , intent(in) :: normalize

    integer  :: is, ia, ipr, jpr, ioa, joa
    real(dp) :: Sterm, Unorm, tmp
    real(dp), allocatable :: vectors(:,:), old_vectors(:,:)


    call get_species_overlaps()
    if ( nodes == 1 ) then
      do ia = 1, n_atoms
        is = isa(ia)

        allocate( vectors(nofis(is), noprims(is)) )
        allocate( old_vectors(nofis(is), noprims(is)) )

        do ioa = 1, nofis(is)
        do ipr = 1, noprims(is)
          old_vectors(ioa,ipr) = cont_coef(ia, ioa, ipr)
        enddo
        enddo

        do ioa = 1, nofis(is)
          vectors(ioa,:) = old_vectors(ioa,:)

          if ( ioa < 2 ) cycle
          do joa = 1, ioa -1
            Sterm = 0.0_dp
            Unorm = 0.0_dp
            do ipr = 1, noprims(is)
              tmp = 0.0_dp
              do jpr = 1, noprims(is)
                tmp = tmp + vectors(joa,jpr) * spec_S(is, ipr, jpr)
              enddo
              Sterm = Sterm + old_vectors(ioa,ipr) * tmp
              Unorm = Unorm + vectors(joa,ipr) * tmp
            enddo
            tmp = Sterm / Unorm
            vectors(ioa,:) = vectors(ioa,:) - tmp * vectors(joa,:)
          enddo
        enddo

        do ioa = 1, nofis(is)

          if ( normalize ) then
            Unorm = 0.0_dp
            do ipr = 1, noprims(is)
              do jpr = 1, noprims(is)
                Unorm = Unorm + &
                        vectors(ioa,ipr) * vectors(ioa,jpr) * spec_S(is, ipr, jpr)
              enddo
            enddo
            Unorm = 1.0_dp / sqrt(Unorm)
            vectors(ioa,:) = vectors(ioa,:) * Unorm
          endif

          do ipr = 1, noprims(is)
            call set_coef( ia, ioa, ipr, vectors(ioa,ipr) )
          enddo
        enddo

        deallocate( vectors, old_vectors )
      enddo
    endif
  end subroutine orthogonalize_coefficients

  subroutine normalize_coefficients( n_atoms, isa )
    use alloc         , only: re_alloc, de_alloc
    use precision     , only: dp
    use contract_basis, only: cont_coef, spec_S, set_coef
    use parallel      , only: Node, Nodes
    use parallelsubs  , only: GlobalToLocalOrb
    use atmfuncs      , only: nofis, noprims

    implicit none
    integer , intent(in) :: n_atoms
    integer , intent(in) :: isa(*)

    integer  :: is, ia, ipr, jpr, ioa, joa
    real(dp) :: Sterm, Unorm, tmp
    real(dp), allocatable :: vectors(:,:), old_vectors(:,:)


    call get_species_overlaps()
    if ( nodes == 1 ) then
      do ia = 1, n_atoms
        is = isa(ia)

        allocate( vectors(nofis(is), noprims(is)) )

        do ioa = 1, nofis(is)
        do ipr = 1, noprims(is)
          vectors(ioa,ipr) = cont_coef(ia, ioa, ipr)
        enddo
        enddo

        do ioa = 1, nofis(is)
          Unorm = 0.0_dp
          do ipr = 1, noprims(is)
            do jpr = 1, noprims(is)
              Unorm = Unorm + &
                      vectors(ioa,ipr) * vectors(ioa,jpr) * spec_S(is, ipr,jpr)
            enddo
          enddo
          Unorm = 1 / sqrt(Unorm)
          vectors(ioa,:) = vectors(ioa,:) * Unorm

          do ipr = 1, noprims(is)
            if ( abs(vectors(ioa,ipr)) < 1d-10 ) vectors(ioa,ipr) = 0.0_dp
            call set_coef( ia, ioa, ipr, vectors(ioa,ipr) )
          enddo
        enddo

        deallocate( vectors )
      enddo
    endif
  end subroutine normalize_coefficients

  function add_constraints( istep, nuat, isa, calc_derivs ) result(constr_tot)
    use contract_basis, only : spec_S, cont_coef, add_deriv
    use atmfuncs , only : nofis, noprims
    use alloc    , only : re_alloc
    use precision, only : dp
    implicit none
    integer, intent(in) :: istep
    integer, intent(in) :: nuat
    integer, intent(in) :: isa(*)
    logical, intent(in), optional :: calc_derivs

    integer  :: ia, is, io, jo, ipr, jpr, icont
    logical  :: do_derivs
    real(dp) :: S_orb, tmp, tmpder, tmpS, constr_tot, Qpen
    real(dp) :: Q_accum, L_accum

    do_derivs = .true.
    if ( present(calc_derivs) ) do_derivs = calc_derivs
    Qpen = 10000.0_dp
    ! We calculate the number of orthogonalisation constraints.
    ! We DO NOT enforce < Ai | Ai > = 1, rather only < Ai | Aj > = 0
    ! within the same atom. As such, we have nOrbs * ( nOrbs -1 ) / 2
    ! constraints per atom.
    if ( istep == 1 ) then
      do ia = 1, nuat
        is = isa(ia)
        io = nofis(is)
        n_constraints = n_constraints + io * (io + 1) / 2
      enddo

      call re_alloc( lagr_mults, 1, n_constraints, 'lagr_mults', &
                     'add_constraints' )
      lagr_mults(:) = 100.0_dp
    endif

    icont      = 0
    Q_accum    = 0.0_dp
    L_accum    = 0.0_dp
    do ia = 1, nuat
      is = isa(ia)

      do io = 1, nofis(is)
        icont =  icont +1
        S_orb = -1.0_dp

        do ipr = 1, noprims(is)
          tmp = 0.0_dp
          do jpr = 1, noprims(is)
            tmp = tmp + spec_S(is, ipr, jpr) * cont_coef(ia, io, jpr)
          enddo

          S_orb = S_orb + tmp * cont_coef(ia, io, ipr)
        enddo

        Q_accum = Q_accum + Qpen * S_orb * S_orb
        L_accum = L_accum - lagr_mults(icont) * S_orb

        if ( do_derivs ) then
          tmpS = 2.0_dp * S_orb * Qpen - lagr_mults(icont)
          tmpS = 2.0_dp * tmpS

          do ipr = 1, noprims(is)
            do jpr = 1, noprims(is)
              tmp  = spec_S(is, ipr, jpr) * cont_coef(ia, io, jpr) * tmpS
              call add_deriv(ia, io, ipr, tmp)
            enddo
          enddo
        endif

        ! Updates lagrange multipliers.
        lagr_mults(icont) = lagr_mults(icont) - Qpen * S_orb

        if ( io == nofis(is) ) exit

        do jo = io +1, nofis(is)
          icont = icont +1
          S_orb = 0.0_dp

          do ipr = 1, noprims(is)
            tmp = 0.0_dp
            do jpr = 1, noprims(is)
              tmp = tmp + spec_S(is, ipr, jpr) * cont_coef(ia, jo, jpr)
            enddo

            S_orb = S_orb + tmp * cont_coef(ia, io, ipr)
          enddo

          Q_accum = Q_accum + Qpen * S_orb * S_orb
          L_accum = L_accum - lagr_mults(icont) * S_orb

          if ( do_derivs ) then
            tmpS = 2.0_dp * S_orb * Qpen - lagr_mults(icont)

            do ipr = 1, noprims(is)
              do jpr = 1, noprims(is)
                tmp  = spec_S(is, ipr, jpr) * cont_coef(ia, jo, jpr) * tmpS
                call add_deriv(ia, io, ipr, tmp)
                tmp  = spec_S(is, ipr, jpr) * cont_coef(ia, io, ipr) * tmpS
                call add_deriv(ia, jo, jpr, tmp)
              enddo
            enddo
          endif

          ! We update the lagrange multiplier
          lagr_mults(icont) = lagr_mults(icont) - Qpen * S_orb
        enddo
      enddo
    enddo

    constr_tot = L_accum + Q_accum
    print*, "CONSTR", L_accum, Q_accum
  end function add_constraints


  ! This is here to avoid circular dependencies between contrac_basis and
  ! new_matel.
  subroutine get_species_overlaps()
    use m_new_matel, only: new_MATEL
    use atm_types  , only: nspecies
    use atmfuncs   , only: noprims, orb_gindex
    use precision  , only: dp
    use contract_basis, only: set_spec_overlap
    implicit none

    integer  :: ispec, ig, jg, ipr, jpr
    real(dp) :: dst(3), dummy(3), Sij

    dst = 0.0_dp

    do ispec = 1, nspecies
      do ipr = 1, noprims(ispec)
        ig = orb_gindex(ispec, ipr)
        do jpr = 1, ipr
          jg = orb_gindex(ispec, jpr)
          call new_MATEL( 'S', ig, jg, dst, Sij, dummy )

          ! This sets both Sij and Sji.
          call set_spec_overlap( ispec, ipr, jpr, Sij )
        enddo
      enddo
    enddo

  end subroutine get_species_overlaps


  subroutine write_atom_matrix( matrix, mat_name, nAtoms, isa, lasto, iaorb, &
                                numM, listMptr, listM )
    use parallelsubs, only : GlobalToLocalOrb
    use parallel    , only : Node, Nodes
    use atmfuncs    , only : nofis
    use precision   , only : dp
    implicit none

    real(dp)         , intent(in) :: matrix(*)
    character(len=*) , intent(in) :: mat_name
    integer          , intent(in) :: nAtoms
    integer          , intent(in) :: isa(*)
    integer          , intent(in) :: lasto(0:nAtoms)
    integer          , intent(in) :: iaorb(*)
    integer          , intent(in) :: numM(*)
    integer          , intent(in) :: listM(*)
    integer          , intent(in) :: listMptr(*)

    character(len=30) :: fname
    integer :: iatom, jatom, io, iio, jo, jjo, mInd, is

    do iatom = 1, nAtoms
      is = isa(iatom)

      write(fname,'(A10, I6.6,A4)') adjustr(mat_name), iatom, ".out"
      fname = adjustl(fname)
      open(unit=36155, file=fname)

      do io = lasto(iatom-1)+1, lasto(iatom)
        call GlobalToLocalOrb( io, node, nodes, iio )
        if ( iio < 1 ) cycle

        do jjo = 1, numM(iio)
          mInd = listMptr(iio) + jjo
          jo   = listM(mInd)

          jatom = iaorb(jo)

          if ( jatom /= iatom ) cycle

          ! If we found the orbitals corresponding to the atom,
          ! we print every term Mij for a given i, and exit.
          write(36155,*) matrix(mInd : mInd + nofis(is) -1 )
          exit
        enddo
      enddo

      close(36155)
    enddo

  end subroutine write_atom_matrix
end module m_contract_opt

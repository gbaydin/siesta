!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module contract_predcoef
  !! This module contains a set of subroutines to "predict" the contraction
  !! coefficients during a molecular dynamics simulation, thus improving
  !! the starting guess and accelerating convergence.
  !!
  !! The main routine, cont_predcoef, is only called during coefficient
  !! adjustment steps, since not every MD step might require re-adjustment.
  !! It uses previous converged coefficient history to estimate the next
  !! coefficients (initial guess) as a simple polynomial:
  !!
  !!   X_guess = 2 * X(n-1) - 2 * X(n-2) + 2* X(n-3) - X(n-4)
  !!
  !! Where X is the contraction coeffcient array in a given step. This
  !! polynomial can be derived as a simple naive approximation to first
  !! and second derivatives as X' = DX / DT and X'' = DX' / DT. Since DT
  !! is constant (the time between contraction adjustment steps), it is
  !! simplified in the equation above.
  !
  !! Note that this only provides a better starting guess in a given
  !! contraction adjustment MD step; coefficients need to then be properly
  !! adjusted.
  use precision, only : dp
  implicit none
  public :: predcoef_finalize   ! Deallocates arrays and resets variables.
  public :: cont_predcoef       ! Predicts next coefficients.

  private
  real(dp), pointer :: coef_hist(:,:)
    !! Coefficient history in the last four coefficient adjustment steps.
  integer , pointer :: coef_gindex(:)
    !! Coefficient global index.
  integer :: node_coefs      = 0
    !! Number of coefficients in this node.
  integer :: predc_calls     = 0
    !! Number of times the coefficient prediction was called. It is only
    !! relevant before the 4th call, after which we have our whole scheme set up.
  logical :: predcoef_inited = .false.
    !! Whether we allocated and initialised, module arrays.
  logical :: do_predcoef     = .true. 
    !! Whether we do coefficient prediction or not.

contains

  ! PUBLIC ROUTINES
  subroutine predcoef_finalize( )
    !! Deallocates arrays and resets module variables.
    use alloc, only : de_alloc
    implicit none

    if ( .not. do_predcoef ) return
    predcoef_inited = .false.
    node_coefs      = 0
    predc_calls     = 0

    call de_alloc( coef_gindex, 'coef_gindex', 'predcoef_finalize' )
    call de_alloc( coef_hist  , 'coef_hist'  , 'predcoef_finalize' )
  end subroutine predcoef_finalize

  subroutine cont_predcoef( nuat, isa, lasto, iphorb )
    !!   This routine is the main interface with upstream routines.
    !!   First, we initialise module arrays, if needed.
    !!   Then, we proceed to store the coefficients from the previous
    !! MD step into coef_hist, in which coef_hist(:,1) is the oldest
    !! coefficient array and coef_hist(:,2).
    !!   Finally, we perform the extrapolation to get the new (bad)
    !! contraction coefficients.
    !
    ! Input:
    !   nuat         : The number of atoms in unit cell.
    !   isa(nuat)    : A given atom's species ID.
    !   lasto(0:nuat): The orbital index of the last orbital
    !                  belonging to a given atom.
    !   iphorb(*)    : Local index of an orbital within its atom.
    ! Output:
    !   The new contraction coefficients are set via the
    !   subroutine set_coef.
    use alloc           , only : de_alloc, re_alloc
    use atmfuncs        , only : noprims
    use contract_basis_c, only : get_total_coefs
    use contract_basis  , only : set_coef
    use parallel        , only : nodes
    use parallelsubs    , only : GlobalToLocalOrb
    use precision       , only : dp
#ifdef MPI
    use mpi_siesta      , only : MPI_COMM_WORLD, MPI_ALLREDUCE, &
                                 MPI_double_precision, MPI_sum
#endif
    implicit none
    integer, intent(in) :: nuat
      !! The number of atoms in unit cell.
    integer, intent(in) :: isa(nuat)
      !! A given atom's species ID.
    integer, intent(in) :: lasto(0:nuat)
      !! The orbital index of the last orbital belonging to a given atom.
    integer, intent(in) :: iphorb(*)
      !! Local index of an orbital within its atom.

    integer           :: icoef, totcoefs, ia, is, io, ioa, ipr
    real(dp), pointer :: new_coefs(:)
#ifdef MPI
    integer           :: MPI_error
    real(dp), pointer :: buffer(:)
#endif

    ! Array allocation (if needed)
    if ( .not. predcoef_inited ) then
      call predcoef_init( nuat, isa, lasto )
      predcoef_inited = .true.
    endif

    if ( .not. do_predcoef ) return

    ! We store the contraction coefficients from the previous step.
    ! predcoef_store also resets predc_calls to 4 if it's higher.
    predc_calls = predc_calls +1
    call predcoef_store( nuat, isa, lasto, iphorb )

    totcoefs = get_total_coefs()
    nullify( new_coefs )
    call re_alloc( new_coefs, 1, totcoefs, "new_coefs", "cont_predcoef" )
    new_coefs(:) = 0.0_dp

    ! We now make the extrapolation. Each node only performs this operation
    ! on the coefficients belonging to their local orbitals only.
    select case( predc_calls )
      case (1) ! Just use the old ones in the first call.
        call de_alloc( new_coefs, "new_coefs", "cont_predcoef" )
        return
      case (2) ! First extrapolation (bad)
        do icoef = 1, node_coefs
          new_coefs( coef_gindex(icoef) ) = 2.0_dp * coef_hist( icoef, 2 ) &
                                          - coef_hist( icoef, 1 )
        enddo
      case (3) ! First linear extrapolation
        do icoef = 1, node_coefs
           new_coefs( coef_gindex(icoef) ) = 2.0_dp * coef_hist( icoef, 3 ) &
                                           - 2.0_dp * coef_hist( icoef, 2 ) &
                                           + coef_hist( icoef, 1 )
        enddo
      case default ! Better extrapolation, needs 4 points.
        do icoef = 1, node_coefs
          new_coefs( coef_gindex(icoef) ) = 2.0_dp * coef_hist( icoef, 4 ) &
                                          - 2.0_dp * coef_hist( icoef, 3 ) &
                                          + 2.0_dp * coef_hist( icoef, 2 ) &
                                          - coef_hist( icoef, 1 )
        enddo
    end select

#ifdef MPI
    ! We globalise the coefficients.
    if ( nodes > 1 ) then
      nullify( buffer )
      call re_alloc( buffer, 1, totcoefs, "buffer", "cont_predcoef" )
      buffer(:) = 0.0_dp

      call MPI_ALLREDUCE( new_coefs, buffer, totcoefs, MPI_double_precision, &
                          MPI_sum, MPI_COMM_WORLD, MPI_error )

      do icoef = 1, totcoefs
        new_coefs(icoef) = buffer(icoef)
      enddo
      call de_alloc( buffer, "buffer", "cont_predcoef" )
    endif
#endif

    ! We finally store the coefficients for the new initial guess.
    icoef = 0
    do ia = 1, nuat
      is = isa(ia)

      do io = lasto(ia-1)+1, lasto(ia)
        ioa = iphorb(io)

        do ipr = 1, noprims(is)
          icoef = icoef +1
          call set_coef(ia, ioa, ipr, new_coefs(icoef))
        enddo
      enddo
    enddo

    call de_alloc( new_coefs, "new_coefs", "cont_predcoef" )
  end subroutine cont_predcoef

  subroutine predcoef_init( nuat, isa, lasto )
    !! Initialise local variables and arrays.
    ! Input:
    !   nuat         : The number of atoms in unit cell.
    !   isa(nuat)    : A given atom's species ID.
    !   lasto(0:nuat): The orbital index of the last orbital
    !                  belonging to a given atom.
    ! Output:
    !   In this module, node_coefs is properly calculated and
    !   coef_gindex/coef_hist are allocated and initialised.
    use alloc       , only : re_alloc
    use atmfuncs    , only : noprims
    use fdf         , only : fdf_get
    use parallel    , only : node, nodes
    use parallelsubs, only : GlobalToLocalOrb

    implicit none
    integer, intent(in) :: nuat
      !! The number of atoms in unit cell.
    integer, intent(in) :: isa(nuat)
      !! A given atom's species ID.
    integer, intent(in) :: lasto(0:nuat)
      !! The orbital index of the last orbital belonging to a given atom.

    integer :: io, iio, ia, is, ipr, gIndex

    node_coefs = 0

    do_predcoef = fdf_get( "Basis.Contraction.PredCoef", do_predcoef )
    if ( .not. do_predcoef ) return

    do ia = 1, nuat
      is = isa(ia)

      do io = lasto(ia-1)+1, lasto(ia)
        call GlobalToLocalOrb(io, node, nodes, iio)
        if ( iio < 1 ) cycle

        node_coefs = node_coefs + noprims(is)
      enddo
    enddo

    call re_alloc( coef_gindex, 1, node_coefs, "coef_gindex", &
                   "predcoef_init" )
    call re_alloc( coef_hist, 1, node_coefs, 1, 4, "coef_hist", &
                   "predcoef_init" )

    ! We reuse node_coefs as a counter
    node_coefs = 0
    gindex     = 0
    do ia = 1, nuat
      is = isa(ia)

      do io = lasto(ia-1)+1, lasto(ia)
        call GlobalToLocalOrb(io, node, nodes, iio)
        if ( iio < 1 ) then
          gIndex = gIndex + noprims(is)
          cycle
        endif

        do ipr = 1, noprims(is)
          node_coefs = node_coefs + 1
          gIndex     = gIndex     + 1

          coef_gindex(node_coefs) = gIndex
        enddo
      enddo
    enddo
  end subroutine predcoef_init

  subroutine predcoef_store( nuat, isa, lasto, iphorb )
    !! Stores the current coefficients in coef_hist.
    ! Input:
    !   nuat         : The number of atoms in unit cell.
    !   isa(nuat)    : A given atom's species ID.
    !   lasto(0:nuat): The orbital index of the last orbital
    !                  belonging to a given atom.
    !   iphorb(*)    : Local index of an orbital within its atom.
    ! Output:
    !   The old coefficients are stored in coef_hist. We only
    !   store the coefficients belonging to local orbitals for the
    !   node in order to save a little memory.
    use atmfuncs      , only : noprims
    use contract_basis, only : cont_coef
    use parallel      , only : node, nodes
    use parallelsubs  , only : GlobalToLocalOrb
    implicit none
    integer, intent(in) :: nuat
      !! The number of atoms in unit cell.
    integer, intent(in) :: isa(nuat)
      !! A given atom's species ID.
    integer, intent(in) :: lasto(0:nuat)
      !! The orbital index of the last orbital belonging to a given atom.
    integer, intent(in) :: iphorb(*)
      !! Local index of an orbital within its atom.

    integer :: io, ipr, iio, ioa, is, ia, icoef, ihist

    ! We lose the oldest coefficients and displace the rest.
    if ( predc_calls > 4 ) then
      predc_calls = 4

      do ihist = 1, 3
        do icoef = 1, node_coefs
          coef_hist(icoef, ihist) = coef_hist(icoef, ihist+1)
        enddo
      enddo
    endif

    ! Then we store the newest coefficients.
    icoef = 0
    do ia = 1, nuat
      is = isa(ia)

      do io = lasto(ia-1)+1, lasto(ia)
        call GlobalToLocalOrb(io, node, nodes, iio)
        if ( iio < 1 ) cycle

        ioa = iphorb(io)

        do ipr = 1, noprims(is)
          icoef = icoef +1
          coef_hist(icoef, predc_calls) = cont_coef(ia, ioa, ipr)
        enddo
      enddo
    enddo
  end subroutine predcoef_store
  
end module contract_predcoef

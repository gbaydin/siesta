module m_contract_pred
  use precision, only : dp
  implicit none
  public :: predcoef_finalize
  public :: cont_predcoef


  private
  real(dp), pointer :: coef_hist(:,:)
  integer , pointer :: coef_gindex(:)
  integer :: node_coefs      = 0
  integer :: predc_calls     = 0
  logical :: predcoef_inited = .false.

contains


  subroutine predcoef_init( nuat, isa, lasto )
    use alloc       , only : re_alloc
    use atmfuncs    , only : noprims
    use parallel    , only : node, nodes
    use parallelsubs, only : GlobalToLocalOrb

    implicit none
    integer, intent(in) :: nuat
    integer, intent(in) :: isa(nuat)
    integer, intent(in) :: lasto(0:nuat)

    integer :: io, iio, ia, is, ipr, gIndex

    node_coefs = 0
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
    call re_alloc( coef_hist, 1, node_coefs, 1, 5, "coef_hist", &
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

  subroutine predcoef_finalize()
    use alloc, only : de_alloc
    implicit none

    call de_alloc( coef_gindex, 'coef_gindex', 'predcoef_finalize' )
    call de_alloc( coef_hist   , 'coef_hist'   , 'predcoef_finalize' )
  end subroutine predcoef_finalize

  subroutine predcoef_store( nuat, isa, lasto, iphorb )
    use atmfuncs      , only : noprims
    use contract_basis, only : cont_coef
    use parallel      , only : node, nodes
    use parallelsubs  , only : GlobalToLocalOrb
    implicit none
    integer, intent(in) :: nuat
    integer, intent(in) :: isa(nuat)
    integer, intent(in) :: lasto(0:nuat)
    integer, intent(in) :: iphorb(*)

    integer :: io, ipr, iio, ioa, is, ia, icoef, ihist

    predc_calls = predc_calls +1

    if ( predc_calls > 4 ) then
      predc_calls = 4

      do ihist = 1, 3
        do icoef = 1, node_coefs
          coef_hist(icoef, ihist) = coef_hist(icoef, ihist+1)
        enddo
      enddo
    endif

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

  subroutine cont_predcoef( nuat, isa, lasto, iphorb )
    use alloc           , only : de_alloc, re_alloc
    use atmfuncs        , only : noprims
    use contract_basis_c, only : get_total_coefs
    use contract_basis  , only : set_coef, coef_tol
    use parallel        , only : node, nodes
    use parallelsubs    , only : GlobalToLocalOrb
    use precision       , only : dp
#ifdef MPI
    use mpi_siesta      , only : MPI_COMM_WORLD, MPI_ALLREDUCE, &
                                 MPI_double_precision, MPI_sum
#endif
    implicit none
    integer, intent(in) :: nuat
    integer, intent(in) :: isa(nuat)
    integer, intent(in) :: lasto(0:nuat)
    integer, intent(in) :: iphorb(*)

    integer           :: icoef, totcoefs, ia, is, io, ioa, iio, ipr
    real(dp), pointer :: new_coefs(:)
#ifdef MPI
    integer           :: MPI_error
    real(dp), pointer :: buffer(:)
#endif

    if ( .not. predcoef_inited ) then
      call predcoef_init( nuat, isa, lasto )
      predcoef_inited = .true.
    endif

    call predcoef_store( nuat, isa, lasto, iphorb )

    totcoefs = get_total_coefs()
    nullify( new_coefs )
    call re_alloc( new_coefs, 1, totcoefs, "new_coefs", "cont_predcoef" )
    new_coefs(:) = 0.0_dp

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
    if ( nodes > 1 ) then
      nullify( buffer )
      call re_alloc( buffer, 1, totcoefs, "buffer", "cont_predcoef" )
      buffer(:) = 0.0_dp

      call MPI_ALLREDUCE( new_coefs, buffer, totcoefs, MPI_double_precision, &
                          MPI_sum, MPI_COMM_WORLD, MPI_error )

      do icoef = 1, totcoefs
        new_coefs(icoef) = buffer(icoef)
        if ( abs( new_coefs(icoef) ) < coef_tol ) new_coefs(icoef) = 0.0_dp
      enddo
      call de_alloc( buffer, "buffer", "cont_predcoef" )
    endif
#endif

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
end module m_contract_pred
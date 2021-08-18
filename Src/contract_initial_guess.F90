!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module m_contract_ig
  !   This set of subroutines get an initial guess for the contraction
  ! coefficients starting from a decomposition (either QR or Eigenvalue)
  ! of the density matrix. This greatly accelerates the coefficient
  ! optimization process.
  !   We basically take the components of overlap and density matrix
  ! belonging to a given atom, and perform the decomposition on that
  ! square segment.
  !
  ! Relevant input option:
  !  * Basis.Contraction.IGmethod (1): Indicates whether we perform a
  !                                    RRQR (rank-revealing QR) when
  !                                    set to 1, or an eigenvalue
  !                                    decomposition when set to 2.
  !
  implicit none
  private
  public :: get_initial_guess ! Calculates the coefficient initial guess.

  public :: reset_siesta_vars ! Resets some arrays so change between the
                              ! contracted and full-primitive calculations.

contains

  subroutine get_initial_guess()
    use atmfuncs        , only : nofis, izofis
    use atomlist        , only : lasto, iaorb, iphorb
    use contract_basis_c, only : num_orbs, set_coef_c
    use fdf             , only : fdf_get
    use m_siesta_forces , only : siesta_forces
    use m_steps         , only : istp
    use parallel        , only : node, nodes
    use parallelsubs    , only : GlobalToLocalOrb
    use precision       , only : dp
    use siesta_geom     , only : na_u, isa
    use siesta_options  , only : SCFMustConverge, nscf, min_nscf
    use sparse_matrices , only : S, Dscf, listM => listh, numM => numh, &
                                 listMptr => listhptr
#ifdef MPI
    use mpi_siesta      , only : MPI_COMM_WORLD, MPI_ALLREDUCE, MPI_sum, &
                                 MPI_double_precision
#endif
    implicit none
    integer               :: iatom, jatom, is, mInd, io, jo, iio, jjo, &
                             norbs, nCont, ioa, nscf_old, mnscf_old
    logical               :: SCFConv_bak
    integer               :: decomp_method = 1 ! 1 = RRQR, 2 = EVD
    real(dp), allocatable :: Dcut(:,:), Scut(:,:), coefs(:,:), &
                             buffer(:), rcvbuffer(:)
#ifdef MPI
    integer :: MPI_error
#endif
    call timer('contraction_initial_guess', 1)
    decomp_method = fdf_get( 'Basis.Contraction.IGmethod', decomp_method )

    call reset_siesta_vars( .false. )
    nscf_old    = nscf
    mnscf_old   = min_nscf
    SCFConv_bak = SCFMustConverge
    min_nscf        = 1
    nscf            = 1
    SCFMustConverge = .false.

    mInd = 0 ! dummy for siesta_forces
    call timer('scf_initial_guess', 1)
    call siesta_forces( mInd )
    call timer('scf_initial_guess', 2)

    do iatom = 1, na_u
      call timer('cont_ig_matrices', 1)

      is = isa(iatom)
      nOrbs = nofis(is)
      nCont = num_orbs( izofis(is) )
      allocate( Dcut(nOrbs, nOrbs), Scut(nOrbs, nOrbs), &
                buffer(nOrbs*2), rcvbuffer(nOrbs*2) )

      do io = lasto(iatom-1)+1, lasto(iatom)
        rcvbuffer = 0.0_dp
        call GlobalToLocalOrb( io, node, nodes, iio )
        ioa = iphorb(io)

        ! Dirty fix for parallelization, should be done better.
        if ( iio < 1 ) then
          buffer = 0.0_dp
        else
          do jjo = 1, numM(iio)
            mInd = listMptr(iio) + jjo
            jo   = listM(mInd)

            jatom = iaorb(jo)

            if ( jatom /= iatom ) cycle

            ! If we found the orbitals corresponding to the atom,
            ! we print every term Mij for a given i, and exit.
            buffer(1       : nOrbs)   = Dscf(mInd : mInd + nOrbs -1, 1)
            buffer(nOrbs+1 : nOrbs*2) = S(mInd : mInd + nOrbs -1)
            exit
          enddo
        endif
#ifdef MPI
        call MPI_ALLREDUCE( buffer, rcvbuffer, nOrbs*2, MPI_double_precision, &
                            MPI_sum, MPI_COMM_WORLD, MPI_error )
#else
        rcvbuffer = buffer
#endif
        Dcut( ioa, : ) = rcvbuffer(1       : nOrbs)
        Scut( ioa, : ) = rcvbuffer(nOrbs+1 : nOrbs*2)
      enddo
      deallocate( buffer, rcvbuffer )
      call timer('cont_ig_matrices', 2)

      call timer('cont_ig_decomp', 1)
      ! Here we should "globalize" S and D arrays.
      allocate( coefs( nOrbs, nCont ) )
      select case ( decomp_method )
      case ( 1 )
        call decompose_rrqr( Scut, Dcut, coefs, .true. )
      case ( 2 )
        call decompose_evd( Scut, Dcut, coefs, .true. )
      case default
        call decompose_rrqr( Scut, Dcut, coefs, .true. )
      end select

      do io = 1, nOrbs
      do jo = 1, nCont
        if ( abs(coefs(io, jo)) < 1d-6 ) cycle
        call set_coef_c( iatom, jo, io, coefs(io, jo) )
      enddo
      enddo
      call timer('cont_ig_decomp', 2)

      deallocate( Dcut, Scut, coefs )
    enddo

    call reset_siesta_vars( .true. )
    istp = 0

    nscf            = nscf_old
    min_nscf        = mnscf_old
    SCFMustConverge = SCFConv_bak
    call timer('contraction_initial_guess', 2)
  end subroutine get_initial_guess

  subroutine reset_siesta_vars( contracted_space )
    ! This routine basically resets all relevant siesta arrays to switch
    ! between the contracted and the full primitive spaces.
    use alloc           , only : re_alloc, de_alloc
    use atomlist        , only : initatomlists, superc, no_u, no_l, &
                                 indxua, lasto, lastkb, lastpr, qa, amass, &
                                 in_kb_orb_u_range, iaorb, iphorb, indxuo, &
                                 iaprim, iprimit, indxupr, Datm, rco, iaKB,&
                                 iphKB, rckb
    use contract_basis_c, only : contractions_on, contractions_off
    use kpoint_scf_m    , only : kpoint_scf
    use m_eo            , only : eo, qo
    use m_rmaxh         , only : rmaxh
    use m_spin          , only : spin
    use parallel        , only : node, nodes
    use parallelsubs    , only : GetNodeOrbs
    use siesta_geom     , only : na_u, xa, ucell, scell, nsc

    implicit none
    logical, intent(in) :: contracted_space

    call de_alloc( indxua, 'indxua', 'reset_siesta_vars' )
    call de_alloc( lastkb, 'lastkb', 'reset_siesta_vars' )
    call de_alloc( lasto , 'lasto' , 'reset_siesta_vars' )
    call de_alloc( lastpr, 'lastpr', 'reset_siesta_vars' )
    call de_alloc( qa    , 'qa'    , 'reset_siesta_vars' )
    call de_alloc( amass , 'amass' , 'reset_siesta_vars' )
    call de_alloc( in_kb_orb_u_range, 'in_kb', 'reset_siesta_vars' )

    call de_alloc( iaorb  , 'iaorb'  , 'reset_siesta_vars' )
    call de_alloc( iphorb , 'iphorb' , 'reset_siesta_vars' )
    call de_alloc( indxuo , 'indxuo' , 'reset_siesta_vars' )
    call de_alloc( iaprim , 'iaprim' , 'reset_siesta_vars' )
    call de_alloc( iprimit, 'iprimit', 'reset_siesta_vars' )
    call de_alloc( indxupr, 'indxupr', 'reset_siesta_vars' )

    call de_alloc( Datm , 'Datm' , 'reset_siesta_vars' )
    call de_alloc( rco  , 'rco'  , 'reset_siesta_vars' )
    call de_alloc( iaKB , 'iaKB' , 'reset_siesta_vars' )
    call de_alloc( iphKB, 'iphKB', 'reset_siesta_vars' )
    call de_alloc( rckb , 'rckb' , 'reset_siesta_vars' )

    if (contracted_space) then
      call contractions_on()
    else
      call contractions_off()
    endif

    call initatomlists()
    call initparallel( no_u, na_u, lasto, xa, ucell, rmaxh )
    call GetNodeOrbs( no_u, node, nodes, no_l )
    call superc( ucell, scell, nsc )

    call de_alloc( eo,  'eo', 'siesta_init' )
    call de_alloc( qo,  'qo', 'siesta_init' )
    nullify( eo, qo )
    call re_alloc( eo, 1, no_u, 1, spin%spinor, 1, kpoint_scf%N, 'eo', &
                   'siesta_init')
    call re_alloc( qo, 1, no_u, 1, spin%spinor, 1, kpoint_scf%N, 'qo', &
                   'siesta_init')
  end subroutine reset_siesta_vars

  subroutine decompose_rrqr( smat, themat, coefs, dec_orthog )
    ! Perfoms the Rank-Revealing QR decomposition.
    use precision, only : dp
    implicit none
    logical , intent(in)    :: dec_orthog
    real(dp), intent(out)   :: coefs(:,:)
    real(dp), intent(inout) :: smat(:,:)
    real(dp), intent(inout) :: themat(:,:)

    integer               :: msize, irow, lwork, info, topev
    real(dp), allocatable :: sinv(:,:), Umat(:,:)
    real(dp), allocatable :: evs(:), work(:)
    integer , allocatable :: evind(:)

    msize = size( smat , 1 )
    topev = size( coefs, 2 )
    allocate( evs(msize), evind(msize), umat(msize,msize) )

    if ( dec_orthog ) then
      ! Here, S becomes S^-1/2, and Sinv is S^1/2
      allocate( sinv(msize, msize) )
      call decomp_smat( smat, sinv )

      ! We now transform Rho to the pseudo-orthonormal basis.
      themat = matmul( themat, transpose(sinv) )
      themat = matmul( sinv  , themat )
    endif

    umat = themat
    if ( allocated(WORK) ) deallocate(WORK)
    allocate( WORK( 1 ) )
    call dgeqp3( msize, msize, umat, msize, evind, evs, work, -1, info )

    LWORK = INT( WORK(1) )
    evind = 0
    if ( allocated(WORK) ) deallocate(WORK)
    allocate( WORK( LWORK ) )
    call dgeqp3( msize, msize, umat, msize, evind, evs, work, lwork, info )

    deallocate( evs, umat, WORK )

    do irow = 1, topev
      coefs(:,irow) = themat(:, evind(irow))
    enddo

    if ( dec_orthog ) then
      coefs = matmul( smat, coefs )
      deallocate( sinv )
    endif
  end subroutine decompose_rrqr

  subroutine decompose_evd( smat, themat, coefs, dec_orthog )
    ! Performs the Eigenvalue Decomposition
    use precision, only : dp
    implicit none
    logical , intent(in)    :: dec_orthog
    real(dp), intent(out)   :: coefs(:,:)
    real(dp), intent(inout) :: smat(:,:)
    real(dp), intent(inout) :: themat(:,:)

    integer               :: msize, irow, lwork, info, topev
    real(dp), allocatable :: sinv(:,:), Umat(:,:)
    real(dp), allocatable :: evs(:), work(:)
    integer , allocatable :: evind(:)

    msize = size( smat, 1 )
    topev = size( coefs, 2 )
    allocate( evs(msize) )

    if ( dec_orthog ) then
      ! Here, S becomes S^-1/2, and Sinv is S^1/2
      allocate( sinv(msize, msize) )
      call decomp_smat( smat, sinv )

      ! We now transform Rho to the orthonormal basis.
      themat = matmul( themat, transpose(sinv) )
      themat = matmul( sinv  , themat )
    endif

    if ( allocated(WORK) ) deallocate(WORK)
    allocate( WORK( 1 ) )
    call dsyev( 'V', 'L', msize, themat, msize, evs, WORK, -1, info )

    LWORK = INT( WORK(1) )
    if ( allocated(WORK) ) deallocate(WORK)
    allocate( WORK( LWORK ) )
    call dsyev( 'V', 'L', msize, themat, msize, evs, WORK, LWORK, info )
    deallocate( WORK )

    ! We sort the eigenvalues by absolute value. We need to keep the indeces
    ! for eigenvector sort.
    allocate( Umat(msize, msize), evind(msize) )
    call bubble_sort( evs, evind )

    ! We flip the eigenvector matrix in agreement with eigenvalue sort.
    do irow = 1, msize
      Umat(:,irow) = themat(:,evind(irow))
    enddo
    themat = Umat
    deallocate( Umat, evind, evs )

    coefs(:,:) = themat(:,1:topev)

    if ( dec_orthog ) then
      coefs = matmul( smat  , coefs )
      deallocate( sinv )
    endif
  end subroutine decompose_evd

  subroutine decomp_smat( smat_d, sinv_d )
    ! Calculates the matrix S^(-1/2) using a Löwdin
    ! decomposition, two convert into a semi-orthonormal basis.
    use precision, only : dp
    implicit none
    real(dp), intent(out)   :: sinv_d(:,:)
    real(dp), intent(inout) :: smat_d(:,:)

    real(dp), allocatable :: work(:), eval(:), tmp(:,:)
    integer :: lwork, msize, info, ielem


    sinv_d = smat_d
    msize  = size(smat_d,1)
    allocate( eval( msize ) )

    if ( allocated(WORK) ) deallocate(WORK)
    allocate( WORK( 1 ) )
    call dsyev( 'V', 'L', msize, smat_d, msize, eval, WORK, -1, info )

    LWORK = INT( WORK(1) )
    if ( allocated(WORK) ) deallocate(WORK)
    allocate( WORK( LWORK ) )
    call dsyev( 'V', 'L', msize, smat_d, msize, eval, WORK, LWORK, info )
    deallocate( WORK )


    allocate( tmp( msize, msize ) )
    ! Here tmp becomes s^-1/2
    tmp = 0.0D0
    do ielem = 1, msize
      tmp(ielem, ielem) = 1.0D0 / sqrt( eval(ielem) )
    enddo

    tmp    = matmul( tmp   , transpose(smat_d) )
    smat_d = matmul( smat_d, tmp )
    sinv_d = matmul( sinv_d, smat_d )
    deallocate( eval, tmp )
  end subroutine decomp_smat


  subroutine bubble_sort(vec, idx)
    ! Sorts array components from max to min according to the
    ! absolute values of each component.
    use precision, only : dp
    implicit none
    integer     , intent(out)   :: idx(:)
    real(dp), intent(inout) :: vec(:)

    real(dp) :: tmp
    integer      :: ie, je, tmpi
    logical      :: swapped

    do ie = 1, size(vec)
      idx(ie) = ie
    enddo

    do je = size(vec)-1, 1, -1
      swapped = .false.

      do ie = 1, je
        if ( abs(vec(ie)) > abs(vec(ie+1)) ) then
          tmp       = vec(ie)
          vec(ie)   = vec(ie+1)
          vec(ie+1) = tmp

          tmpi      = idx(ie)
          idx(ie)   = idx(ie+1)
          idx(ie+1) = tmpi

          swapped   = .true.
        endif
      enddo
      if ( .not. swapped ) exit
    enddo

    ie = 1
    je = size(vec)
    do
      if ( ie >= je ) exit
      tmp     = vec(ie)
      vec(ie) = vec(je)
      vec(je) = tmp

      tmpi    = idx(ie)
      idx(ie) = idx(je)
      idx(je) = tmpi

      ie = ie +1
      je = je -1
    enddo
  end subroutine bubble_sort
end module m_contract_ig

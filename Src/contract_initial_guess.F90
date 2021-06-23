module m_contract_ig
  implicit none
  private
  public :: get_initial_guess

contains

  subroutine get_initial_guess()
    use atmfuncs       , only : nofis, izofis
    use atomlist       , only : lasto, iaorb, iphorb
    use contract_basis , only : num_orbs, set_coef
    use m_siesta_forces, only : siesta_forces
    use parallel       , only : node, nodes
    use parallelsubs   , only : GlobalToLocalOrb
    use precision      , only : dp
    use siesta_geom    , only : na_u, isa
    use sparse_matrices, only : S, Dscf, listM => listh, numM => numh, &
                                listMptr => listhptr

    implicit none
    integer :: iatom, jatom, is, mInd, io, jo, iio, jjo, norbs, nCont, ioa
    real(dp), allocatable :: Dcut(:,:), Scut(:,:), coefs(:,:)

    call reset_siesta_vars( .false. )
    mInd = 0 ! dummy for siesta_forces
    call siesta_forces( mInd )

    do iatom = 1, na_u
      is = isa(iatom)
      nOrbs = nofis(is)
      nCont = num_orbs( izofis(is) )
      allocate( Dcut(nOrbs, nOrbs), Scut(nOrbs, nOrbs) )

      do io = lasto(iatom-1)+1, lasto(iatom)
        call GlobalToLocalOrb( io, node, nodes, iio )
        if ( iio < 1 ) cycle
        ioa = iphorb(io)

        do jjo = 1, numM(iio)
          mInd = listMptr(iio) + jjo
          jo   = listM(mInd)

          jatom = iaorb(jo)

          if ( jatom /= iatom ) cycle

          ! If we found the orbitals corresponding to the atom,
          ! we print every term Mij for a given i, and exit.
          Dcut( ioa, : ) = Dscf(mInd : mInd + nofis(is) -1, 1)
          Scut( ioa, : ) = S(mInd : mInd + nofis(is) -1)
          exit
        enddo
      enddo

      ! Here we should "globalize" S and D arrays.
      allocate( coefs( nOrbs, nCont ) )
      call decompose_rrqr( Scut, Dcut, coefs )

      do io = 1, nOrbs
      do jo = 1, nCont
        call set_coef( iatom, jo, io, coefs(io, jo) )
      enddo
      enddo

      deallocate( Dcut, Scut, coefs )
    enddo

    call reset_siesta_vars( .true. )
  end subroutine get_initial_guess

  subroutine reset_siesta_vars( restore )
    use alloc         , only : re_alloc, de_alloc
    use atomlist      , only : lasto, reset_atomlists, initatomlists, &
                                no_u, no_l
    use contract_basis, only : contractions_on, contractions_off
    use kpoint_scf_m  , only : kpoint_scf
    use m_eo          , only : eo, qo
    use m_rmaxh       , only : rmaxh
    use m_spin        , only : spin
    use m_struct_init , only : struct_init
    use parallel      , only : node, nodes
    use parallelsubs  , only : GetNodeOrbs
    use siesta_geom   , only : na_u, xa, ucell

    implicit none
    logical, intent(in) :: restore

    call reset_atomlists()

    if (restore) then
      call contractions_on()
    else
      call contractions_off()
    endif

    call struct_init()
    call initatomlists()
    call initparallel( no_u, na_u, lasto, xa, ucell, rmaxh )
    call GetNodeOrbs(no_u, node, nodes, no_l)

    call de_alloc(eo,  'eo', 'siesta_init')
    call de_alloc(qo,  'qo', 'siesta_init')
    nullify(eo,qo)
    call re_alloc(eo, 1, no_u, 1, spin%spinor, 1, kpoint_scf%N, 'eo', &
                   'siesta_init')
    call re_alloc(qo, 1, no_u, 1, spin%spinor, 1, kpoint_scf%N, 'qo', &
                   'siesta_init')
  end subroutine reset_siesta_vars

  subroutine decompose_rrqr( smat, themat, coefs )
    use precision, only : dp
    implicit none
    real(dp), intent(out)   :: coefs(:,:)
    real(dp), intent(inout) :: smat(:,:)
    real(dp), intent(inout) :: themat(:,:)

    integer               :: msize, irow, icol, lwork, info, topev
    character(len=70)     :: out_fmt
    real(dp), allocatable :: sinv(:,:), Umat(:,:), amat(:,:)
    real(dp), allocatable :: evs(:), work(:)
    integer , allocatable :: evind(:)

    msize = size( smat , 1 )
    topev = size( coefs, 2 )

    ! Here, S becomes S^-1/2, and Sinv is S^1/2
    allocate( sinv(msize, msize), evs(msize), evind(msize), umat(msize,msize) )
    !call decomp_smat( smat, sinv )

    ! We now transform Rho to the pseudo-orthonormal basis.
    !themat = matmul( themat, transpose(sinv) )
    !themat = matmul( sinv  , themat )

    umat = themat
    if ( allocated(WORK) ) deallocate(WORK)
    allocate( WORK( 1 ) )
    call dgeqp3( msize, msize, umat, msize, evind, evs, work, -1, info )

    LWORK = INT( WORK(1) )
    evind = 0
    if ( allocated(WORK) ) deallocate(WORK)
    allocate( WORK( LWORK ) )
    call dgeqp3( msize, msize, umat, msize, evind, evs, work, lwork, info )

    deallocate( evs, umat, WORK, sinv )

    do irow = 1, topev
       coefs(:,irow) = themat(:, evind(irow))
    enddo

    !coefs = matmul( smat  , coefs )

  end subroutine decompose_rrqr

  subroutine decompose_evd( smat, themat, coefs )
    use precision, only : dp
    implicit none
    real(dp), intent(out)   :: coefs(:,:)
    real(dp), intent(inout) :: smat(:,:)
    real(dp), intent(inout) :: themat(:,:)

    integer           :: msize, nocc, irow, icol, lwork, info, topev
    character(len=70) :: out_fmt
    real(dp), allocatable :: sinv(:,:), Umat(:,:), amat(:,:)
    real(dp), allocatable :: evs(:), work(:)
    integer , allocatable :: evind(:)

    msize = size( smat, 1 )
    topev = size( coefs, 2 )
    ! Here, S becomes S^-1/2, and Sinv is S^1/2
    allocate( sinv(msize, msize), evs(msize) )
    call decomp_smat( smat, sinv )

    ! We now transform Rho to the orthonormal basis.
    themat = matmul( themat, transpose(sinv) )
    themat = matmul( sinv  , themat )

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
    deallocate( Umat, evind, evs, sinv )

    coefs(:,:) = themat(:,1:topev)
    coefs = matmul( smat  , coefs )

  end subroutine decompose_evd

  subroutine decomp_smat( smat_d, sinv_d )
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

  ! subroutine distribute_nodes()
  !   use atomlist   , only : rmaxo
  !   use contract_basis, only: contractions_on, contractions_off
  !   use siesta_geom, only : na_u, xa, scell
  !   use neighbour  , only : mneighb, jan
  !   use parallel   , only : node, nodes
  !   use precision  , only : dp
  !   implicit none

  !   integer :: iatom, latom, nnia, bknodes, bknode


  !   bknodes = nodes
  !   nodes   = 1

  !   ! We turn off contractions in order to perform the calculations on
  !   ! the whole primitive space.
  !   call contractions_off()
  !   call mneighb( scell, 2.0_dp * rmaxo, na, xa, 0, 0, nnia )

  !   do iatom = 1, na_u
  !     call global_to_local_atom( iatom, node, bknodes, latom )
  !     if ( latom < 1 ) cycle

  !     bknode = node
  !     node   = 1
  !     call mneighb( scell, 2.0_dp * rmaxo, na, xa, iatom, 0, nnia )

  !     ! Now jan should contain the atoms needed for each cluster,
  !     ! we need to resize the arrays or something...

  !     node = bknode
  !   enddo

  !   nodes = bknodes
  !   call contractions_on()

  ! end subroutine distribute_nodes

  ! subroutine global_to_local_atom(gAtm, node, nodes, lAtm)
  !   implicit none

  !    LBlock = ( (gAtm -1 - Node) / Nodes)
  !    lAtm   = LBlock +1

  !    atmChk = ( LBlock * Nodes + Node ) + 1
  !    if ( atmChk /= gAtm ) lAtm = 0
  ! end subroutine global_to_local_atom


end module m_contract_ig

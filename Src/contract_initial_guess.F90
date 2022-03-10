!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module contract_ig
  !!   This set of subroutines get an initial guess for the contraction
  !! coefficients starting from a decomposition (either QR or Eigenvalue)
  !! of the density matrix. This greatly accelerates the coefficient
  !! optimization process.
  !!   We basically take the components of overlap and density matrix
  !! belonging to a given atom, and perform the decomposition on that
  !! square segment. We also separate atoms in "regions" to speed up
  !! calculations, not even fully solving the SCF cycle.
  !!
  !! Relevant input option:
  !!  * Basis.Contraction.IG.method (2): Indicates whether we perform a RRQR
  !!                                     (rank-revealing QR) when set to 1, or
  !!                                     an eigenvalue decomposition when 2.
  !!  * Basis.Contraction.IG.nSplit (1): The number of "splits" along each
  !!                                     axis. This number cubed is the final
  !!                                     number of regions used for the initial
  !!                                     guess calculation. i.e. splitting each
  !!                                     axis in 2 gives a total of 8 regions.
  !!
  use precision, only : dp
  implicit none
  private
  public :: get_initial_guess ! Calculates the coefficient initial guess.

  public :: reset_siesta_vars ! Resets some arrays so change between the
                              ! contracted and full-primitive calculations.

  type struct_backup_t
    !! Datastructure to backup geometric atom data.
    integer           :: natoms
      !! Total number of atoms.
    integer , pointer :: isa(:)
      !! Atom species index.
    integer , pointer :: iza(:)
      !! Atomic number for each atom.
    real(dp), pointer :: xa(:,:)
      !! Atom coordinates.
  end type struct_backup_t

  type geom_partition_t
    !! Datastructure to store split-region information.
    integer           :: nparts
      !! Number of partitions along each axis (X,Y,Z).
    integer           :: nregions
      !! Total number of regions, nparts cubed.
    integer , pointer :: reg_atoms(:)
      !! Number of atoms in each region.
    integer , pointer :: atom_idx_in_reg(:,:)
      !! Atom index of atoms within each region.
  end type geom_partition_t
contains

  subroutine get_initial_guess( )
    !! Calculates the initial guess for orbital contraction coefficients.
    use atmfuncs        , only : nofis, izofis
    use atomlist        , only : lasto, iaorb, iphorb
    use contract_basis_c, only : num_cont_orbs, set_coef_c, &
                                 set_primitives_coefficients
    use contract_basis  , only : set_contract_iter_count
    use fdf             , only : fdf_get
    use m_siesta_forces , only : siesta_forces
    use m_steps         , only : istp
    use m_ts_global_vars, only : TSmode
    use parallel        , only : node, nodes
    use parallelsubs    , only : GlobalToLocalOrb
    use precision       , only : dp
    use siesta_geom     , only : isa
    use siesta_options  , only : SCFMustConverge, nscf, min_nscf, neigwanted, &
                                 isolve, UseSaveDM
    use sparse_matrices , only : S, Dscf, listM => listh, numM => numh, &
                                 listMptr => listhptr
#ifdef MPI
    use mpi_siesta      , only : MPI_COMM_WORLD, MPI_ALLREDUCE, MPI_sum, &
                                 MPI_double_precision
#endif
    implicit none
    integer                :: iatom, jatom, is, mInd, io, jo, iio, jjo, &
                              norbs, nCont, ioa, joa, nscf_bak, mnscf_bak, iiatom, &
                              neig_bak, ireg, isolve_bak
    logical                :: SCFConv_bak, TS_bak, sign_set, UseSaveDM_bak
    integer                :: decomp_method = 2 ! 1 = RRQR, 2 = EVD
    real(dp)               :: sign_fac
    real(dp), allocatable  :: Dcut(:,:), Scut(:,:), coefs(:,:), &
                              buffer(:), rcvbuffer(:)
    type(struct_backup_t)  :: geom_back
    type(geom_partition_t) :: geom_regions
#ifdef MPI
    integer :: MPI_error
#endif
    call timer('contraction_initial_guess', 1)
    decomp_method = fdf_get( 'Basis.Contraction.IG.method', decomp_method )

    call backup_geometry( geom_back )
    call partition_geometry( geom_regions )

    neig_bak      = neigwanted
    nscf_bak      = nscf
    mnscf_bak     = min_nscf
    SCFConv_bak   = SCFMustConverge
    TS_bak        = TSmode
    isolve_bak    = isolve
    UseSaveDM_bak = UseSaveDM
    min_nscf        = 1
    nscf            = 5
    SCFMustConverge = .false.
    TSmode          = .false.
    isolve          = 0
    UseSaveDM       = .false.

    ! This is done to avoid post-scf work during initial guess calculation.
    call set_contract_iter_count( 10 )

    do ireg = 1, geom_regions%nregions
      if ( geom_regions%reg_atoms(ireg) < 1 ) cycle

      call timer('cont_ig_scf', 1)
      call reduce_geometry( geom_back, geom_regions, ireg )

      mInd = 0
      call siesta_forces( mInd )
      call timer('cont_ig_scf', 2)

      call timer('cont_ig_matrices', 1)

      do iatom = 1, geom_regions%reg_atoms(ireg)
        iiatom = geom_regions%atom_idx_in_reg(iatom,ireg)
        is     = isa(iatom)
        nOrbs  = nofis(is)
        nCont  = num_cont_orbs( geom_back%isa(iiatom) )

        allocate( Dcut(nOrbs, nOrbs), Scut(nOrbs, nOrbs), &
                  buffer(nOrbs*2), rcvbuffer(nOrbs*2) )

        do io = lasto(iatom-1)+1, lasto(iatom)
          buffer    = 0.0_dp
          rcvbuffer = 0.0_dp
          call GlobalToLocalOrb( io, node, nodes, iio )
          ioa = iphorb(io)

          ! Dirty fix for parallelization, could be done better.
          if ( iio > 0 ) then
            do jjo = 1, numM(iio)
              mInd  = listMptr(iio) + jjo
              jo    = listM(mInd)
              jatom = iaorb(jo)

              if ( jatom /= iatom ) cycle

              ! We need to do some reordering given how mneighb works
              ! sometimes...
              mInd = mInd -1
              do joa = 1, nOrbs
                jo = listM( mInd + joa )
                jo = iphorb( jo )

                buffer( jo )       = Dscf( mInd + joa, 1 )
                buffer( jo+nOrbs ) = S( mInd + joa )
              enddo

              ! If we found the orbitals corresponding to the atom,
              ! we print every term Mij for a given i, and exit.
              exit
            enddo
          endif
#ifdef MPI
          call MPI_ALLREDUCE( buffer, rcvbuffer, nOrbs*2, MPI_double_precision, &
                              MPI_sum, MPI_COMM_WORLD, MPI_error )
#else
          rcvbuffer = buffer
#endif
          Dcut( :, ioa ) = rcvbuffer(1       : nOrbs)
          Scut( :, ioa ) = rcvbuffer(nOrbs+1 : nOrbs*2)
        enddo ! io
        deallocate( buffer, rcvbuffer )

        ! Here we should "globalize" S and D arrays.
        allocate( coefs( nOrbs, nCont ) )
        select case ( decomp_method )
        case ( 1 )
          call decompose_rrqr( Scut, Dcut, coefs, .true. )
        case ( 2 )
          call decompose_evd(  Scut, Dcut, coefs, .true. )
        case default
          call decompose_rrqr( Scut, Dcut, coefs, .true. )
        end select

        ! We set the sign of the whole linear combination
        ! according to the first non-zero coefficient.
        sign_set = .false.
        sign_fac = 1.0_dp
        do io = 1, nOrbs
        do jo = 1, nCont
          if ( abs(coefs(io, jo)) < 1d-4 ) cycle
          if ( .not. sign_set ) then
            sign_set = .true.
            if ( coefs(io, jo) < 0.0_dp ) sign_fac = -1.0_dp
          endif

          call set_coef_c( iiatom, jo, io, coefs(io, jo) * sign_fac )
        enddo
        enddo

        deallocate( Dcut, Scut, coefs )
      enddo ! iatom
      call timer('cont_ig_matrices', 2)
    enddo ! ireg

    call restore_geometry( geom_back, .true. )
    call reset_siesta_vars( .true. )
    call set_primitives_coefficients( isa )
    call set_contract_iter_count( 0 )

    istp = 0

    neigwanted      = neig_bak
    nscf            = nscf_bak
    min_nscf        = mnscf_bak
    SCFMustConverge = SCFConv_bak
    TSmode          = TS_bak
    isolve          = isolve_bak
    UseSaveDM       = UseSaveDM_bak
    call timer('contraction_initial_guess', 2)
  end subroutine get_initial_guess

  subroutine reset_siesta_vars( contracted_space )
    !! This routine basically resets all relevant siesta arrays to switch
    !! between the contracted and the full primitive spaces.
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
    use siesta_options  , only : neigwanted

    implicit none
    logical, intent(in) :: contracted_space
      !! Indicates whether we are resetting towards the contracted or
      !! the primitive space.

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

    if ( contracted_space ) then
      call contractions_on()
    else
      call contractions_off()
    endif

    call initatomlists()
    call initparallel( no_u, na_u, lasto, xa, ucell, rmaxh )

    ! This routine only does something when using spatial
    ! distributions.
    if ( contracted_space ) &
      call distribute_primitives( na_u, lastpr, node, nodes )

    call GetNodeOrbs( no_u, node, nodes, no_l )
    call superc( ucell, scell, nsc )
    neigwanted = no_u

    call de_alloc( eo,  'eo', 'siesta_init' )
    call de_alloc( qo,  'qo', 'siesta_init' )
    nullify( eo, qo )
    call re_alloc( eo, 1, no_u, 1, spin%spinor, 1, kpoint_scf%N, 'eo', &
                   'siesta_init')
    call re_alloc( qo, 1, no_u, 1, spin%spinor, 1, kpoint_scf%N, 'qo', &
                   'siesta_init')
  end subroutine reset_siesta_vars

  subroutine backup_geometry( geom_back )
    !! Makes a backup of the global geometry.
    use alloc      , only : re_alloc
    use atomlist   , only : iza
    use siesta_geom, only : na_u, xa, isa

    implicit none
    type(struct_backup_t), intent(inout) :: geom_back
      !! Data structure containing atom geometry backup.
    integer :: ia

    geom_back%natoms = na_u

    nullify( geom_back%isa, geom_back%iza, geom_back%xa )
    call re_alloc( geom_back%isa, 1, na_u         , 'isa', 'backup_geometry' )
    call re_alloc( geom_back%iza, 1, na_u         , 'iza', 'backup_geometry' )
    call re_alloc( geom_back%xa , 1,    3, 1, na_u, 'xa' , 'backup_geometry' )

    do ia = 1, na_u
      geom_back%isa(ia)    = isa(ia)
      geom_back%iza(ia)    = iza(ia)
      geom_back%xa(1:3,ia) = xa(1:3,ia)
    enddo
  end subroutine backup_geometry

  subroutine restore_geometry( geom_back, erase_backup )
    !! Restores data from the original geometry.
    use alloc      , only : de_alloc, re_alloc
    use atomlist   , only : iza
    use siesta_geom, only : na_u, xa, isa

    implicit none
    logical              , intent(in)    :: erase_backup
      !! Whether we should delete the backup after copying.
    type(struct_backup_t), intent(inout) :: geom_back
      !! The structure containing the geometry backup.

    integer :: ia

    na_u = geom_back%natoms
    if ( associated(isa) ) call de_alloc( isa, 'isa', 'restore_geometry' )
    if ( associated(iza) ) call de_alloc( iza, 'isa', 'restore_geometry' )
    if ( associated(xa ) ) call de_alloc( xa , 'xa' , 'restore_geometry' )

    call re_alloc( isa, 1, na_u         , 'isa', 'restore_geometry' )
    call re_alloc( iza, 1, na_u         , 'iza', 'restore_geometry' )
    call re_alloc( xa , 1,    3, 1, na_u, 'xa' , 'restore_geometry' )

    do ia = 1, na_u
      isa(ia)    = geom_back%isa(ia)
      iza(ia)    = geom_back%iza(ia)
      xa(1:3,ia) = geom_back%xa(1:3,ia)
    enddo

    if ( .not. erase_backup ) return
    geom_back%natoms = 0
    call de_alloc( geom_back%isa, 'geom_back%isa', 'restore_geometry' )
    call de_alloc( geom_back%iza, 'geom_back%iza', 'restore_geometry' )
    call de_alloc( geom_back%xa , 'geom_back%xa' , 'restore_geometry' )

  end subroutine restore_geometry

  subroutine reduce_geometry( geom_back, regs, this_reg )
    !! Reallocates arrays to those belonging to the current region.
    use alloc      , only : re_alloc, de_alloc
    use atomlist   , only : iza
    use siesta_geom, only : na_u, xa, isa

    implicit none
    integer               , intent(in)    :: this_reg
      !! Current region.
    type(geom_partition_t), intent(in)    :: regs
      !! Structure containing split-region data.
    type(struct_backup_t) , intent(inout) :: geom_back
      !! Structure containing atom geometry backup.

    integer  :: ia, ina, ntot

    call restore_geometry( geom_back, .false. )
    call reset_siesta_vars( .false. )

    na_u = regs%reg_atoms(this_reg)
    if ( associated(isa) ) call de_alloc( isa, 'isa', 'restore_geometry' )
    if ( associated(iza) ) call de_alloc( iza, 'isa', 'restore_geometry' )
    if ( associated(xa ) ) call de_alloc( xa , 'xa' , 'restore_geometry' )

    call re_alloc( isa, 1, na_u         , 'isa', 'restore_geometry' )
    call re_alloc( iza, 1, na_u         , 'iza', 'restore_geometry' )
    call re_alloc( xa , 1,    3, 1, na_u, 'xa' , 'restore_geometry' )

    ntot = 0
    do ina = 1, regs%reg_atoms(this_reg)
      ia = regs%atom_idx_in_reg( ina, this_reg )

      ! We skip supercell atoms.
      if ( ia > geom_back%natoms ) cycle
      ntot = ntot +1

      isa(ntot)    = geom_back%isa(ia)
      iza(ntot)    = geom_back%iza(ia)
      xa(1:3,ntot) = geom_back%xa(1:3,ia)
    enddo

    call reset_siesta_vars( .false. )
  end subroutine reduce_geometry

  subroutine partition_geometry( regs )
    !! Makes the regions using a geometric criterium.
    use alloc      , only : re_alloc
    use fdf        , only : fdf_get
    use siesta_geom, only : na_u, xa

    implicit none
    type(geom_partition_t), intent(inout) :: regs
      !! Structure containing split-region data.

    integer  :: ireg, iatom, icrd, c_ratio(3)
    real(dp) :: c_ori(3), c_end(3), size_reg(3)
    integer, pointer :: atom_regs(:)


    regs%nparts   = fdf_get( 'Basis.Contraction.IG.nSplit', 1 )
    regs%nregions = regs%nparts ** 3
    if ( regs%nregions == 0  ) then
      regs%nregions = 1
      regs%nparts   = 1
    endif

    ! We add a little "delta" to each bottom and top in order
    ! to avoid border issues.
    do icrd = 1, 3
      c_ori(icrd) = minval( xa(icrd,1:na_u) ) - 0.001_dp
      c_end(icrd) = maxval( xa(icrd,1:na_u) ) + 0.001_dp

      size_reg(icrd) = ( c_end(icrd) - c_ori(icrd) ) / dble( regs%nparts )
    enddo

    nullify( regs%reg_atoms, atom_regs )
    call re_alloc( regs%reg_atoms, 1, regs%nregions, 'regs%reg_atoms',&
                   'partition_geometry' )
    call re_alloc( atom_regs, 1, na_u, 'atom_regs', 'partition_geometry' )
    atom_regs(:)      = 0
    regs%reg_atoms(:) = 0

    do iatom = 1, na_u
      c_ratio(1) = floor( ( xa(1,iatom) - c_ori(1) ) / size_reg(1) ) +1
      c_ratio(2) = floor( ( xa(2,iatom) - c_ori(2) ) / size_reg(2) ) +1
      c_ratio(3) = floor( ( xa(3,iatom) - c_ori(3) ) / size_reg(3) ) +1

      ireg = c_ratio(1) + ( c_ratio(2) -1 ) * regs%nparts &
                        + ( c_ratio(3) -1 ) * regs%nparts ** 2

      atom_regs(iatom)     = ireg
      regs%reg_atoms(ireg) = regs%reg_atoms(ireg) +1
    enddo

    ireg = maxval( regs%reg_atoms(:) )
    nullify( regs%atom_idx_in_reg )
    call re_alloc( regs%atom_idx_in_reg, 1, ireg, 1, regs%nregions, &
                   'regs%atom_idx_in_reg', 'partition_geometry' )

    regs%reg_atoms(:) = 0
    do iatom = 1, na_u
      ireg = atom_regs(iatom)
      regs%reg_atoms(ireg) = regs%reg_atoms(ireg) +1
      regs%atom_idx_in_reg( regs%reg_atoms(ireg), ireg ) = iatom
    enddo
  end subroutine partition_geometry

  subroutine decompose_rrqr( smat, themat, coefs, dec_orthog )
    !! Perfoms the Rank-Revealing QR decomposition.
    use precision, only : dp

    implicit none
    logical , intent(in)    :: dec_orthog
      !! Decompose in the orthogonal-basis space.
    real(dp), intent(out)   :: coefs(:,:)
      !! Resulting eigenvector coefficients after decomposition.
    real(dp), intent(inout) :: smat(:,:)
      !! Overlap matrix segment.
    real(dp), intent(inout) :: themat(:,:)
      !! Density matrix segment.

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
    !! Performs the Eigenvalue Decomposition.
    use precision, only : dp
    implicit none
    logical , intent(in)    :: dec_orthog
      !! Decompose in the orthogonal-basis space.
    real(dp), intent(out)   :: coefs(:,:)
      !! Resulting eigenvector coefficients after decomposition.
    real(dp), intent(inout) :: smat(:,:)
      !! Overlap matrix segment.
    real(dp), intent(inout) :: themat(:,:)
      !! Density matrix segment.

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
    !! Calculates the matrix S^(-1/2) using a Löwdin
    !! decomposition, two convert into a semi-orthonormal basis.
    use precision, only : dp
    implicit none
    real(dp), intent(out)   :: sinv_d(:,:)
      !! The S^(-1/2) matrix.
    real(dp), intent(inout) :: smat_d(:,:)
      !! S matrix on input, S^(1/2) matrix on output.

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

  subroutine bubble_sort( vec, idx )
    !! Sorts array components from max to min according to the
    !! absolute values of each component.
    use precision, only : dp
    implicit none
    integer , intent(out)   :: idx(:)
      !! Sorted array indexes with respect to original indexes.
    real(dp), intent(inout) :: vec(:)
      !! The array to sort. Becomes sorted on output.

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

end module contract_ig

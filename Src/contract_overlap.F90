!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module overlap_cont_m
  !! This module contains routines to calculate both the overlap matrix in the
  !! primitive space, and the overlap matrix and gradients in the contracted
  !! space. The routines are an adaptation of the original overlap() subroutine.
  implicit none

  public :: overlap_contracted
  public :: overlap_primitive
  private

contains
  subroutine overlap_contracted( nua, na, isa, scell, xa, rmaxo, no, no_l,   &
                                 iphorb, lasto, maxnM, numM, listMptr, listM,&
                                 S, gradS )
    !! Calculates the overlap matrix and gradients in the contracted space.
    ! Input:
    !   nua             : Number of atoms in unit cell.
    !   na              : Number of atoms in supercell.
    !   isa(na)         : Species index of each atom.
    !   scell(3,3)      : Supercell vectors SCELL(IXYZ,IVECT).
    !   xa(3,na)        : Atomic positions in cartesian coordinates.
    !   rmaxo           : Maximum cutoff for atomic orbitals.
    !   no              : Number of orbitals in supercell.
    !   no_l            : Number of orbitals in this node.
    !   iphorb(no)      : Orbital index of each orbital in its atom.
    !   lasto(0:na)     : Last orbital index of each atom.
    !   iprimit(npr)    : Index of each primitive orbital in its atom.
    !   lastpr(0:na)    : Last primitive orbital index of each atom.
    !   maxnM           : First dimension of S and listM.
    !   numM(nuotot)    : Number of nonzero elements of each row of the
    !                     overlap matrix.
    !   listMptr(nuotot): Pointer to start of rows (-1) of overlap matrix.
    !   listM(maxnM)    : Column indexes of the nonzero elements of each
    !                     row of the overlap matrix.
    ! Output:
    !   S(maxnM)        : Sparse overlap matrix.
    !   gradS(3,maxnM)  : Gradient of overlap matrix (optional).
    use alloc         , only : re_alloc, de_alloc
    use atmfuncs      , only : rcut, orb_gindex, noprims
    use contract_basis, only : cont_coef
    use fdf           , only : fdf_get
    use m_iodm_old    , only : write_dm
    use m_matio       , only : write_mat
    use m_new_matel   , only : new_matel
    use neighbour     , only : jna=>jan, r2ij, xij, mneighb, &
                               reset_neighbour_arrays
    use parallel      , only : Node, Nodes
    use parallelsubs  , only : GlobalToLocalOrb
    use precision     , only : dp

    implicit none
    integer,  intent(in)  :: na
      !! Number of atoms in supercell.
    integer,  intent(in)  :: nua
      !! Number of atoms in unit cell.
    integer,  intent(in)  :: isa(na)
      !! Species index of each atom.
    real(dp), intent(in)  :: scell(3,3)
      !! Supercell vectors SCELL(IXYZ,IVECT).
    real(dp), intent(in)  :: xa(3,na)
      !! Atomic positions in cartesian coordinates.
    real(dp), intent(in)  :: rmaxo
      !! Maximum cutoff for atomic orbitals.
    integer,  intent(in)  :: no
    !! Number of orbitals in supercell.
    integer,  intent(in)  :: no_l
      !! Number of orbitals in current node.
    integer,  intent(in)  :: iphorb(no)
      !! Index of each contracted orbital in its atom.
    integer,  intent(in)  :: lasto(0:na)
      !! Last contracted orbital index of each atom.
    integer,  intent(in)  :: maxnM
      !! First dimension of S and listM.
    integer,  intent(in)  :: numM(*)
      !! Number of nonzero elements of each row of the overlap matrix.
    integer,  intent(in)  :: listMptr(*)
      !! Pointer to start of rows (-1) of overlap matrix.
    integer,  intent(in)  :: listM(maxnM)
      !! Column indexes of non-zero elements of each row of the overlap matrix.
    real(dp), intent(out) :: S(maxnM)
      !! Sparse overlap matrix in contracted basis.
    real(dp), intent(out), optional :: gradS(3,maxnM)
      !! Overlap gradients.

    external :: timer
    integer  :: ia, io, ioa, is, ig, ipra, npri, iio, ind, nnia, &
                ja, jo, joa, js, jg, jpra, nprj, jn, si_size
    logical  :: has_grad
    real(dp) :: ccoef_i, rij, coef, Sij, grSij(3)
    real(dp), allocatable :: primSi(:,:,:)
    real(dp), pointer     :: Si(:,:) => null()

    call timer( 'overlap_contracted', 1 )

    ! Initialize neighb subroutine
    call mneighb( scell, 2.0_dp*rmaxo, na, xa, 0, 0, nnia )

    ! Allocate local memory. Si stores the Sij terms for a given
    ! orbital i; thus, it is erased every loop over i after copying
    ! the results to S. In case we need the gradient, Si also stores
    ! the corresponding gradient terms (Si(0,:) is overlap, Si(1:3,:)
    ! are the gradients).
    has_grad = present( gradS )

    si_size = 0
    if ( has_grad ) si_size = 3
    call re_alloc( Si, 0, si_size, 1, no, 'Si', 'overlap_contracted' )

    ! Loop over atoms frist, and set neighbours.
    do ia = 1, nua
      is   = isa(ia)
      npri = noprims(is)
      call mneighb( scell, 2.0_dp*rmaxo, na, xa, ia, 0, nnia )

      do io = lasto(ia-1) +1, lasto(ia)
        call GlobalToLocalOrb( io, Node, Nodes, iio )
        if ( iio < 1 ) cycle
        ioa = iphorb(io)

        do jn = 1, nnia
          ja = jna(jn)
          js = isa(ja)
          nprj = noprims(js)
          rij = sqrt( r2ij(jn) )

          ! We first calculate the primitive terms for each atom pair,
          ! then we contract them.
          allocate( primSi(0:si_size, npri, nprj) )
          primSi = 0.0_dp
          do ipra = 1, npri
            ig = orb_gindex(is,ipra)

            do jpra = 1, nprj
              if ( (rcut(is,ipra) + rcut(js,jpra)) < rij ) cycle
              jg = orb_gindex(js,jpra)

              call new_MATEL( 'S', ig, jg, xij(1:3,jn), Sij, grSij )

              primSi(0,ipra,jpra) = Sij
              if ( has_grad ) primSi(1:3,ipra,jpra) = grSij(1:3)
            enddo
          enddo

          ! Here we do the contraction
          do jo = lasto(ja-1) +1, lasto(ja)
            joa = iphorb(jo)

            do ipra = 1, npri
              ccoef_i = cont_coef(ia, ioa, ipra)

              do jpra = 1, nprj
                coef = ccoef_i * cont_coef(ja, joa, jpra)

                Si(0,jo) = Si(0,jo) + primSi(0,ipra,jpra) * coef
                if ( has_grad ) &
                  Si(1:3,jo) = Si(1:3,jo) + primSi(1:3,ipra,jpra) * coef
              enddo
            enddo
          enddo ! Orbs j

          deallocate( primSi )
        enddo ! Atoms j

        do joa = 1, numM(iio)
          ind = listMptr(iio) + joa
          jo  = listM(ind)
          S(ind) = Si(0,jo)

          if ( has_grad ) gradS(:,ind) = Si(1:3,jo)
          Si(:,jo) = 0.0_dp
        enddo
      enddo ! Orbs i
    enddo ! Atoms i

    call reset_neighbour_arrays()
    call de_alloc( Si, 'Si', 'overlap_contracted' )

    if ( fdf_get("Sonly", .false.) ) then
      call write_dm(  maxnM, no_l, 1, numM, listMptr, listM, S, &
                      userfile = "SOLD" )
      call write_mat( maxnM, no_l, 1, numM, listMptr, listM, S, &
                      userfile = "SMAT" )

      call timer( "fastWriteMat", 1 )
      call write_mat( maxnM, no_l, 1, numM, listMptr, listM, S, &
                      userfile="SMATBS", compatible=.false.)
      call timer( "fastWriteMat", 2 )
    endif

    call timer( 'overlap_contracted', 2 ) ! Ends timer
  end subroutine overlap_contracted

  subroutine overlap_primitive( nua, na, isa, scell, xa, rmaxo, npr, iprimit, &
                                lastpr, maxnM, numMp, listMptrp, listMp, S )
    !! Calculates the overlap matrix in the primitive space.
    ! Input:
    !   nua               : Number of atoms in unit cell.
    !   na                : Number of atoms in supercell.
    !   isa(na)           : Species index of each atom.
    !   scell(3,3)        : Supercell vectors SCELL(IXYZ,IVECT).
    !   xa(3,na)          : Atomic positions in cartesian coordinates.
    !   rmaxo             : Maximum cutoff for atomic orbitals.
    !   npr               : Number of primitive orbitals in supercell.
    !   iprimit(npr)      : Index of each primitive orbital in its atom.
    !   lastpr(0:na)      : Last primitive orbital index of each atom.
    !   maxnM             : First dimension of S and listMp.
    !   numMp(nuprtot)    : Number of nonzero elements of each row
    !                       of the primitive overlap matrix.
    !   listMptrp(nuprtot): Pointer to start of rows (-1) of overlap
    !                       matrix in primitive basis.
    !   listMp(prim_maxnM): Column indexes of the nonzero elements
    !                       of each row of the primitive overlap matrix.
    ! Output:
    !   S(maxnM)          : Sparse overlap matrix in primitive basis.
    use alloc       , only : re_alloc, de_alloc
    use atomlist    , only : nopr_l
    use atmfuncs    , only : rcut, orb_gindex
    use fdf         , only : fdf_get
    use m_iodm_old  , only : write_dm
    use m_matio     , only : write_mat
    use m_new_matel , only : new_matel
    use neighbour   , only : jna=>jan, r2ij, xij, mneighb, &
                             reset_neighbour_arrays
    use parallel    , only : Node, Nodes
    use parallelsubs, only : GlobalToLocalPrim
    use precision   , only : dp

    implicit none
    integer,  intent(in)  :: na
      !! Number of atoms in supercell.
    integer,  intent(in)  :: nua
      !! Number of atoms in unit cell.
    integer,  intent(in)  :: isa(na)
      !! Species index of each atom.
    real(dp), intent(in)  :: scell(3,3)
      !! Supercell vectors SCELL(IXYZ,IVECT).
    real(dp), intent(in)  :: xa(3,na)
      !! Atomic positions in cartesian coordinates.
    real(dp), intent(in)  :: rmaxo
      !! Maximum cutoff for atomic orbitals.
    integer,  intent(in)  :: npr
      !! Number of primitive orbitals in supercell.
    integer,  intent(in)  :: iprimit(npr)
      !! Index of each primitive orbital in its atom.
    integer,  intent(in)  :: lastpr(0:na)
      !! Last primitive orbital index of each atom.
    integer,  intent(in)  :: maxnM
      !! First dimension of S and listMp.
    integer,  intent(in)  :: numMp(*)
      !! Number of nonzero elements of each row of the overlap matrix.
    integer,  intent(in)  :: listMptrp(*)
      !! Pointer to start of rows (-1) of overlap matrix.
    integer,  intent(in)  :: listMp(maxnM)
      !! Column indexes of non-zero elements of each row of the overlap matrix.
    real(dp), intent(out) :: S(maxnM)
      !! parse overlap matrix in primitive basis.

    external :: timer
    integer  :: ia, io, ioa, is, ig, iio, ind, nnia, &
                ja, jo, joa, js, jg, jn
    real(dp) :: rij, rci, Sij, grSij(3)
    real(dp), pointer :: Si(:,:) => null()

    call timer( 'overlap_primitive', 1 )

    ! Initialize neighb subroutine
    call mneighb( scell, 2.0_dp*rmaxo, na, xa, 0, 0, nnia )

    ! Allocate local memory. Si stores the Sij terms for a given
    ! orbital i; thus, it is erased every loop over i after copying
    ! the results to S.
    call re_alloc( Si, 0, 0, 1, npr, 'Si', 'overlap_primitive' )

    ! Loop over atoms frist, and set neighbours.
    do ia = 1, nua
      is = isa(ia)
      call mneighb( scell, 2.d0*rmaxo, na, xa, ia, 0, nnia )

      ! We first calculate over primitives.
      do io = lastpr(ia-1) +1, lastpr(ia)
        call GlobalToLocalPrim(io,Node,Nodes,iio)
        if (iio < 1) cycle

        ioa = iprimit(io)
        ig = orb_gindex(is,ioa)
        rci = rcut(is,ioa)

        do jn = 1, nnia
          ja  = jna(jn)
          rij = sqrt( r2ij(jn) )
          js = isa(ja)

          do jo = lastpr(ja-1) +1,lastpr(ja)
            joa = iprimit(jo)
            jg = orb_gindex(js,joa)

            if ( (rci + rcut(js,joa)) < rij ) cycle

            call new_MATEL( 'S', ig, jg, xij(1:3,jn), Sij, grSij )
            Si(0,jo) = Si(0,jo) + Sij
          enddo
        enddo

        do joa = 1, numMp(iio)
          ind    = listMptrp(iio) + joa
          jo     = listMp(ind)
          S(ind) = Si(0,jo)

          Si(:,jo) = 0.0_dp
        enddo
      enddo
    enddo ! Atoms i

    if ( fdf_get( "Sonly", .false. ) ) then
      call write_dm(  maxnM, nopr_l, 1, numMp, listMptrp, listMp, S, &
                      userfile = "SOLD_PR" )
      call write_mat( maxnM, nopr_l, 1, numMp, listMptrp, listMp, S, &
                      userfile = "SMAT_PR" )

      call timer( "fastWriteMat", 1 )
      call write_mat( maxnM, nopr_l, 1, numMp, listMptrp, listMp, S, &
                      userfile = "SMATBS_PR", compatible = .false. )
      call timer( "fastWriteMat", 2 )
    endif

    call reset_neighbour_arrays()
    call de_alloc( Si, 'Si', 'overlap_primitive' )

    call timer( 'overlap_primitive', 2 ) ! Ends timer
  end subroutine overlap_primitive

end module overlap_cont_m

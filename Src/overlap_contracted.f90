!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module m_overlap_cont
  implicit none

  public :: overlap_contracted
  public :: overlap_primitive
  private

CONTAINS

  subroutine overlap_contracted( nua, na, isa, scell, xa, rmaxo, no, iphorb, &
                                 lasto, iprimit, lastpr, maxnM, numM,        &
                                 listMptr, listM, S, gradS )
  ! Computes the overlap matrix under a contraction scheme. Based on overlap().
  !
  ! Input:
  !   integer nua             : Number of atoms in unit cell.
  !   integer na              : Number of atoms in supercell.
  !   integer isa(na)         : Species index of each atom.
  !   real*8  scell(3,3)      : Supercell vectors SCELL(IXYZ,IVECT).
  !   real*8  xa(3,na)        : Atomic positions in cartesian coordinates.
  !   real*8  rmaxo           : Maximum cutoff for atomic orbitals.
  !   integer no              : Number of orbitals in supercell.
  !   integer iphorb(no)      : Orbital index of each orbital in its atom.
  !   integer lasto(0:na)     : Last orbital index of each atom.
  !   integer iprimit(npr)    : Index of each primitive orbital in its atom.
  !   integer lastpr(0:na)    : Last primitive orbital index of each atom.
  !   integer maxnM           : First dimension of S and listM.
  !   integer numM(nuotot)    : Number of nonzero elements of each row of the
  !                             overlap matrix.
  !   integer listMptr(nuotot): Pointer to start of rows (-1) of overlap matrix.
  !   integer listM(maxnM)    : Column indexes of the nonzero elements of each
  !                             row of the overlap matrix.
  ! Output:
  !   real*8  S(maxnM)        : Sparse overlap matrix.
  !   real*8  gradS(3,maxnM)  : Gradient of overlap matrix (optional).
    use precision,     only: dp
    use parallel,      only: Node, Nodes
    use parallelsubs,  only: GlobalToLocalOrb
    use atmfuncs,      only: rcut, orb_gindex
    use neighbour,     only: jna=>jan, r2ij, xij, mneighb, &
                            reset_neighbour_arrays
    use alloc,         only: re_alloc, de_alloc
    use m_new_matel,   only: new_matel
    use m_iodm_old,    only: write_dm
    use m_matio,       only: write_mat
    use atomlist,      only: no_l
    use contract_basis,only: cont_coef
    use fdf

    implicit none
    integer,  intent(in)  :: nua
    integer,  intent(in)  :: na
    integer,  intent(in)  :: isa(na)
    real(dp), intent(in)  :: scell(3,3)
    real(dp), intent(in)  :: xa(3,na)
    real(dp), intent(in)  :: rmaxo
    integer,  intent(in)  :: no
    integer,  intent(in)  :: iphorb(no)
    integer,  intent(in)  :: lasto(0:na)
    integer,  intent(in)  :: iprimit(*)
    integer,  intent(in)  :: lastpr(0:na)
    integer,  intent(in)  :: maxnM
    integer,  intent(in)  :: numM(*)
    integer,  intent(in)  :: listMptr(*)
    integer,  intent(in)  :: listM(maxnM)
    real(dp), intent(out) :: S(maxnM)
    real(dp), intent(out), optional :: gradS(3,maxnM)

    external :: timer
    integer  :: ia, io, ioa, is, ig, ipr, ipra,  iio, ind, nnia, &
                ja, jo, joa, js, jg, jpr, jpra, jn
    logical  :: has_grad
    real(dp) :: rij, rci, rcj, coef, Sij, grSij(3)
    real(dp), pointer :: Si(:,:) => null()

    call timer( 'overlap_contracted', 1 )

    ! Initialize neighb subroutine
    call mneighb( scell, 2.d0*rmaxo, na, xa, 0, 0, nnia )

    ! Allocate local memory
    has_grad = present( gradS )
    if ( has_grad ) then
      call re_alloc( Si, 0, 3, 1, no, 'Si', 'overlap_contracted' )
    else
      call re_alloc( Si, 0, 0, 1, no, 'Si', 'overlap_contracted' )
    endif

    ! Loop over atoms frist, and set neighbours.
    do ia = 1, nua
      is = isa(ia)
      call mneighb( scell, 2.d0*rmaxo, na, xa, ia, 0, nnia )

      do io = lasto(ia-1) +1, lasto(ia)
        call GlobalToLocalOrb( io, Node, Nodes, iio )
        if ( iio < 1 ) cycle
        ioa = iphorb(io)

        do jn = 1, nnia
          ja = jna(jn)
          js = isa(ja)
          rij = sqrt( r2ij(jn) )

          do jo = lasto(ja-1) +1, lasto(ja)
            joa = iphorb(jo)

            do ipr = lastpr(ia-1) +1, lastpr(ia)
              ipra = iprimit(ipr)
              ig = orb_gindex(is,ipra)
              if ( abs(cont_coef(ia, ioa, ipra)) < 1D-10 ) cycle

              do jpr = lastpr(ja-1) +1, lastpr(ja)
                jpra = iprimit(jpr)
                jg = orb_gindex(js,jpra)
                if ( abs(cont_coef(ja, joa, jpra)) < 1D-10 ) cycle
                if ( (rcut(is,ipra) + rcut(js,jpra)) < rij ) cycle

                call new_MATEL( 'S', ig, jg, xij(1:3,jn), Sij, grSij )

                coef = cont_coef(ia, ioa, ipra) * cont_coef(ia, joa, jpra)
                Si(0,jo) = Si(0,jo) + Sij * coef
                if ( has_grad ) Si(1:3,jo) = Si(1:3,jo) + grSij * coef
              enddo
            enddo
          enddo ! Orbs j
        enddo ! Atoms j

        do joa = 1, numM(iio)
          ind = listMptr(iio) + joa
          jo  = listM(ind)
          S(ind) = Si(0,jo)

          if ( has_grad ) gradS(:,ind) = Si(1:3,jo)
          Si(:,jo) = 0.0d0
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
                                lastpr, maxnM, numMp, listMptrp, listMp, S,   &
                                gradS )

  ! Computes the overlap matrix in the primitive basis space.
  !
  ! Input:
  !   integer nua               : Number of atoms in unit cell.
  !   integer na                : Number of atoms in supercell.
  !   integer isa(na)           : Species index of each atom.
  !   real*8  scell(3,3)        : Supercell vectors SCELL(IXYZ,IVECT).
  !   real*8  xa(3,na)          : Atomic positions in cartesian coordinates.
  !   real*8  rmaxo             : Maximum cutoff for atomic orbitals.
  !   integer npr               : Number of primitive orbitals in supercell.
  !   integer iprimit(npr)      : Index of each primitive orbital in its atom.
  !   integer lastpr(0:na)      : Last primitive orbital index of each atom.
  !   integer maxnM             : First dimension of S and listMp.
  !   integer numMp(nuprtot)    : Number of nonzero elements of each row
  !                               of the primitive overlap matrix
  !   integer listMptrp(nuprtot): Pointer to start of rows (-1) of overlap
  !                               matrix in primitive basis
  !   integer listMp(prim_maxnM): Column indexes of the nonzero elements
  !                               of each row of the primitive overlap matrix
  ! Output:
  !   real*8  S(maxnM)           : Sparse overlap matrix in primitive basis
  !   real*8  gradS(3,maxnM)     : Gradient of overlap matrix (optional)
    use precision,     only: dp
    use parallel,      only: Node, Nodes
    use parallelsubs,  only: GlobalToLocalPrim
    use atmfuncs,      only: rcut, orb_gindex
    use neighbour,     only: jna=>jan, r2ij, xij, mneighb, &
                            reset_neighbour_arrays
    use alloc,         only: re_alloc, de_alloc
    use m_new_matel,   only: new_matel
    use m_iodm_old,    only: write_dm
    use m_matio,       only: write_mat
    use atomlist,      only: nopr_l
    use fdf

    implicit none
    integer,  intent(in)  :: na
    integer,  intent(in)  :: nua
    integer,  intent(in)  :: isa(na)
    real(dp), intent(in)  :: scell(3,3)
    real(dp), intent(in)  :: xa(3,na)
    real(dp), intent(in)  :: rmaxo
    integer,  intent(in)  :: npr
    integer,  intent(in)  :: iprimit(npr)
    integer,  intent(in)  :: lastpr(0:na)
    integer,  intent(in)  :: maxnM
    integer,  intent(in)  :: numMp(*)
    integer,  intent(in)  :: listMptrp(*)
    integer,  intent(in)  :: listMp(maxnM)
    real(dp), intent(out) :: S(maxnM)
    real(dp), intent(out), optional :: gradS(3,maxnM)

    external :: timer
    integer  :: ia, io, ioa, is, ig, iio, ind, nnia, &
                ja, jo, joa, js, jg, jn
    logical  :: has_grad
    real(dp) :: rij, rci, coef, Sij, grSij(3)
    real(dp), pointer :: Si(:,:) => null()

    call timer( 'overlap_primitive', 1 )

    ! Initialize neighb subroutine
    call mneighb( scell, 2.d0*rmaxo, na, xa, 0, 0, nnia )

    ! Allocate local memory
    has_grad = present(gradS)
    if ( has_grad ) then
      call re_alloc( Si, 0, 3, 1, npr, 'Si', 'overlap_primitive' )
    else
      call re_alloc( Si, 0, 0, 1, npr, 'Si', 'overlap_primitive' )
    endif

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
            if ( has_grad ) Si(1:3,jo) = Si(1:3,jo) + grSij
          enddo
        enddo

        do joa = 1, numMp(iio)
          ind    = listMptrp(iio) + joa
          jo     = listMp(ind)
          S(ind) = Si(0,jo)

          if ( has_grad ) gradS(:,ind) = Si(1:3,jo)
          Si(:,jo) = 0.0d0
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

end module m_overlap_cont

!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module m_overlap_cont

  use precision,     only: dp
  use parallel,      only: Node, Nodes
  use parallelsubs,  only: GlobalToLocalOrb, GlobalToLocalPrim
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

  public :: overlap_contracted
  private

CONTAINS

  subroutine overlap_contracted(nua, na, no, npr, scell, xa, rmaxo, maxnh, &
                                lasto, iphorb, lastpr, iprimit, isa, numh, &
                                listhptr, listh, S, gradS)

  ! Computes the overlap matrix under a contraction scheme. Based on overlap().
  !
  ! integer nua               : Number of atoms in unit cell
  ! integer na                : Number of atoms in supercell
  ! integer no                : Number of orbitals in supercell
  ! integer npr               : Number of primitive orbitals in supercell
  ! real*8  scell(3,3)        : Supercell vectors SCELL(IXYZ,IVECT)
  ! real*8  xa(3,na)          : Atomic positions in cartesian coordinates
  ! real*8  rmaxo             : Maximum cutoff for atomic orbitals
  ! integer maxnh             : First dimension of S and listh
  ! integer lasto(0:na)       : Last orbital index of each atom
  ! integer iphorb(no)        : Orbital index of each orbital in its atom
  ! integer lastpr(0:na)      : Last primitive orbital index of each atom
  ! integer iprimit(npr)      : Primitive Orb. index of each orbital in its atom
  ! integer isa(na)           : Species index of each atom
  ! integer numh(nuotot)      : Number of nonzero elements of each row
  !                             of the overlap matrix
  ! integer listhptr(nuotot)  : Pointer to start of rows (-1) of overlap
  !                             matrix
  ! integer listh(maxnh)      : Column indexes of the nonzero elements
  !                            of each row of the overlap matrix
  !**************************** OUTPUT *********************************
  ! real*8  S(maxnh)           : Sparse overlap matrix
  ! real*8  gradS(3,maxnh)     : Gradient of overlap matrix (optional)

  integer,  intent(in)  :: maxnh, na, no, nua, npr
  integer,  intent(in)  :: indxua(na), isa(na)
  integer,  intent(in)  :: iphorb(no), lasto(0:na), listh(maxnh), numh(*), &
                           listhptr(*)
  integer,  intent(in)  :: iprimit(npr), lastpr(0:na)
  real(dp), intent(in)  :: scell(3,3), rmaxo, xa(3,na)
  real(dp), intent(out) :: S(maxnh)
  real(dp), intent(out), optional :: gradS(3,maxnh)


  external :: timer
  integer  :: ia, ind, io, ioa, is,  iio, jc, ja, jn, jo, joa, js, nnia, &
              ig, jg, ipr, jpr, ipra, jpra
  logical  :: has_grad
  real(dp) :: grSij(3) , rij, Sij, rci, rcj, coef
  real(dp), pointer :: Si(:,:) => null()

  call timer( 'overlap_contracted', 1 )

  ! Initialize neighb subroutine
  call mneighb( scell, 2.d0*rmaxo, na, xa, 0, 0, nnia )

  ! Allocate local memory
  has_grad = present(gradS)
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
      call GlobalToLocalOrb(io,Node,Nodes,iio)

      if (iio > 0) then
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

              do jpr = lastpr(ja-1) +1, lastpr(ja)
                jpra = iprimit(jpr)
                jg = orb_gindex(js,jpra)

                if ((rcut(is,ipra) + rcut(js,jpra)) > rij) then
                  call new_MATEL( 'S', ig, jg, xij(1:3,jn), Sij, grSij )

                  coef = cont_coef(ia, ioa, ipra) * cont_coef(ia, joa, jpra)
                  Si(0,jo) = Si(0,jo) + Sij * coef
                  if ( has_grad ) &
                          Si(1:3,jo) = Si(1:3,jo) + grSij * coef
                endif
              enddo
            enddo

          enddo ! Orbs j
        enddo ! Atoms j
        do jc = 1, numh(iio)
          ind = listhptr(iio) + jc
          jo  = listh(ind)
          S(ind) = Si(0,jo)

          if ( has_grad ) gradS(:,ind) = Si(1:3,jo)
          Si(:,jo) = 0.0d0
        enddo
      endif

    enddo ! Orbs i
  enddo ! Atoms i

  call reset_neighbour_arrays( )
  call de_alloc( Si, 'Si', 'overlap_contracted' )

  if (fdf_get("Sonly",.false.)) then
    call write_dm(maxnh, no_l, 1, numh, listhptr, listh, S, userfile="SOLD")
    call write_mat(maxnh, no_l, 1, numh, listhptr, listh, S, userfile="SMAT")

    call timer("fastWriteMat",1)
    call write_mat(maxnh, no_l, 1, numh, listhptr, listh, S, userfile="SMATBS",&
                   compatible=.false.)
    call timer("fastWriteMat",2)
  endif

  call timer( 'overlap_contracted', 2 ) ! Ends timer
  end subroutine overlap_contracted


  ! WARNING: In this sub, maxnh, numh, listhptr and listh should refer to the
  ! primitive space.
  subroutine overlap_primitive(nua, na, no, npr, scell, xa, rmaxo, maxnh,   &
                               lastpr, iprimit, isa, numh, listhptr, listh, &
                               S, gradS)

  ! Computes the overlap matrix in the primitive basis space.
  !
  ! integer nua               : Number of atoms in unit cell
  ! integer na                : Number of atoms in supercell
  ! integer no                : Number of orbitals in supercell
  ! integer npr               : Number of primitive orbitals in supercell
  ! real*8  scell(3,3)        : Supercell vectors SCELL(IXYZ,IVECT)
  ! real*8  xa(3,na)          : Atomic positions in cartesian coordinates
  ! real*8  rmaxo             : Maximum cutoff for atomic orbitals
  ! integer prim_maxnh        : First dimension of prim_S and prim_listh
  ! integer lastpr(0:na)      : Last primitive orbital index of each atom
  ! integer iprimit(npr)      : Primitive Orb. index of each orbital in its atom
  ! integer isa(na)           : Species index of each atom
  ! integer numh(nuprtot)     : Number of nonzero elements of each row
  !                             of the primitive overlap matrix
  ! integer listhptr(nuprtot) : Pointer to start of rows (-1) of overlap
  !                             matrix in primitive basis
  ! integer listh(prim_maxnh) : Column indexes of the nonzero elements
  !                             of each row of the primitive overlap matrix
  !**************************** OUTPUT *********************************
  ! real*8  S(maxnh)           : Sparse overlap matrix in primitive basis
  ! real*8  gradS(3,maxnh)     : Gradient of overlap matrix (optional)

  integer,  intent(in)  :: na, no, nua, npr, maxnh

  integer,  intent(in)  :: indxua(na), isa(na)
  integer,  intent(in)  :: iprimit(npr), lastpr(0:na), listh(maxnh), &
                           numh(*), listhptr(*)
  real(dp), intent(in)  :: scell(3,3), rmaxo, xa(3,na)
  real(dp), intent(out) :: S(maxnh)
  real(dp), intent(out), optional :: gradS(3,maxnh)


  external :: timer
  integer  :: ia, ind, io, ioa, is,  iio, jc, ja, jn, jo, joa, js, nnia, &
              ig, jg
  logical  :: has_grad
  real(dp) :: grSij(3) , rij, Sij, rci, coef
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
      if (iio > 0) then
        ioa = iprimit(io)
        ig = orb_gindex(is,ioa)
        rci = rcut(is,ioa)

        do jn = 1, nnia
          ja  = jna(jn)
          rij = sqrt( r2ij(jn) )
          js = isa(ja)

          do jo = lastpr(ja-1) +1,lastpr(ja)
            joa = iprimit(jo)

            ! Use global indexes for new version of matel
            jg = orb_gindex(js,joa)
            if ( (rci + rcut(js,joa)) > rij ) then
              call new_MATEL( 'S', ig, jg, xij(1:3,jn), Sij, grSij )

              Si(0,jo) = Si(0,jo) + Sij
              if ( has_grad ) Si(1:3,jo) = Si(1:3,jo) + grSij
            endif

          enddo
        enddo
        do jc = 1, numh(iio)
          ind = listhptr(iio) + jc
          jo  = listh(ind)
          S(ind) = Si(0,jo)

          if ( has_grad ) gradS(:,ind) = Si(1:3,jo)
          Si(:,jo) = 0.0d0

        enddo
      endif
    enddo

  enddo ! Atoms i

  call reset_neighbour_arrays( )
  call de_alloc( Si, 'Si', 'overlap_primitive' )

  if (fdf_get("Sonly",.false.)) then
    call write_dm(maxnh, npr_l, 1, numh, listhptr, listh, S, userfile="SOLDPRIM")
    call write_mat(maxnh, npr_l, 1, numh, listhptr, listh, S, userfile="SMATPRIM")

    call timer("fastWriteMat",1)
    call write_mat(maxnh, npr_l, 1, numh, listhptr, listh, S, userfile="SMATPRIMBS",&
                   compatible=.false.)
    call timer("fastWriteMat",2)
  endif

  call timer( 'overlap_primitive', 2 ) ! Ends timer
  end subroutine overlap_primitive

end module m_overlap_cont

!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module overfsm_cont_m
  !! This routine calculates overlap contributions to forces and stress
  !! under a contraction scheme. It is adapted from the original overfsm().
  implicit none

  private
  public :: overfsm_contracted
contains

  subroutine overfsm_contracted( na_u, na_s, no_l, no_s, scell, xa, indxua, &
                                 rmaxo, lasto, iphorb, isa, maxnd, numd,    &
                                 listdptr, listd, spin, Escf, fa, stress )
    !! Calculates overlap contributions to forces and stress.
    ! Input:
    !   na_u                : Number of atoms in unit cell.
    !   na_s                : Number of atoms in supercell.
    !   no_l                : Number of orbitals in current node.
    !   no_s                : Number of orbitals in supercell.
    !   scell(3,3)          : Supercell vectors SCELL(IXYZ,IVECT).
    !   xa(3,na_s)          : Atomic positions in cartesian coordinates.
    !   indxua(na_s)        : Index of equivalent atom in unit cell.
    !   rmaxo               : Maximum cutoff for atomic orbitals.
    !   lasto(0:na_s)       : Last orbital index of each atom.
    !   iphorb(no_s)        : Orbital index of each orbital in its atom.
    !   isa(na_s)           : Species index of each atom.
    !   maxnd               : First dimension of Escf and listd.
    !   numd(no_l)          : Number of nonzero elements of each row of Escf.
    !   listdptr(no_l)      : Pointer to start of rows (-1) of Escf.
    !   listd(maxnd)        : Column indexes of the nonzero elements of each
    !                         row of Escf.
    !   spin                : Spin configuration information.
    !   Escf(maxnd,spin%EDM): Energy-Density matrix.
    ! Input / Output:
    !   fa(3,na_u)          : Atomic forces (Orthog. part added to input).
    !   stress(3,3)         : Stress tensor (Orthog. part added to input).
    use alloc         , only : re_alloc, de_alloc
    use atmfuncs      , only : rcut, orb_gindex, nofis, noprims
    use contract_basis, only : cont_coef
    use matel_mod     , only : new_matel
    use neighbour     , only : jna=>jan, r2ij, xij, mneighb, &
                               reset_neighbour_arrays
    use parallel      , only : Node, Nodes
    use parallelsubs  , only : GlobalToLocalOrb
    use precision     , only : dp
    use t_spin        , only : tSpin

    implicit none
    integer    , intent(in)    :: na_u
      !! Number of atoms in unit cell.
    integer    , intent(in)    :: na_s
      !! Number of atoms in supercell.
    integer    , intent(in)    :: no_l
      !! Number of orbitals in current node.
    integer    , intent(in)    :: no_s
      !! Number of orbitals in supercell.
    integer    , intent(in)    :: indxua(na_s)
      !! Index of equivalent atom in unit cell.
    integer    , intent(in)    :: iphorb(no_s)
      !! Orbital index of each orbital in its atom.
    integer    , intent(in)    :: isa(na_s)
      !! Species index of each atom.
    integer    , intent(in)    :: lasto(0:na_s)
      !! Last orbital index of each atom.
    integer    , intent(in)    :: maxnd
      !! First dimension of Escf and listd.
    integer    , intent(in)    :: listd(maxnd)
      !! Column indexes of the nonzero elements of each row of Escf.
    integer    , intent(in)    :: numd(no_l)
      !! Number of nonzero elements of each row of Escf.
    integer    , intent(in)    :: listdptr(no_l)
      !! Pointer to start of rows (-1) of Escf.
    type(tSpin), intent(in)    :: spin
      !! Spin configuration information.
    real(dp)   , intent(in)    :: scell(3,3)
      !! Supercell vectors SCELL(IXYZ,IVECT).
    real(dp)   , intent(in)    :: Escf(maxnd,spin%EDM)
      !! Energy-Density matrix.
    real(dp)   , intent(in)    :: rmaxo
      !! Maximum cutoff for atomic orbitals.
    real(dp)   , intent(in)    :: xa(3,na_s)
      !! Atomic positions in cartesian coordinates.
    real(dp)   , intent(inout) :: fa(3,na_u)
      !! Atomic forces (Orthog. part added to input).
    real(dp)   , intent(inout) :: stress(3,3)
      !! Stress tensor (Orthog. part added to input).

    external :: timer, volcel
    integer  :: ia, io, ioa, is, ix, ig, ipra, npri, ispin, iio, ind, &
                ja, jo, joa, js, jx, jg, jpra, nprj, jn, jua, nnia,   &
                iInter, nInter
    real(dp) :: fij(3), grSij(3), grSij_t(3), rij, Sij, volcel, volume, ccoef

    real(dp), allocatable :: coefs_i(:,:), pgrSij(:,:,:)
    integer , allocatable :: inter_i(:), inter_j(:)
    real(dp), dimension(:), pointer ::  Di => null()

    ! Start timer
    call timer( 'overfsm_contracted', 1 )
    volume = na_u * volcel(scell) / na_s

    ! Initialize neighb subroutine
    call mneighb( scell, 2.d0*rmaxo, na_s, xa, 0, 0, nnia)

    ! Allocate local memory
    call re_alloc( Di, 1, no_s, 'Di', 'overfsm_contracted' )

    Di(1:no_s) = 0.0d0

    do ia = 1, na_u
      is   = isa(ia)
      npri = noprims(is)
      call mneighb( scell, 2.d0*rmaxo, na_s, xa, ia, 0, nnia )

      allocate( coefs_i(nofis(is), npri) )
      do ioa = 1, nofis(is)
        do ipra = 1, npri
          coefs_i(ioa, ipra) = cont_coef( ia, ioa, ipra )
        enddo
      enddo

      do io = lasto(ia-1) +1, lasto(ia)
        ! Is this orbital on this Node?
        call GlobalToLocalOrb(io,Node,Nodes,iio)
        if ( iio < 1 ) cycle

        ! Valid orbital
        ioa = iphorb(io)
        do jg = 1, numd(iio)
          ind = listdptr(iio) + jg
          jo  = listd(ind)
          do ispin = 1, spin%spinor
            Di(jo) = Di(jo) + Escf(ind,ispin)
          enddo
        enddo

        do jn = 1, nnia
          ja   = jna(jn)
          js   = isa(ja)
          jua  = indxua(ja)
          rij  = sqrt( r2ij(jn) )
          nprj = noprims(js)

          ! We first calculate the primitive overlap (and grandient)
          ! terms between atoms ia and ja. We will then contract them
          ! to the contracted orbital basis space.
          allocate( pgrSij(3,npri,nprj) )
          allocate( inter_i(npri*nprj), inter_j(npri*nprj) )
          pgrSij(:,:,:) = 0.0_dp

          ! We separate the primitive Spq terms in a list of "interactions"
          ! this was supposed to make things more efficient in the case
          ! when terms with negligible coefficient Cip, but now it
          ! provides no such speed boost.
          nInter = 0
          do ipra = 1, npri
            do jpra = 1, nprj
              if ( (rcut(is,ipra) + rcut(js,jpra)) < rij ) cycle
              nInter = nInter +1
              inter_i(nInter) = ipra
              inter_j(nInter) = jpra

              ig = orb_gindex(is, ipra)
              jg = orb_gindex(js, jpra)

              call new_MATEL( 'S', ig, jg, xij(1:3,jn), Sij, grSij_t )
              pgrSij(1:3,ipra,jpra) = grSij_t(1:3)
            enddo
          enddo

          ! Now we do the contraction as
          ! Sij = sum(p,q) Cip * Cjq * Spq
          ! Then we use those terms to calculate forces and stress.
          do jo = lasto(ja-1) +1, lasto(ja)
            joa = iphorb(jo)

            grSij(1:3) = 0.0_dp
            do iInter = 1, nInter
              ipra = inter_i(iInter)
              jpra = inter_j(iInter)

              ccoef = cont_coef( ja, joa, jpra )
              ccoef = ccoef * coefs_i( ioa, ipra )

              grSij(1) = grSij(1) + ccoef * pgrSij(1,ipra,jpra)
              grSij(2) = grSij(2) + ccoef * pgrSij(2,ipra,jpra)
              grSij(3) = grSij(3) + ccoef * pgrSij(3,ipra,jpra)
            enddo ! primitive i-j interactions

            do ix = 1,3
              fij(ix) = - Di(jo) * grSij(ix)
              fa(ix,ia)  = fa(ix,ia)  + fij(ix)
              fa(ix,jua) = fa(ix,jua) - fij(ix)
              do jx = 1,3
                stress(jx,ix) = stress(jx,ix) + xij(jx,jn) * fij(ix) / volume
              enddo
            enddo
          enddo ! jo

          deallocate( pgrSij, inter_i, inter_j)
        enddo ! jn

        ! Reset arrays for next orbital interaction
        do jg = 1, numd(iio)
          jo = listd(listdptr(iio)+jg)
          Di(jo) = 0._dp
        enddo
      enddo ! io

      deallocate( coefs_i )
    enddo ! ia

    ! Deallocate local memory
    call reset_neighbour_arrays( )
    call de_alloc( Di, 'Di', 'overfsm_contracted' )

    ! Finish timer
    call timer( 'overfsm_contracted', 2 )

  end subroutine overfsm_contracted

end module overfsm_cont_m





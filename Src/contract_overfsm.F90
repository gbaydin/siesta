!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module m_overfsm_cont
  implicit none

  private
  public :: overfsm_contracted
contains

  subroutine overfsm_contracted( na_u, na_s, no_l, no_s, scell, xa, indxua, &
                                 rmaxo, lasto, iphorb, lastpr, iprimit, isa,&
                                 maxnd, numd, listdptr, listd, spin, Escf,  &
                                 fa, stress )
    ! *********************************************************************
    ! Overlap matrix and orthonormalization contribution to forces and stress.
    ! Energies in Ry. Lengths in Bohr.
    ! Copied from overfsm.
    ! **************************** INPUT **********************************
    ! integer na_u             : Number of atoms in unit cell
    ! integer na_s             : Number of atoms in supercell
    ! integer no_l             : Number of orbitals in unit-cell (local)
    ! integer no_s             : Number of orbitals in supercell
    ! real*8  scell(3,3)       : Supercell vectors SCELL(IXYZ,IVECT)
    ! real*8  xa(3,na_s)       : Atomic positions in cartesian coordinates
    ! integer indxua(na_s)     : Index of equivalent atom in unit cell
    ! real*8  rmaxo            : Maximum cutoff for atomic orbitals
    ! integer maxnd            : First dimension of Escf and listd
    ! integer lasto(0:na_s)    : Last orbital index of each atom
    ! integer iphorb(no_s)     : Orbital index of each orbital in its atom
    ! integer isa(na_s)        : Species index of each atom
    ! integer numd(no_l)       : Number of nonzero elements of each row
    !                            of Escf
    ! integer listdptr(no_l)   : Pointer to start of rows (-1) of Escf
    ! integer listd(maxnd)     : Column indexes of the nonzero elements
    !                            of each row of Escf
    ! type(tSpin) spin         : Spin configuration
    ! integer Escf(maxnd,spin%EDM): Energy-Density matrix
    ! ********************** INPUT and OUTPUT *****************************
    ! real*8  fa(3,na_u)       : Atomic forces (Orthog. part added to input)
    ! real*8  stress(3,3)      : Stress tensor (Orthog. part added to input)
    ! *********************************************************************
    use alloc         , only : re_alloc, de_alloc
    use atmfuncs      , only : rcut, orb_gindex, nofis, noprims
    use contract_basis, only : cont_coef, coef_tol
    use m_new_matel   , only : new_matel
    use neighbour     , only : jna=>jan, r2ij, xij, mneighb, &
                               reset_neighbour_arrays
    use parallel      , only : Node, Nodes
    use parallelsubs  , only : GlobalToLocalOrb
    use precision     , only : dp
    use t_spin        , only : tSpin

    implicit none
    integer    , intent(in)    :: na_u
    integer    , intent(in)    :: na_s
    integer    , intent(in)    :: no_l
    integer    , intent(in)    :: no_s
    integer    , intent(in)    :: indxua(na_s)
    integer    , intent(in)    :: iphorb(no_s)
    integer    , intent(in)    :: isa(na_s)
    integer    , intent(in)    :: lasto(0:na_s)
    integer    , intent(in)    :: lastpr(0:na_s)
    integer    , intent(in)    :: iprimit(:)
    integer    , intent(in)    :: maxnd
    integer    , intent(in)    :: listd(maxnd)
    integer    , intent(in)    :: numd(no_l)
    integer    , intent(in)    :: listdptr(no_l)
    type(tSpin), intent(in)    :: spin
    real(dp)   , intent(in)    :: scell(3,3)
    real(dp)   , intent(in)    :: Escf(maxnd,spin%EDM)
    real(dp)   , intent(in)    :: rmaxo
    real(dp)   , intent(in)    :: xa(3,na_s)
    real(dp)   , intent(inout) :: fa(3,na_u)
    real(dp)   , intent(inout) :: stress(3,3)

    external :: timer, volcel
    integer  :: ia, io, ioa, is, ix, ig, ipr, ipra, npri, nci, ispin, iio, &
                ja, jo, joa, js, jx, jg, jpr, jpra, nprj, jn, jua, nnia,   &
                ind, iInter, nInter
    real(dp) :: fij(3), grSij(3), grSij_t(3), rij, Sij, volcel, volume, ccoef

    real(dp), allocatable :: coefs_i(:,:), pgrSij(:,:,:)
    integer , allocatable :: listc_i(:), inter_i(:), inter_j(:)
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
      allocate( listc_i(npri) )

      do io = lasto(ia-1) +1, lasto(ia)
        ! Is this orbital on this Node?
        call GlobalToLocalOrb(io,Node,Nodes,iio)
        if ( iio < 1 ) cycle

        ! Valid orbital
        ioa = iphorb(io)
        nci = 0
        do ipra = 1, npri
          if ( abs(coefs_i(ioa, ipra)) > coef_tol ) then
            nci = nci +1
            listc_i(nci) = ipra
          endif
        enddo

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

          allocate( pgrSij(3,npri,nprj) )
          allocate( inter_i(nci*nprj), inter_j(nci*nprj) )
          pgrSij(:,:,:) = 0.0_dp

          nInter = 0
          do ipr = 1, nci
            ipra = listc_i(ipr)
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

          do jo = lasto(ja-1) +1, lasto(ja)
            joa = iphorb(jo)

            grSij(1:3) = 0.0_dp
            do iInter = 1, nInter
              ipra = inter_i(iInter)
              jpra = inter_j(iInter)

              ccoef = cont_coef( ja, joa, jpra )
              if ( abs(ccoef) < coef_tol ) cycle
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

      deallocate( coefs_i, listc_i )
    enddo ! ia

    ! Deallocate local memory
    call reset_neighbour_arrays( )
    call de_alloc( Di, 'Di', 'overfsm_contracted' )

    ! Finish timer
    call timer( 'overfsm_contracted', 2 )

  end subroutine overfsm_contracted

end module m_overfsm_cont





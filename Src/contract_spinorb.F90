! ---
! Copyright (C) 1996-2016       The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt .
! See Docs/Contributors.txt for a list of contributors.
! ---

module contract_SO
  !! Contract Spin-Orbit.
  !!
  !! This module contains an adaptation of spinorb for the contracted scheme.
  !! "spinorb_prim" calculates the Hamiltonian terms in the primitive space,
  !! so that they can be later added to the contracted Hamiltonian via
  !! the "contract_matrix" subroutine.
  !! getESO takes care of the spin-orbit energy calculation in the case of
  !! atomic contractions.

  implicit none
  public :: spinorb_prim
  public :: spinorb_getESO

contains
  subroutine spinorb_getESO( no_u, no_l, iaorb, indxuo, maxnh, numh, &
                             listhptr, listh, Dscf, H_on, Eso )
    !! Spin-orbit contributions to matrix elements, calculated in the
    !! primitive space. Adapted from spinorbit.F, spinorb().
    ! Input:
    !   no_u           : Number of orbitals in unit cell.
    !   no_l           : Number of orbitals in current node.
    !   maxnh          : First dimension of H and listh (and D).
    !   iaorb(no_u)    : Atom to which each orbital belongs.
    !   indxuo(*)      : Index of equivalent unit-cell orbital.
    !   numh(no_l)     : Number of nonzero elements of each row
    !                    of the hamiltonian matrix.
    !   listhptr(no_l) : Pointer to the start of rows (-1) of
    !                    the hamiltonian matrix.
    !   listh(maxnh)   : Column indexes of the nonzero elements
    !                    of each row of the hamiltonian matrix.
    !   Dscf(maxnh,8)  : Density matrix.
    !   H_on(maxnh,3:8): Spin-Orbit H matrix elements.
    ! Input / Output:
    !   Eso            : Spin-orbit energy.
    use m_mpi_utils , only : globalize_sum
    use parallel    , only : node, nodes
    use parallelsubs, only : LocalToGlobalOrb
    use precision   , only : dp

    implicit none
    integer , intent(in)    :: no_u
      !! Number of orbitals in unit cell.
    integer , intent(in)    :: no_l
      !! Number of orbitals in current node.
    integer , intent(in)    :: maxnh
      !! First dimension of H and listh (and D).
    integer , intent(in)    :: iaorb(no_u)
      !! Atom to which each orbital belongs.
    integer , intent(in)    :: listh(maxnh)
      !! Column indexes of the nonzero elements of each row of
      !! the Hamiltonian matrix.
    integer , intent(in)    :: numh(no_l)
      !! Number of nonzero elements of each row of the Hamiltonian matrix.
    integer , intent(in)    :: listhptr(no_l)
      !! Pointer to the start of rows (-1) of the Hamiltonian matrix.
    integer , intent(in)    :: indxuo(:)
      !! Index of equivalent unit-cell orbital.
    real(dp), intent(in)    :: Dscf(maxnh,8)
      !! Density matrix.
    real(dp), intent(in)    :: H_on(maxnh,3:8)
      !! Spin-Orbit H matrix elements.
    real(dp), intent(inout) :: Eso
      !! Spin-orbit energy.

    integer  :: ia, ja, mInd, jc, io_l, io_u, jo_s, jo_u
    real(dp) :: buffer

    call timer( 'spinorb', 1 )
    ! On-site approximation: Only matrix elements between orbitals on the same
    ! atom are considered. Of these, we perform the calculation only on those
    ! with the same l but different m. As a result, Hso will be VERY sparse.

    Eso = 0.0_dp
    do io_l = 1, no_l
      call LocalToGlobalOrb( io_l, Node, Nodes, io_u )
      ia  = iaorb(io_u)

      do jc = 1, numh(io_l)
        mInd = listhptr(io_l) + jc
        jo_s = listh(mInd)

        ! Not in the unit cell
        jo_u = indxuo(jo_s)
        if ( jo_s /= jo_u ) cycle

        ! Not in the same atom
        ja = iaorb(jo_u)
        if ( ja /= ia ) cycle

        Eso = Eso + H_on(mInd,3) * (-Dscf(mInd,3) + Dscf(mInd,7)) + &
                    H_on(mInd,4) * (-Dscf(mInd,4) + Dscf(mInd,8)) + &
                    H_on(mInd,5) * (-Dscf(mInd,5) + Dscf(mInd,6))
      enddo
    enddo

    ! Globalzie Eso
    call globalize_sum( Eso, buffer )
    Eso = buffer

    call timer( 'spinorb', 2 )
  end subroutine spinorb_getESO

  subroutine spinorb_prim( nopru, noprl, iaprim, iprimit, isa, indxupr, &
                           maxnMp, numMp, listMptrp, listMp, H_on )
    !! Spin-orbit contributions to matrix elements, calculated in the
    !! primitive space. Adapted from spinorbit.F, spinorb().
    ! Input:
    !   nopru           : Number of primitives in unit cell.
    !   noprl           : Number of primitives in current node.
    !   maxnMp          : First dimension of H and listMp.
    !   iprimit(nopru)  : Primitive index of each primitive in its atom.
    !   iaprim(nopru)   : Atom to which each primitive belongs.
    !   indxupr(*)      : Index of equivalent unit-cell primitive-
    !   isa(*)          : Species index of each atom.
    !   numMp(noprl)    : Number of nonzero elements of each row
    !                     of the hamiltonian matrix.
    !   listMptrp(noprl): Pointer to the start of rows (-1) of
    !                     the hamiltonian matrix.
    !   listMp(maxnMp)  : Column indexes of the nonzero elements
    !                     of each row of the hamiltonian matrix.
    ! Input / Output:
    !   H_on(maxnMp,3:8): Spin-Orbit H matrix elements.
    use atmfuncs    , only : lofio, mofio
    use parallel    , only : node, nodes
    use parallelsubs, only : LocalToGlobalPrim
    use precision   , only : dp
    use spinorbit   , only : vso_setup, init_vso, int_so_ang, int_so_rad

    implicit none
    integer , intent(in)    :: nopru
      !! Number of primitives in unit cell.
    integer , intent(in)    :: noprl
      !! Number of primitives in current node.
    integer , intent(in)    :: maxnMp
      !! First dimension of H and listMp.
    integer , intent(in)    :: iprimit(nopru)
      !! Primitive index of each primitive in its atom.
    integer , intent(in)    :: iaprim(nopru)
      !! Atom to which each primitive belongs.
    integer , intent(in)    :: listMp(maxnMp)
      !! Column indexes of the nonzero elements of each row of the
      !! Hamiltonian matrix.
    integer , intent(in)    :: numMp(noprl)
      !! Number of nonzero elements of each row of the Hamiltonian matrix.
    integer , intent(in)    :: listMptrp(noprl)
      !! Pointer to the start of rows (-1) of the Hamiltonian matrix.
    integer , intent(in)    :: indxupr(:)
      !! Index of equivalent unit-cell primitive.
    integer , intent(in)    :: isa(:)
      !! Species index of each atom.
    real(dp), intent(inout) :: H_on(maxnMp,3:8)
      !! Spin-Orbit H matrix elements.

    integer  :: ia, ioa, li, mi, io_u, io_l, is, mInd, &
                ja, joa, lj, mj, jo_u, jo_s, jc
    real(dp) :: int_rad, int_ang(1:3), Hso_ji(3)

    if ( .not. vso_setup ) then
      call init_vso()
      vso_setup = .true.
    endif
    call timer( 'spinorb', 1 )

    ! On-site approximation: Only matrix elements between orbitals on the same
    ! atom are considered. Of these, we perform the calculation only on those
    ! with the same l but different m. As a result, Hso will be VERY sparse.
    do io_l = 1, noprl
      call LocalToGlobalPrim( io_l, Node, Nodes, io_u )
      ia  = iaprim(io_u)
      ioa = iprimit(io_u)
      is  = isa(ia)
      li  = lofio(is,ioa)

      ! No contribution from l=0 orbs
      if ( li == 0 ) cycle
      mi = mofio(is,ioa)

      do jc = 1, numMp(io_l)
        mInd = listMptrp(io_l) + jc
        jo_s = listMp(mInd)

        ! Not in the unit cell
        jo_u = indxupr(jo_s)
        if ( jo_s /= jo_u ) cycle

        ! Not in the same atom
        ja = iaprim(jo_u)
        if ( ja /= ia ) cycle

        ! Different l
        joa = iprimit(jo_u)
        lj  = lofio(is,joa)
        if ( li /= lj ) cycle

        ! Same m
        mj = mofio(is,joa)
        if ( mi == mj ) cycle

        call int_so_rad( is, li, joa, ioa, int_rad )
        call int_so_ang( li, mj, mi, int_ang(:) )
        Hso_ji(:) = int_rad * int_ang(:)

        H_on(mInd,3) = H_on(mInd,3) + Hso_ji(2)
        H_on(mInd,4) = H_on(mInd,4) + Hso_ji(3)
        H_on(mInd,5) = H_on(mInd,5) + Hso_ji(1)
        H_on(mInd,6) = H_on(mInd,6) - Hso_ji(1)
        H_on(mInd,7) = H_on(mInd,7) - Hso_ji(2)
        H_on(mInd,8) = H_on(mInd,8) - Hso_ji(3)
      enddo
    enddo

    call timer( 'spinorb', 2 )
  end subroutine spinorb_prim
end module contract_SO

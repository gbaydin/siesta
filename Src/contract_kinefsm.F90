!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module m_kinefsm_primit
  ! This module contains the subroutines needed to calculate both the
  ! primitive and contracted basis contributions to the kinetic energy matrix.
  public :: kinefsm_contracted
  public :: kinefsm_primitive

CONTAINS
  subroutine kinefsm_contracted( nua, na, no, scell, xa, indxua, rmaxo, maxnh,&
                                 maxnd, lasto, iphorb, lastpr, iprimit, isa,  &
                                 numd, listdptr, listd, numh, listhptr, listh,&
                                 nspin, Dscf, Ekin, fa, stress, H,            &
                                 matrix_elements_only )
  ! Kinetic contribution to energy, forces, stress and matrix elements.
  ! Energies in Ry. Lengths in Bohr. Copied and adapted from kinefsm.
  !
  ! Input:
  !   integer nua              : Number of atoms in unit cell.
  !   integer na               : Number of atoms in supercell.
  !   integer no               : Number of orbitals in supercell.
  !   real*8  scell(3,3)       : Supercell vectors SCELL(IXYZ,IVECT).
  !   real*8  xa(3,na)         : Atomic positions in cartesian coordinates.
  !   integer indxua(na)       : Index of equivalent atom in unit cell.
  !   real*8  rmaxo            : Maximum cutoff for atomic orbitals.
  !   integer maxnh            : First dimension of H and listh.
  !   integer maxnd            : First dimension of Dscf and listd.
  !   integer lasto(0:na)      : Last orbital index of each atom.
  !   integer iphorb(no)       : Index of each orbital in its atom.
  !   integer lastpr(0:na)     : Last primitive index of each atom.
  !   integer iprimit(npr)     : Index of each primitive orbital in its atom.
  !   integer isa(na)          : Species index of each atom.
  !   integer numd(nuo)        : Number of nonzero elements of each row of the
  !                              density matrix.
  !   integer listdptr(nuo)    : Pointer to the start of rows (-1) of the
  !                              density matrix.
  !   integer listd(maxnh)     : Column indexes of the nonzero elements
  !                              of each row of the density matrix.
  !   integer numh(nuo)        : Number of nonzero elements of each row
  !                              of the hamiltonian matrix.
  !   integer listhptr(nuo)    : Pointer to the start of rows (-1) of
  !                              the hamiltonian matrix.
  !   integer listh(maxnh)     : Column indexes of the nonzero elements
  !                              of each row of the hamiltonian matrix.
  !   integer nspin            : Number of spin components of Dscf and H
  !                              If computing only matrix elements, it
  !                              can be set to 1.
  !   real*8 Dscf(maxnd,nspin) : Density matrix. Not used if computing
  !                              only matrix elements.
  !   logical matrix_elements_only: Only calculate matrix elements.
  !
  ! Output:
  !   real*8 Ekin              : Kinetic energy in unit cell
  !
  ! Input/Output:
  !   real*8 fa(3,nua)         : Atomic forces (Kinetic part added to input).
  !   real*8 stress(3,3)       : Stress tensor (Kinetic part added to input).
  !   real*8 H(maxnh,nspin)    : Hamiltonian (Kinetic part added to input).
    use alloc         , only : re_alloc, de_alloc
    use atmfuncs      , only : rcut, orb_gindex, nofis, noprims
    use contract_basis, only : cont_coef, coef_tol
    use m_new_matel   , only : new_matel
    use neighbour     , only : jna=>jan, r2ij, xij, mneighb, &
                               reset_neighbour_arrays
    use precision     , only : dp
    use parallel      , only : Node, Nodes
    use parallelsubs  , only : GlobalToLocalOrb

    implicit none
    integer , intent(in)    :: nua
    integer , intent(in)    :: na
    integer , intent(in)    :: no
    real(dp), intent(in)    :: scell(3,3)
    real(dp), intent(in)    :: xa(3,na)
    integer , intent(in)    :: indxua(na)
    real(dp), intent(in)    :: rmaxo
    integer , intent(in)    :: isa(na)
    integer , intent(in)    :: lasto(0:na)
    integer , intent(in)    :: iphorb(no)
    integer , intent(in)    :: lastpr(0:na)
    integer , intent(in)    :: iprimit(*)
    integer , intent(in)    :: maxnd
    integer , intent(in)    :: numd(*)
    integer , intent(in)    :: listdptr(*)
    integer , intent(in)    :: listd(maxnd)
    integer , intent(in)    :: maxnh
    integer , intent(in)    :: numh(*)
    integer , intent(in)    :: listhptr(*)
    integer , intent(in)    :: listh(maxnh)
    integer , intent(in)    :: nspin
    real(dp), intent(in)    :: Dscf(maxnd,nspin)
    logical , intent(in)    :: matrix_elements_only
    real(dp), intent(out)   :: Ekin
    real(dp), intent(inout) :: fa(3,nua)
    real(dp), intent(inout) :: H(maxnh,nspin)
    real(dp), intent(inout) :: stress(3,3)

    external :: volcel, timer
    integer  :: ia, io, ioa, ipr, ipra, is, ix, ig, iio, ind, ispin, nnia, &
                ja, jo, joa, jpr, jpra, js, jx, jg, jua, j, jn, nci, ncj,  &
                npri, nprj, iInter, nInter
    logical  :: skip_atom
    real(dp) :: rij, volcel, volume, ccoef, Tij, fij(3), grTij(3), &
                grT_t(3), Tij_t
    integer, allocatable  :: listc_i(:), inter_i(:), inter_j(:)
    real(dp), allocatable :: coefs_i(:,:), pTij(:,:), pgrTij(:,:,:)
    real(dp), pointer     :: Di(:), Ti(:)

    call timer( 'kinefsm_contracted', 1 )

    allocate( listc_i(200) )

    if ( .not. matrix_elements_only ) then
      nullify( Di )
      call re_alloc( Di, 1, no, 'Di', 'kinefsm_contracted' )
      Di(1:no) = 0.0_dp
    endif

    nullify( Ti )
    call re_alloc( Ti, 1, no, 'Ti', 'kinefsm_contracted' )
    Ti(1:no) = 0.0_dp

    volume = nua * volcel(scell) / na
    call mneighb( scell, 2.0d0*rmaxo, na, xa, 0, 0, nnia )
    Ekin = 0.0_dp

    do ia = 1,nua
      is = isa(ia)
      call mneighb( scell, 2.0d0*rmaxo, na, xa, ia, 0, nnia )

      skip_atom = .true.
      do io = lasto(ia-1)+1, lasto(ia)
        call GlobalToLocalOrb( io, Node, Nodes, iio )
        if ( iio > 0 ) then
          skip_atom = .false.
          exit
        endif
      enddo
      if ( skip_atom ) cycle
      npri = noprims(is)

      allocate( coefs_i(nofis(is), npri) )
      do ioa = 1, nofis(is)
        do ipra = 1, npri
          coefs_i(ioa, ipra) = cont_coef( ia, ioa, ipra )
        enddo
      enddo

      do io = lasto(ia-1)+1, lasto(ia)
        call GlobalToLocalOrb( io, Node, Nodes, iio )
        if ( iio < 1 ) cycle  ! Local orbital
        ioa = iphorb(io)

        nci = 0
        do ipra = 1, npri
          if ( abs(coefs_i(ioa, ipra)) > coef_tol ) then
            nci = nci +1
            listc_i(nci) = ipra
          endif
        enddo

        if ( .not. matrix_elements_only ) then
          do j = 1, numd(iio)
            ind = listdptr(iio) + j
            jo = listd(ind)
            do ispin = 1, nspin
                Di(jo) = Di(jo) + Dscf(ind,ispin)
            enddo
          enddo
        endif

        do jn = 1, nnia
          ja  = jna(jn)
          jua = indxua(ja)
          js  = isa(ja)
          rij = sqrt( r2ij(jn) )
          nprj = noprims(js)

          allocate( pTij(npri,nprj), pgrTij(3,npri,nprj) )
          pTij(:,:)     = 0.0_dp
          pgrTij(:,:,:) = 0.0_dp

          allocate( inter_i(nci*nprj), inter_j(nci*nprj) )

          nInter = 0
          do ipr = 1 , nci
            ipra = listc_i(ipr)
            do jpra = 1, nprj
              if ( (rcut(is,ipra) + rcut(js,jpra)) < rij ) cycle
              nInter = nInter +1
              inter_i(nInter) = ipra
              inter_j(nInter) = jpra

              ig = orb_gindex(is, ipra)
              jg = orb_gindex(js, jpra)

              call new_MATEL( 'T', ig, jg, xij(1:3,jn), Tij_t, grT_t )
              pTij(ipra,jpra)       = Tij_t
              pgrTij(1:3,ipra,jpra) = grT_t(1:3)
            enddo
          enddo

          do jo = lasto(ja-1)+1, lasto(ja)
            joa = iphorb(jo)

            grTij = 0.0_dp
            Tij   = 0.0_dp
            do iInter = 1, nInter
              ipra = inter_i(iInter)
              jpra = inter_j(iInter)

              ccoef = cont_coef( ja, joa, jpra ) ! coefs_j( joa, jpra )
              if ( abs(ccoef) < coef_tol ) cycle

              ccoef = ccoef * coefs_i( ioa, ipra )

              Tij      = Tij      + ccoef * pTij(ipra,jpra)
              grTij(1) = grTij(1) + ccoef * pgrTij(1,ipra,jpra)
              grTij(2) = grTij(2) + ccoef * pgrTij(2,ipra,jpra)
              grTij(3) = grTij(3) + ccoef * pgrTij(3,ipra,jpra)
            enddo ! primitive i-j interactions
            Ti(jo) = Ti(jo) + Tij

            if ( matrix_elements_only ) cycle
            Ekin = Ekin + Di(jo) * Tij
            do ix = 1,3
              fij(ix)    = Di(jo) * grTij(ix)
              fa(ix,ia)  = fa(ix,ia)  + fij(ix)
              fa(ix,jua) = fa(ix,jua) - fij(ix)

              do jx = 1,3
                stress(jx,ix) = stress(jx,ix) &
                              + xij(jx,jn) * fij(ix) / volume
              enddo
            enddo
          enddo ! orbitals j

          deallocate( pTij, pgrTij, inter_i, inter_j )
        enddo ! atoms j

        if ( .not. matrix_elements_only ) then
          do j = 1, numd(iio)
            jo = listd(listdptr(iio)+j)
            Di(jo) = 0.0_dp
          enddo
        endif

        do j = 1, numh(iio)
          ind = listhptr(iio)+j
          jo  = listh(ind)

          do ispin = 1,nspin
            H(ind,ispin) = H(ind,ispin) + Ti(jo)
          enddo
          Ti(jo) = 0.0_dp
        enddo

      enddo !io
      deallocate( coefs_i )
    enddo ! ia

    call reset_neighbour_arrays( )
    call de_alloc( Ti, 'Ti', 'kinefsm_contracted' )
    if ( .not. matrix_elements_only ) &
      call de_alloc( Di, 'Di', 'kinefsm_contracted' )

    call timer( 'kinefsm_contracted', 2 )
  end subroutine kinefsm_contracted

  subroutine kinefsm_primitive( nua, na, npr, scell, xa, rmaxo, maxnh, lastpr,&
                                iprimit, isa, numh, listhptr, listh, H )
  ! Kinetic contribution to matrix elements in the primitive basis.
  ! Copied and adapted from kinefsm.
  !
  ! Input:
  !   integer nua           : Number of atoms in unit cell.
  !   integer na            : Number of atoms in supercell.
  !   integer npr           : Number of orbitals in supercell.
  !   real*8  scell(3,3)    : Supercell vectors SCELL(IXYZ,IVECT).
  !   real*8  xa(3,na)      : Atomic positions in cartesian coordinates.
  !   real*8  rmaxo         : Maximum cutoff for atomic orbitals.
  !   integer maxnh         : First dimension of H and listh.
  !   integer lastpr(0:na)  : Last primitive index of each atom.
  !   integer iprimit(npr)  : Index of each primitive orbital in its atom.
  !   integer isa(na)       : Species index of each atom.
  !   integer numh(nupr)    : Number of nonzero elements of each row of the
  !                           Hamiltonian matrix.
  !   integer listhptr(nupr): Pointer to the start of rows (-1) of the
  !                           Hamiltonian matrix.
  !   integer listh(maxnh)  : Column indexes of the nonzero elements of each
  !                           row of the hamiltonian matrix.
  ! Input/Output:
  !   real*8 H(maxnh,1)    : Hamiltonian (Kinetic part added to input)
    use alloc         , only : re_alloc, de_alloc
    use atmfuncs      , only : rcut, orb_gindex
    use m_new_matel   , only : new_matel
    use neighbour     , only : jna=>jan, r2ij, xij, mneighb, &
                               reset_neighbour_arrays
    use precision     , only : dp
    use parallel      , only : Node, Nodes
    use parallelsubs  , only : GlobalToLocalPrim

    implicit none
    integer , intent(in)    :: nua
    integer , intent(in)    :: na
    integer , intent(in)    :: npr
    real(dp), intent(in)    :: scell(3,3)
    real(dp), intent(in)    :: xa(3,na)
    real(dp), intent(in)    :: rmaxo
    integer , intent(in)    :: lastpr(0:na)
    integer , intent(in)    :: iprimit(:)
    integer , intent(in)    :: isa(na)
    integer , intent(in)    :: maxnh
    integer , intent(in)    :: numh(*)
    integer , intent(in)    :: listhptr(*)
    integer , intent(in)    :: listh(maxnh)
    real(dp), intent(inout) :: H(maxnh,1)

    integer  :: ia, ipr, ipra, is, ig, ind, iio, nnia, &
                ja, jpr, jpra, js, jg, jn
    real(dp) :: rij, Tij, grTij(3)
    real(dp), dimension(:), pointer :: Ti
    external :: timer

    call timer( 'kinefsm_primitive', 1 )

    nullify( Ti )
    call re_alloc( Ti, 1, npr, 'Ti', 'kinefsm_primitive' )
    Ti(1:npr) = 0.0_dp

    call mneighb( scell, 2.0d0*rmaxo, na, xa, 0, 0, nnia )

    do ia = 1, nua
      is = isa(ia)
      call mneighb( scell, 2.0d0*rmaxo, na, xa, ia, 0, nnia )

      do ipr = lastpr(ia-1)+1, lastpr(ia)
        call GlobalToLocalPrim( ipr, Node, Nodes, iio )
        if ( iio < 1 ) cycle ! Local orbital
        ipra = iprimit(ipr)
        ig   = orb_gindex(is, ipra)

        do jn = 1, nnia
          ja  = jna(jn)
          js  = isa(ja)
          rij = sqrt( r2ij(jn) )

          do jpr = lastpr(ja-1)+1, lastpr(ja)
            jpra = iprimit(jpr)
            jg   = orb_gindex(js,jpra)
            if (rcut(is,ipra) + rcut(js,jpra) < rij) cycle

            call new_MATEL( 'T', ig, jg, xij(1:3,jn), Tij, grTij )
            Ti(jpr) = Ti(jpr) + Tij
          enddo
        enddo

        do jn = 1,numh(iio)
          ind = listhptr(iio) + jn
          jpr = listh(ind)

          H(ind,1) = H(ind,1) + Ti(jpr)
          Ti(jpr)  = 0.0_dp
        enddo
      enddo
    enddo

    call reset_neighbour_arrays( )
    call de_alloc( Ti, 'Ti', 'kinefsm_primitive' )

    call timer( 'kinefsm_primitive', 2 )
  end subroutine kinefsm_primitive
end module m_kinefsm_primit

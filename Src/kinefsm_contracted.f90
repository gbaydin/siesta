!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module m_kinefsm_cont
  public :: kinefsm_contracted
  public :: kinefsm_primitive

CONTAINS

subroutine kinefsm_contracted(nua, na, no, scell, xa, indxua, rmaxo, maxnh, &
                              maxnd, lasto, iphorb, lastpr, iprimit, isa,   &
                              numd, listdptr, listd, numh, listhptr, listh, &
                              nspin, Dscf, Ekin, fa, stress, H,             &
                              matrix_elements_only )
! *********************************************************************
! Kinetic contribution to energy, forces, stress and matrix elements.
! Energies in Ry. Lengths in Bohr. Copied and adapted from kinefsm.
! **************************** INPUT **********************************
! integer nua              : Number of atoms in unit cell
! integer na               : Number of atoms in supercell
! integer no               : Number of orbitals in supercell
! real*8  scell(3,3)       : Supercell vectors SCELL(IXYZ,IVECT)
! real*8  xa(3,na)         : Atomic positions in cartesian coordinates
! integer indxua(na)       : Index of equivalent atom in unit cell
! real*8  rmaxo            : Maximum cutoff for atomic orbitals
! integer maxnh            : First dimension of H and listh
! integer maxnd            : First dimension of Dscf and listd
! integer lasto(0:na)      : Last orbital index of each atom
! integer iphorb(no)       : Orbital index of each orbital in its atom
! integer lastpr(0:na)     : Last orbital primitive index of each atom
! integer iprimit(no)      : Primitive Orb. index of each orbital in its atom
! integer isa(na)          : Species index of each atom
! integer numd(nuo)        : Number of nonzero elements of each row
!                            of the density matrix
! integer listdptr(nuo)    : Pointer to the start of rows (-1) of
!                            the density matrix
! integer listd(maxnh)     : Column indexes of the nonzero elements
!                            of each row of the density matrix
! integer numh(nuo)        : Number of nonzero elements of each row
!                            of the hamiltonian matrix
! integer listhptr(nuo)    : Pointer to the start of rows (-1) of
!                            the hamiltonian matrix
! integer listh(maxnh)     : Column indexes of the nonzero elements
!                            of each row of the hamiltonian matrix
! integer nspin            : Number of spin components of Dscf and H
!                            If computing only matrix elements, it
!                            can be set to 1.
! logical matrix_elements_only:
! integer Dscf(maxnd,nspin): Density matrix. Not touched if computing
!                            only matrix elements.
!**************************** OUTPUT *********************************
! real*8 Ekin              : Kinetic energy in unit cell
!********************** INPUT and OUTPUT *****************************
! real*8 fa(3,nua)         : Atomic forces (Kinetic part added to input)
! real*8 stress(3,3)       : Stress tensor (Kinetic part added to input)
! real*8 H(maxnh,nspin)    : Hamiltonian (Kinetic part added to input)
!*********************************************************************
  use precision,     only : dp
  use parallel,      only : Node, Nodes
  use parallelsubs,  only : GlobalToLocalOrb
  use atmfuncs,      only : rcut, orb_gindex
  use neighbour,     only : jna=>jan, r2ij, xij, mneighb, &
                            reset_neighbour_arrays
  use m_new_matel,   only : new_matel
  use alloc,         only : re_alloc, de_alloc
  use contract_basis,only : cont_coef

  implicit none
  integer :: maxnd, maxnh, na, no, nspin, nua
  integer :: indxua(na), iphorb(no), isa(na), lasto(0:na), &
             listd(maxnd), listh(maxnh), numd(*), numh(*), &
             listdptr(*), listhptr(*), lastpr(0:na), iprimit(*)
  real(dp) :: scell(3,3), Dscf(maxnd,nspin), Ekin, fa(3,nua), &
              H(maxnh,nspin), rmaxo, stress(3,3), xa(3,na)
  logical, intent(in)  :: matrix_elements_only



  integer :: ia, ind, io, iio, ioa, is, ispin, ix, ig, jg,    &
             j, ja, jn, jo, joa, js, jua, jx, nnia, ipr, jpr, &
             jpra, ipra
  real(dp) ::fij(3), grTij(3) , rij, Tij, volcel, volume
  real(dp), dimension(:), pointer :: Di, Ti
  external ::  volcel, timer

  call timer( 'kinefsm_contracted', 1 )

  if (.not. matrix_elements_only) then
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

    do io = lasto(ia-1)+1, lasto(ia)
      call GlobalToLocalOrb(io, Node, Nodes, iio)

      if (iio > 0) then  ! Local orbital
        ioa = iphorb(io)

        if (.not. matrix_elements_only) then
           do j = 1, numd(iio)
              ind = listdptr(iio) + j
              jo = listd(ind)
              do ispin = 1,nspin
                 Di(jo) = Di(jo) + Dscf(ind,ispin)
              enddo
           enddo
        endif

        do jn = 1,nnia
          ja = jna(jn)
          jua = indxua(ja)
          rij = sqrt( r2ij(jn) )

          do jo = lasto(ja-1)+1,lasto(ja)
            joa = iphorb(jo)
            js = isa(ja)

            do ipr = lastpr(ia-1)+1, lastpr(ia)
              ipra = iprimit(ipr)
              if (abs(cont_coef(is, ioa, ipra)) > 1.0D-20) then
                ig = orb_gindex(is, ipra)

                do jpr = lastpr(ja-1)+1, lastpr(ja)
                  jpra = iprimit(jpr)
                  if (abs(cont_coef(js, joa, jpra)) > 1.0D-20) then
                    jg = orb_gindex(js,jpra)

                    if (rcut(is,ipra) + rcut(js,jpra) > rij) then
                      call new_MATEL( 'T', ig, jg, xij(1:3,jn), Tij, grTij )
                      Ti(jo) = Ti(jo) + Tij

                      if (.not. matrix_elements_only) then
                        Ekin = Ekin + Di(jo) * Tij
                        do ix = 1,3
                          fij(ix) = Di(jo) * grTij(ix)
                          fa(ix,ia)  = fa(ix,ia)  + fij(ix)
                          fa(ix,jua) = fa(ix,jua) - fij(ix)

                          do jx = 1,3
                            stress(jx,ix) = stress(jx,ix) + xij(jx,jn) * fij(ix) / volume
                          enddo
                        enddo
                      endif
                    endif ! rcut

                  endif ! coefs j
                enddo ! primitives j

              endif ! coefs i
            enddo ! primitives i

          enddo ! orbitals j
        enddo ! atoms j

        if (.not. matrix_elements_only) then
           do j = 1,numd(iio)
              jo = listd(listdptr(iio)+j)
              Di(jo) = 0.0_dp
           enddo
        endif

        do j = 1,numh(iio)
          ind = listhptr(iio)+j
          jo = listh(ind)
          do ispin = 1,nspin
            H(ind,ispin) = H(ind,ispin) + Ti(jo)
          enddo
          Ti(jo) = 0.0_dp
        enddo

      endif
    enddo
  enddo

  call reset_neighbour_arrays( )
  call de_alloc( Ti, 'Ti', 'kinefsm_contracted' )
  if (.not. matrix_elements_only) call de_alloc( Di, 'Di', 'kinefsm_contracted' )

  call timer( 'kinefsm_contracted', 2 )
end subroutine kinefsm_contracted


subroutine kinefsm_primitive(nua, na, no, scell, xa, rmaxo, maxnh, &
                             lastpr, iprimit, isa, numh, listhptr, &
                             listh, nspin, H )
! *********************************************************************
! Kinetic contribution to matrix elements in the primitive basis.
! Energies in Ry. Lengths in Bohr. Copied and adapted from kinefsm.
! **************************** INPUT **********************************
! integer nua              : Number of atoms in unit cell
! integer na               : Number of atoms in supercell
! integer no               : Number of orbitals in supercell
! real*8  scell(3,3)       : Supercell vectors SCELL(IXYZ,IVECT)
! real*8  xa(3,na)         : Atomic positions in cartesian coordinates
! real*8  rmaxo            : Maximum cutoff for atomic orbitals
! integer maxnh            : First dimension of H and listh
! integer isa(na)          : Species index of each atom
! integer numh(nuo)        : Number of nonzero elements of each row
!                            of the hamiltonian matrix
! integer listhptr(nuo)    : Pointer to the start of rows (-1) of
!                            the hamiltonian matrix
! integer listh(maxnh)     : Column indexes of the nonzero elements
!                            of each row of the hamiltonian matrix
! integer nspin            : Number of spin components of Dscf and H
!                            If computing only matrix elements, it
!                            can be set to 1.
!********************** INPUT and OUTPUT *****************************
! real*8 H(maxnh,nspin)    : Hamiltonian (Kinetic part added to input)
!*********************************************************************
  use precision,     only : dp
  use parallel,      only : Node, Nodes
  use parallelsubs,  only : GlobalToLocalPrim
  use atmfuncs,      only : rcut, orb_gindex
  use neighbour,     only : jna=>jan, r2ij, xij, mneighb, &
                            reset_neighbour_arrays
  use m_new_matel,   only : new_matel
  use alloc,         only : re_alloc, de_alloc
  use contract_basis,only : cont_coef

  implicit none
  integer :: maxnh, na, no, nspin, nua
  integer :: isa(na), listh(maxnh), numh(*), listhptr(*), &
             lastpr(0:na), iprimit(:)
  real(dp) :: scell(3,3), H(maxnh,nspin), rmaxo, xa(3,na)

  integer :: ia, ind, io, iio, ioa, is, ispin, ix, ig, jg,    &
             j, ja, jn, jo, joa, js, jua, jx, nnia, ipr, jpr, &
             jpra, ipra
  real(dp) ::fij(3), grTij(3) , rij, Tij
  real(dp), dimension(:), pointer :: Ti
  external :: timer

  call timer( 'kinefsm_contracted', 1 )

  nullify( Ti )
  call re_alloc( Ti, 1, no, 'Ti', 'kinefsm_contracted' )
  Ti(1:no) = 0.0_dp

  call mneighb( scell, 2.0d0*rmaxo, na, xa, 0, 0, nnia )

  do ia = 1, nua
    is = isa(ia)
    call mneighb( scell, 2.0d0*rmaxo, na, xa, ia, 0, nnia )

    do ipr = lastpr(ia-1)+1, lastpr(ia)
      call GlobalToLocalPrim(ipr, Node, Nodes, iio)

      if (iio > 0) then  ! Local orbital
        ipra = iprimit(ipr)
        ig   = orb_gindex(is, ipra)

        do jn = 1, nnia
          ja  = jna(jn)
          js  = isa(ja)
          rij = sqrt( r2ij(jn) )

          do jpr = lastpr(ja-1)+1, lastpr(ja)
            jpra = iprimit(jpr)
            jg   = orb_gindex(js,jpra)

            if (rcut(is,ipra) + rcut(js,jpra) > rij) then
              call new_MATEL( 'T', ig, jg, xij(1:3,jn), Tij, grTij )
              Ti(jpr) = Ti(jpr) + Tij
            endif ! rcut
          enddo
        enddo

        do j = 1,numh(iio)
          ind = listhptr(iio)+j
          jpr = listh(ind)

          do ispin = 1,nspin
            H(ind,ispin) = H(ind,ispin) + Ti(jpr)
          enddo

          Ti(jpr) = 0.0_dp
        enddo
      endif
    enddo
  enddo

  call reset_neighbour_arrays( )
  call de_alloc( Ti, 'Ti', 'kinefsm_contracted' )

  call timer( 'kinefsm_contracted', 2 )
end subroutine kinefsm_primitive
end module m_kinefsm_cont

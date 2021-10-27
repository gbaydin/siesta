! ---
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt .
! See Docs/Contributors.txt for a list of contributors.
! ---
!
module dftu_prim
  !! This module is an adaptation of the dftu module for the primitive
  !! orbital spaces. In this case we only calculate Hamiltonian terms,
  !! since we don't need any gradients.

  implicit none
  public :: hubbard_prim
  private
contains

  subroutine hubbard_prim( scell, nua, na, isa, xa, indxua, maxnMp, lastpr,  &
                           iprimit, nopr_l, numMp, listMptrp, listMp, nspin, &
                           Hprim )
    !! Calculates Hubbard-like U term contribution to hamiltonian matrix
    !! elements. Adapted from hubbard_term in module dftu.F.
    !!
    ! Input:
    !   scell(3,3)     : Supercell vectors SCELL(IXYZ,IVECT).
    !   nua            : Number of atoms in unit cell.
    !   na             : Number of atoms in supercell.
    !   isa(na)        : Species index of each atom.
    !   xa(3,na)       : Atomic positions in cartesian coordinates.
    !   indxua(na)     : Index of equivalent atom in unit cell.
    !   maxnMp         : First dimension of H and listMp.
    !   lastpr(0:na)   : Position of last orbital of each atom.
    !   iprimit(npr)   : Orbital index of each primitive orbital in its atom,
    !                    where no = lastpr(na).
    !   nopr_l         : Number of primitive orbitals in node.
    !   numMp(nupr)    : Number of nonzero elements of each row of the
    !                    hamiltonian matrix.
    !   listMptrp(nupr): Pointer to the start of each row (-1) of the
    !                    hamiltonian matrix.
    !   listMp(maxnMp) : Nonzero hamiltonian-matrix element column
    !                    indexes for each matrix row.
    !   nspin          : Number of spin components.
    ! Input/Output:
    !   H(maxnMp,nspin): NL Hamiltonian (added to input).
    use alloc       , only : re_alloc, de_alloc
    use atmfuncs    , only : rcut, orb_gindex, dftu_gindex, noprims
    use atm_types   , only : nspecies, species_info, species
    use dftu_specs  , only : dftu_shift
    use dftu_cont   , only : occu, maxdftu
    use matel_mod   , only : new_matel
    use parallel    , only : Node, Nodes
    use parallelsubs, only : LocalToGlobalPrim, GlobalToLocalPrim
    use precision   , only : dp
    use neighbour   , only : iana=>jan, r2ki=>r2ij, xki=>xij, mneighb
    use radial      , only : rad_func

    implicit none
    integer , intent(in)    :: maxnMp
      !! First dimension of H and listMp.
    integer , intent(in)    :: na
      !! Number of atoms in supercell.
    integer , intent(in)    :: nspin
      !! Number of spin components.
    integer , intent(in)    :: nua
      !! Number of atoms in unit cell
    integer , intent(in)    :: nopr_l
      !! Number of primitive orbitals in node.
    integer , intent(in)    :: indxua(na)
      !! Index of equivalent atom in unit cell
    integer , intent(in)    :: iprimit(*)
      !! Orbital index of each primitive orbital in its atom.
    integer , intent(in)    :: isa(na)
      !! Species index of each atom.
    integer , intent(in)    :: lastpr(0:na)
      !! Position of last orbital of each atom.
    integer , intent(in)    :: listMp(maxnMp)
      !! Nonzero hamiltonian-matrix element column indexes for each matrix row.
    integer , intent(in)    :: numMp(nopr_l)
      !! Number of nonzero elements of each row of the Hamiltonian matrix.
    integer , intent(in)    :: listMptrp(nopr_l)
      !! Pointer to the start of each row (-1) of the Hamiltonian matrix.
    real(dp), intent(in)    :: scell(3,3)
      !! Supercell vectors SCELL(IXYZ,IVECT).
    real(dp), intent(in)    :: xa(3,na)
      !! Atomic positions in cartesian coordinates.
    real(dp), intent(inout) :: Hprim(maxnMp,nspin)
      !! Non-local Hamiltonian (added to input).

    external :: timer

    ! maxno  = maximum number of basis orbitals overlapping a KB projector
    integer, save :: maxno = 500

    integer  :: ia, ina, ind, ino, io, iio, ioa, is, ispin, ikb, j, jno, jo, &
                ka, ko, ks, kua, dftuidx, ndftuproj, nna, nno, no, nuotot,   &
                ja, lko, lkb, nprin_ko, nprin_kb, kg, ig
    logical  :: within
    real(dp) :: Cijk, rki, rmax, rmaxdftu, rmaxo, Sik, Sjk, Ueff, rci, grSki(3)

    type(species_info), pointer :: spp
    type(rad_func)    , pointer :: pp

    integer , pointer :: iano(:), iono(:)
    logical , pointer :: listed(:), listedall(:)
    real(dp), pointer :: Vi(:,:), Ski(:,:), xno(:,:)

    ! Start time counter
    call timer( 'hubbard_prim', 1 )

    ! Nullify pointers
    nullify( Ski, xno, iono, iano )
    nullify( listedall, listed, Vi )

    ! Find maximum range of the atomic orbitals (rmaxo) and of the DFT+U
    ! projectors (rmaxdftu)
    rmaxo    = 0.0_dp
    rmaxdftu = 0.0_dp

    do is = 1, nspecies
      ! Species orbital range
      do io = 1, noprims(is)
        rmaxo = max( rmaxo, rcut(is,io) )
      enddo

      ! Species DFTU range
      spp => species(is)
      do io = 1, spp%n_pjdftunl
        pp => spp%pjdftu(io)
        rmaxdftu = max( rmaxdftu, pp%cutoff )
      end do
    enddo

    ! Total range of the projector is Oo
    rmax = rmaxo + rmaxdftu

    ! Initialize arrays Di and Vi only once
    no     = lastpr(na)
    nuotot = lastpr(nua)

    ! Allocate local memory
    call re_alloc( Vi, 1, no, 1, nspin, 'Vi', 'hubbard_prim' )
    call re_alloc( listed   , 1, no, 'listed'   , 'hubbard_prim' )
    call re_alloc( listedall, 1, no, 'listedall', 'hubbard_prim' )

    Vi = 0.0_dp
    listed(1:no)    = .false.
    listedall(1:no) = .false.

    ! Make list of all orbitals needed for this node
    do io = 1, nopr_l
      call LocalToGlobalPrim( io,Node,Nodes,iio )
      listedall(iio) = .true.
      do j = 1, numMp(io)
        jo            = listMp( listMptrp(io) + j )
        listedall(jo) = .true.
      enddo
    enddo

    ! Allocate local arrays that depend on saved parameters
    call re_alloc( iano , 1, maxno, 'iano', 'hubbard_prim' )
    call re_alloc( iono , 1, maxno, 'iono', 'hubbard_prim' )
    call re_alloc( xno  , 1,       3, 1, maxno, 'xno', 'hubbard_prim' )
    call re_alloc( Ski  , 1, maxdftu, 1, maxno, 'Ski', 'hubbard_prim' )

    ! Initialize neighb subroutine
    call mneighb( scell, rmax, na, xa, 0, 0, nna )

    do ka = 1, na
      kua = indxua(ka)
      ks  = isa(ka)
      spp => species(ks)
      ndftuproj = spp%nprojsdftu
      if ( ndftuproj == 0 ) cycle

      ! Find neighbour atoms
      call mneighb( scell, rmax, na, xa, ka, 0, nna )

      ! Find neighbour orbitals
      nno = 0
      do ina = 1, nna
        ia  = iana(ina)
        is  = isa(ia)
        rki = sqrt(r2ki(ina))

        do io = lastpr(ia-1)+1, lastpr(ia)

          ! Only calculate if needed locally
          if ( .not. listedall(io) ) cycle
            ioa = iprimit(io)
            ig  = orb_gindex(is,ioa)
            rci = rcut(is,ioa)

            ! Find if orbital is within range
            within = .false.
            do ko = 1, ndftuproj
              dftuidx = spp%pjdftu_index(ko)
              pp => spp%pjdftu(dftuidx)
              if ( rci + pp%cutoff > rki ) within = .true.
            enddo
            if ( .not. within ) cycle

            ! Find overlap between neighbour orbitals and DFT+U projectors
            ! Check maxno - if too small then increase array sizes
            if ( nno == maxno ) then
              maxno = maxno + 10
              call re_alloc( iano, 1, maxno, name = 'iano', copy = .true., &
                              routine = 'hubbard_prim' )
              call re_alloc( iono, 1, maxno, name = 'iono', copy = .true., &
                              routine = 'hubbard_prim' )
              call re_alloc( xno, 1, 3, 1, maxno, name = 'xno', &
                              copy = .true., routine = 'hubbard_prim' )
              call re_alloc( Ski, 1, maxdftu, 1, maxno, name = 'Ski', &
                              copy = .true., routine = 'hubbard_prim' )
            endif

            nno = nno + 1
            iono(nno) = io
            iano(nno) = ia
            xno(1:3,nno) = xki(1:3,ina)

            do ko = 1, ndftuproj
              kg = dftu_gindex(ks,ko)
              call new_matel( 'S', kg, ig, xki(1:3,ina), Ski(ko,nno), &
                              grSki )
            enddo
          enddo       ! end loop on neighbour orbitals
        enddo         ! end loop on neighbour atoms

        ! Loop on neighbour orbitals
        do ino = 1,nno
          io = iono(ino)
          ia = iano(ino)

          ! Only atoms in the unit cell
          if ( ia > nua ) cycle

          ! Only local orbitals
          call GlobalToLocalPrim( io, Node, Nodes,iio )
          if ( iio < 1 ) cycle

          ! Scatter filter/density matrix row of orbital io
          do j = 1, numMp(iio)
            ind = listMptrp(iio)+j
            jo  = listMp(ind)
            listed(jo) = .true.
          enddo

          ! Find matrix elements with other neighbour orbitals
          do jno = 1, nno
            jo = iono(jno)
            ja = iano(jno)

            if ( .not. listed(jo) ) cycle
            ! Loop on DFT+U projectors
            do ko = 1, ndftuproj
              lko      = spp%pjdftu_l(ko)
              nprin_ko = spp%pjdftu_n(ko)
              dftuidx  = spp%pjdftu_index(ko)
              Ueff     = spp%pjdftunl_U(dftuidx) - spp%pjdftunl_J(dftuidx)

              if ( dftu_shift ) Ueff = 2.0_dp * Ueff
              Sik = Ski(ko,ino)
              Sjk = Ski(ko,jno)
              do ispin = 1, nspin
                Vi(jo,ispin) = Vi(jo,ispin) + 0.5_dp * Sik * Sjk * Ueff

                if ( dftu_shift ) cycle
                do ikb = 1, ndftuproj
                  lkb      = spp%pjdftu_l(ikb)
                  nprin_kb = spp%pjdftu_n(ikb)

                  if ( .not. ( (lko == lkb) .and. &
                                (nprin_ko == nprin_kb)) ) cycle
                  ! For the time being we will use the formulation
                  ! of Dudarev and collaborators
                  Cijk = occu(ko,ikb,kua,ispin) * Ueff * Ski(ikb,jno)
                  Vi(jo,ispin) = Vi(jo,ispin) - Sik * Cijk
                enddo
              enddo  ! Enddo ispin
            enddo    ! Enddo ko, on DFT+U projectors
          enddo      ! Enddo on neighbour orbitals jno

          ! Add to Hdftu and restore Vi and listed
          do j = 1,numMp(iio)
            ind = listMptrp(iio)+j
            jo  = listMp(ind)
            do ispin = 1, nspin
              Hprim(ind,ispin) = Hprim(ind,ispin) + Vi(jo,ispin)
              Vi(jo,ispin) = 0.0_dp
            enddo
            listed(jo) = .false.
          enddo
        enddo ! ino = 1, nno
    enddo     ! loop on orbitals with DFT+U projectors (ka=1,na)

    call de_alloc( Ski      , 'Ski' )
    call de_alloc( xno      , 'xno' )
    call de_alloc( iono     , 'iono' )
    call de_alloc( iano     , 'iano' )
    call de_alloc( listedall, 'listedall' )
    call de_alloc( listed   , 'listed' )
    call de_alloc( Vi       , 'Vi' )

    call timer( 'hubbard_prim', 2 )
  end subroutine hubbard_prim
end module dftu_prim

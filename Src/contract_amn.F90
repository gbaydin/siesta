! ---
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt .
! See Docs/Contributors.txt for a list of contributors.
! ---
module contract_amn
  !! This module is an adaptation of amn for the contracted
  !! orbital scheme. In the same way as similar subroutines,
  !! we first calculate primitive-space interactions and
  !! contract them afterwards.
  use precision        , only : dp
  use trialorbitalclass, only : to=>trialorbital

  implicit none
  public :: amn_contracted
  public :: copy_orderbands_arrays

  private
  type orbitallinkedlist_t
    !! Structure to create a recursive linked list of orbitals.
    integer  :: specie
      !! Species of the atom containing the orbital.
    integer  :: atom
      !! Atom index of the atom containing the orbital.
    integer  :: specieindex
      !! Species index.
    integer  :: globalindex
      !! Global index of orbital.
    real(dp) :: center(3)
      !! Coordinate center of orbital.
    type(orbitallinkedlist_t), pointer :: nextitem
      !! Next orbital in list.
  end type orbitallinkedlist_t

  type(to), save              :: tf
    !! Dummy trial function.
  logical , save              :: firsttime = .true.
    !! Check if it's the first time calling, for setup.
  integer , save, allocatable :: projector_gindex(:)
    !! Global indexes of projectors.
  real(dp), save, allocatable :: coords(:,:) 
    !! Re-ordered atom coordinates.


  ! This are copies from m_orderbands to avoid
  ! circular dependencies.
  integer, save, pointer :: which_band_in_node(:,:)
    !! Stablishes which bands are in which nodes.
  integer, save, pointer :: sequential_index_included_bands(:)
    !! Index reorder for local bands.

contains
  subroutine copy_orderbands_arrays( wbin, siib )
    !! This routine is used to avoid circular dependencies within
    !! the wannierisation part. It just reassigns pointers.
    implicit none
    integer, pointer, intent(in) :: wbin(:,:)
      !! Input of which_band_in_node.
    integer, pointer, intent(in) :: siib(:)
      !! Input of sequential_index_included_bands.

    nullify( which_band_in_node, sequential_index_included_bands )
    which_band_in_node              => wbin
    sequential_index_included_bands => siib
  end subroutine copy_orderbands_arrays


  subroutine amn_contracted( ispin, numproj, numkpoints, kpointsfrac, &
                             projections, numincbands, nincbands_loc, &
                             coeffs, Amnmat )
    !! In this subroutine we compute the overlaps between Bloch states
    !! onto trial localized orbitals. This is an adaptation of amn(), please
    !! see the original routine for more details.
    !
    ! Input:
    !   ispin           : Spin component to compute.
    !   numproj         : Total number of projectors.
    !   numkpoints      : Total number of k-points for which the overlap of
    !                     the periodic part of the wavefunction with a
    !                     neighbour k-point will be computed.
    !   kpointsfrac(:,:): List of k points relative to the reciprocal lattice
    !                     vectors. Indices: component, kpoint.
    !   projections(:)  : Trial projection functions.
    !   numincbands(2)  : Number of bands for wannierization after excluding
    !                     bands.
    !   nincbands_loc   : Number of bands for wannierization after excluding
    !                     bands in the local Node
    !   coeffs(:,:,:)   : Coefficients of the wavefunctions. Indices: orbital,
    !                     band, kpoint.
    ! Output:
    !   Amnmat(:,:,:)   : Matrix of the overlaps of trial projector funtions
    !                     with Eigenstates of the Hamiltonian
    !   File called seedname.amn, where the overlap matrices are written in
    !   the format required by Wannier90.
    !
    ! Behaviour:
    !   The coefficients of the wave functions are introduced
    !   in amn through the matrix coeffs, computed in diagonalizeHk.
    !   This subroutine is parallelized on the projectors, so each node
    !   takes care on a projection.
    use alloc             , only : re_alloc, de_alloc
    use atmfuncs          , only : orb_gindex, noprims
    use atomlist          , only : rmaxo, no_u
    use contract_basis    , only : cont_coef
    use m_matel_registry  , only : register_in_tf_pool
    use matel_mod         , only : new_matel
    use parallel          , only : Nodes, Node, IONode
    use precision         , only : dp
    use siesta_geom       , only : scell, na_s, xa
    use sys               , only : die
    use trialorbitalclass , only : to=>trialorbital
#ifdef MPI
    use parallelsubs      , only : GetNodeOrbs
    use mpi_siesta        , only : MPI_double_complex, MPI_sum, MPI_Comm_World,&
                                   MPI_AllReduce
#endif
    implicit none
    integer ,    intent(in) :: ispin
      !! Spin component to compute.
    integer ,    intent(in) :: numproj
      !! Total number of projectors.
    integer ,    intent(in) :: numkpoints
      !! Total number of k-points for which the overlap of the periodic part
      !! of the wavefunction with a neighbour k-point will be computed.
    real(dp),    intent(in) :: kpointsfrac(:,:)
      !! List of k points relative to the reciprocal lattice vectors.
    type(to),    intent(in) :: projections(:)
      !! Trial projection functions.
    integer ,    intent(in) :: numincbands(2)
      !! Number of bands for wannierization after excluding bands.
    integer ,    intent(in) :: nincbands_loc
      !! Number of bands for wannierization after excluding local bands.
    complex(dp), intent(in) :: coeffs(:,:,:)
      !! Coefficients of the wavefunctions (orbital, band, kpoint).
    complex(dp), pointer, intent(out) :: Amnmat(:,:,:)
      !! Matrix of the overlaps of trial projector funtions with
      !! Eigenstates of the Hamiltonian.

    external    :: timer
    integer     :: ik, iproj, io, iband, nincbands, gindex,        &
                   globalindexorbital, globalindexproj, indexproj, &
                   lstart, lstep, previous_atom, ipr, npri
    real(dp)    :: trialcenter(3), trialrcut, r12(3), overlap, gradient(3),  &
                   phase, kvector(3)
    complex(dp) :: exponential, cstar

    real(dp)   , allocatable :: prim_amn(:)
    complex(dp), pointer     :: psiloc(:,:) => null()
    complex(dp), parameter   :: iu = cmplx( 0.0_dp, 1.0_dp, kind = dp )
    type(orbitallinkedlist_t), pointer :: item

#ifdef MPI
    integer :: iband_global, iband_sequential, MPIerror
    complex(dp), pointer :: auxloc(:,:) => null()
#endif

    ! Start time counter
    call timer( 'amn_contracted', 1 )

    ! Allocate memory related with the overlap matrix between the trial
    ! projection function and the Hamiltonian eigenstate.

    nincbands = numincbands( ispin )
    call re_alloc( Amnmat, 1, nincbands, 1, numproj, 1, numkpoints, &
                   'Amnmat', 'amn_contracted' )

    ! Allocate memory related with a local variable where the coefficients
    ! of the eigenvector at the k-point will be stored
    call re_alloc( psiloc, 1, no_u, 1, nincbands, 'psiloc', 'amn_contracted' )

    ! Assign a global index to the trial functions
    if( firsttime ) then
      allocate ( projector_gindex(numproj) )

      do iproj = 1, numproj
        tf = projections( iproj )

        call register_in_tf_pool( tf, gindex )
        projector_gindex( iproj ) = gindex
      enddo

      firsttime = .false.
    endif

    do ik = 1, numkpoints ! kpoints
      ! Compute the wave vector in bohr^-1 for every vector in the list
      ! (done in the subroutine getkvector). Remember that kpointsfrac are
      ! read from the .nnkp file in reduced units, so we have to multiply
      ! then by the reciprocal lattice vector.
      call getkvector( kpointsfrac(:,ik), kvector )

      ! Initialize the local coefficient matrix for every k-point
      psiloc(:,:) = cmplx( 0.0_dp, 0.0_dp, kind = dp )

#ifdef MPI
      ! Store the local bands in this node on a complex variable
      do iband = 1, nincbands_loc
        iband_global     = which_band_in_node(Node,iband)
        iband_sequential = sequential_index_included_bands(iband_global)

        do io = 1, no_u
          psiloc(io,iband_sequential) = coeffs(io,iband,ik)
        enddo
      enddo

      ! Global reduction of auxloc matrix
      call re_alloc( auxloc, 1, no_u, 1, nincbands, 'auxloc', 'amn_contracted' )
      auxloc(:,:) = cmplx( 0.0_dp, 0.0_dp, kind = dp )

      call MPI_AllReduce( psiloc(1,1), auxloc(1,1), no_u * nincbands,  &
                          MPI_double_complex, MPI_sum, MPI_Comm_World, &
                          MPIerror )
      psiloc(:,:) = auxloc(:,:)
#else
      do iband = 1, nincbands
      do io    = 1, no_u
        psiloc(io,iband) = coeffs(io,iband,ik)
      enddo
      enddo
#endif

      ! Loop on the projections that will be computed in the local node
      ! It would be better if each node computes all projections for
      ! all its locally stored bands, instead of some projections for
      ! all the bands...  In this way we will save the globalization of
      ! band data.
      lstart = 1
      lstep  = 1
#ifdef MPI
      lstart = 1+Node
      lstep  = Nodes
#endif
      do iproj = lstart, numproj, lstep
        indexproj = iproj

        globalindexproj = projector_gindex(indexproj)

        ! Find where the trial function is centered and its cutoff.
        trialcenter = projections(indexproj)%center
        trialrcut   = projections(indexproj)%rcut

        ! Find the atomic orbitals that ovelap with our radial orbital
        ! centered at trialcenter and with range trialrcut.
        item => get_overlapping_orbitals( scell, rmaxo, trialrcut, na_s, &
                                          xa, trialcenter )

        previous_atom = 0
        do while (associated(item)) ! OrbitalQueue
          if ( previous_atom /= item%atom) then
            if ( allocated(prim_amn) ) deallocate( prim_amn )

            r12  = trialcenter - item%center
            npri = noprims(item%specie)

            allocate( prim_amn(npri) )
            prim_amn(ipr) = 0.0_dp
            do ipr = 1, npri
              globalindexorbital = orb_gindex( item%specie, ipr )
              call new_matel( 'S', globalindexorbital, globalindexproj, r12, &
                              overlap, gradient )

              prim_amn(ipr) = overlap
            enddo

            previous_atom = item%atom
          endif

          overlap = 0.0_dp
          do ipr = 1, npri
            overlap = overlap + prim_amn(ipr) * &
                                cont_coef(item%atom, item%specieindex, ipr)
          enddo

          phase       = -1.0_dp * dot_product( kvector, item%center )
          exponential = exp( iu * phase )

          ! Loop over occupied bands
          do iband = 1, nincbands
            cstar = conjg( psiloc(item%globalindex,iband) )

            Amnmat(iband,indexproj,ik) = Amnmat(iband,indexproj,ik) + &
                                         exponential * cstar * overlap
          enddo
          item => item%nextitem
        enddo ! OrbitalQueue

        if ( allocated(prim_amn) ) deallocate( prim_amn )
      enddo   ! Loop on projections on the local node

      ! We need all the matrix Amnmat in IOnode (to dump it into a file)
#ifdef MPI
      ! Allocate workspace array for reduction
      if (IONode) then
        call re_alloc( auxloc, 1, nincbands, 1, numproj, 'auxloc', &
                       'amn_contracted' )
        auxloc(:,:) = cmplx(0.0_dp,0.0_dp,kind=dp)
      endif
      call MPI_Reduce( Amnmat(1,1,ik), auxloc(1,1), nincbands*numproj, &
                       MPI_double_complex, MPI_sum, 0, MPI_Comm_World, &
                       MPIerror )
      if (IONode) Amnmat(:,:,ik) = auxloc(:,:)
#endif
    enddo ! kpoints

    ! Write the Amn overlap matrices in a file, in the format required
    ! by Wannier90
    if ( IOnode ) call writeamn( ispin )

    ! Deallocate some of the arrays
    call de_alloc( psiloc,  'psiloc',  'amn_contracted' )
#ifdef MPI
    if ( IOnode ) call de_alloc( auxloc,  'auxloc',  'amn_contracted' )
#endif
    call timer( 'amn_contracted', 2 )
  end subroutine amn_contracted

  function get_overlapping_orbitals( latvec, atomrcut, trialrcut, numatoms, &
                                     atomcoords, trialcenter ) result(firstitem)
    !! This subroutine yields a list of basis orbitals that overlap
    !! with a given trial orb.
    use atomlist      , only: lasto, iphorb, indxuo
    use contract_basis, only: rcut_contracted
    use neighbour     , only: maxnna, jan, r2ij, xij, mneighb
    use precision     , only: dp
    use siesta_geom   , only: isa
    use sys           , only: die

    implicit none
    real(dp), intent(in) :: latvec(3,3)
      !! Lattice vectors.
    real(dp), intent(in) :: atomrcut
      !! Cutoff radius of the atom.
    integer , intent(in) :: numatoms
      !! Number of atoms.
    real(dp), intent(in) :: atomcoords(3,numatoms)
      !! Atom coordinates.
    real(dp), intent(in) :: trialcenter(3)
      !! Center of the trial function.
    real(dp), intent(in) :: trialrcut
      !! Cutoff radius of the trial function.

    ! A new array containing the coordinates of the na_s atoms in the unit cell
    ! plus the position of the trial function will be required to call mneighb.
    ! This new array, coords, will have (3,na_s+1) dimensions
    integer  :: jneig, nneig, atom, specie, iorb, joa
    real(dp) :: radius, rij
    type(orbitallinkedlist_t), pointer :: firstitem, newitem

    ! Initialize mneighb
    if ( .not. allocated(coords) ) then
      allocate( coords(3,numatoms+1) )
      coords(1:3,1:numatoms) = atomcoords(1:3,1:numatoms)
    endif

    coords(:,numatoms+1) = trialcenter(:)
    radius = trialrcut + atomrcut
    call mneighb( latvec, radius, numatoms+1, coords, 0 , 0, nneig )

    ! Look for atoms that overlap with the trial orbital
    call mneighb( latvec, radius, numatoms+1, coords, numatoms+1, 0, nneig )
    if ( nneig > maxnna ) &
        call die("amn: insufficient array shapes; see mneighb(..)")

    firstitem => null()
    do jneig = 1, nneig
      atom = jan(jneig)
      if ( atom > numatoms ) cycle

      specie = isa(atom)
      rij    = dsqrt( r2ij(jneig) )

      do iorb = lasto( atom-1 )+1, lasto( atom )
        joa = iphorb( iorb )
        if ( (rcut_contracted(specie) + trialrcut) < rij ) cycle

        allocate(newitem)
        newitem%center(1:3) = xij(1:3,jneig) + trialcenter(1:3)
        newitem%specie      = specie
        newitem%atom        = atom
        newitem%specieindex = joa
        newitem%globalindex = indxuo( iorb )
        newitem%nextitem    => firstitem
        firstitem => newitem
      enddo
    enddo    ! End loop on number of neighbours
  end function get_overlapping_orbitals
end module contract_amn

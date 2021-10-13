! ---
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt .
! See Docs/Contributors.txt for a list of contributors.
! ---
!
module dftu_cont
  !! This module is an adaptation of the dftu module for the contracted
  !! orbital spaces. In a similar manner to nlefsm, we first perform
  !! the operations in the primitive space and then we contract them
  !! to the proper (contracted) orbital space.
  !!
  use precision, only: dp

  implicit none
  public :: hubbard_cont
  private
  integer, public, save :: maxdftu = 0
    !! Maximum number of DFT+U projectors
  integer        , save :: DFTU_pop_iter = 0
    !! Iteration number for the convergence of DFTU projectors' population.

  ! These arrays store the occupations of the DFT+U projectors in the
  ! current and previous steps.
  real(dp), pointer, public, save :: occu(:,:,:,:)
    !! Occupation of DFTU projectors in the current step.
  real(dp), pointer        , save :: occu_old(:,:,:,:)
    !! Occupation of DFTU projectors in the previous step.

contains

  subroutine hubbard_cont( scell, nua, na, isa, xa, indxua, maxnh, maxnd,     &
                           lasto, iphorb, no_l, numd, listdptr, listd, numh,  &
                           listhptr, listh, nspin, Dscf, Edftu, DEdftu, Hdftu,&
                           fa, stress, H, iscf, matrix_elements_only )
    !! Calculates Hubbard-like U term contribution to total energy, atomic
    !! forces, stress and hamiltonian matrix elements. Adapted from hubbard_term
    !! in module dftu.F.
    !
    ! Input:
    !   scell(3,3)          : Supercell vectors SCELL(IXYZ,IVECT).
    !   nua                 : Number of atoms in unit cell.
    !   na                  : Number of atoms in supercell.
    !   isa(na)             : Species index of each atom.
    !   xa(3,na)            : Atomic positions in cartesian coordinates.
    !   indxua(na)          : Index of equivalent atom in unit cell.
    !   maxnh               : First dimension of H and listh.
    !   maxnd               : Maximum number of elements of the density matrix.
    !   lasto(0:na)         : Position of last orbital of each atom.
    !   iphorb(no)          : Orbital index of each orbital in its atom,
    !                         where no = lasto(na).
    !   no_l                : Number of orbitals in node.
    !   numd(nuo)           : Number of nonzero elements of each row of the
    !                         density matrix.
    !   listdptr(nuo)       : Pointer to the start of each row (-1) of the
    !                         density matrix.
    !   listd(maxnd)        : Nonzero hamiltonian-matrix element column
    !                         indexes for each matrix row.
    !   numh(nuo)           : Number of nonzero elements of each row of the
    !                         hamiltonian matrix.
    !   listhptr(nuo)       : Pointer to the start of each row (-1) of the
    !                         hamiltonian matrix.
    !   listh(maxnh)        : Nonzero hamiltonian-matrix element column
    !                         indexes for each matrix row.
    !   nspin               : Number of spin components.
    !   iscf                : Current SCF iteration cycle.
    !   Dscf(maxnd,nspin)   : Density matrix.
    !   matrix_elements_only: Determine whether only the matrix elements of the
    !                         Hamiltonian are computed, or also the forces and
    !                         stresses.
    ! Input/Output:
    !   fa(3,na)            : Non-local forces (added to input).
    !   stress(3,3)         : Non-local stress (added to input).
    !   H(maxnh,nspin)      : NL Hamiltonian (added to input H)
    ! Output:
    !   Edftu               : U-Hubbard energy 1.
    !   DEdftu              : U-hubbard energy 2.
    !   Hdftu(maxnh,nspin)  : Hamiltonian elements from DFT+U.
    use alloc             , only : re_alloc, de_alloc
    use atmfuncs          , only : rcut, orb_gindex, dftu_gindex, nofis, noprims
    use atm_types         , only : nspecies, species_info, species
    use contract_basis    , only : rcut_contracted, cont_coef
    use dftu_specs        , only : dDmax_threshold, dtol_dftupop, dftu_init, &
                                   dftu_shift
    use m_compute_max_diff, only : dDmax_current
    use m_dftu            , only : DFTU_dPop
    use m_new_matel       , only : new_matel
    use parallel          , only : Node, Nodes
    use parallelsubs      , only : GetNodeOrbs, LocalToGlobalOrb, &
                                   GlobalToLocalOrb
    use neighbour         , only : iana=>jan, r2ki=>r2ij, xki=>xij, mneighb
    use radial            , only : rad_func
#ifdef MPI
    use m_mpi_utils       , only : globalize_sum
#endif
    implicit none
    integer , intent(in)    :: maxnh
      !! First dimension of H and listMp.
    integer , intent(in)    :: na
      !! Number of atoms in supercell.
    integer , intent(in)    :: maxnd
      !! Maximum number of elements of the density matrix.
    integer , intent(in)    :: nspin
      !! Number of spin components.
    integer , intent(in)    :: nua
      !! Number of atoms in unit cell
    integer , intent(in)    :: iscf
      !! Current SCF iteration cycle.
    integer , intent(in)    :: no_l
      !! Number of orbitals in node.
    integer , intent(in)    :: indxua(na)
      !! Index of equivalent atom in unit cell.
    integer , intent(in)    :: iphorb(*)
      !! Orbital index of each orbital in its atom, where no = lasto(na).
    integer , intent(in)    :: isa(na)
      !! Species index of each atom.
    integer , intent(in)    :: lasto(0:na)
      !! Position of last orbital of each atom.
    integer , intent(in)    :: listd(maxnd)
      !! Nonzero density-matrix element column indexes for each matrix row.
    integer , intent(in)    :: listh(maxnh)
      !! Nonzero Hamiltonian-matrix element column indexes for each matrix row.
    integer , intent(in)    :: numd(no_l)
      !! Number of nonzero elements of each row of the density matrix.
    integer , intent(in)    :: numh(no_l)
      !! Number of nonzero elements of each row of the Hamiltonian matrix.
    integer , intent(in)    :: listdptr(no_l)
      !! Pointer to the start of each row (-1) of the density matrix.
    integer , intent(in)    :: listhptr(no_l)
      !! Pointer to the start of each row (-1) of the Hamiltonian matrix.
    logical , intent(in)    :: matrix_elements_only
      !! Whether only the matrix elements of the Hamiltonian are computed; if not,
      !! it also calculates the forces and stresses.
    real(dp), intent(in)    :: scell(3,3)
      !! Supercell vectors SCELL(IXYZ,IVECT).
    real(dp), intent(in)    :: Dscf(maxnd,nspin)
      !! Density matrix.
    real(dp), intent(in)    :: xa(3,na)
      !! Atomic positions in cartesian coordinates.
    real(dp), intent(out)   :: Edftu
      !! U-Hubbard energy 1.
    real(dp), intent(out)   :: DEdftu
      !! U-Hubbard energy 2.
    real(dp), intent(inout) :: H(maxnh,nspin)
      !! Non-local Hamiltonian (added to input).
    real(dp), intent(inout) :: Hdftu(maxnh,nspin)
      !! Hamiltonian elements from DFT+U.
    real(dp), intent(inout) :: fa(3,nua)
      !! Non-local forces (added to input).
    real(dp), intent(inout) :: stress(3,3)
      !! Non-local stress (added to input).

    external :: timer, volcel
    real(dp) :: volcel

    ! maxno  = maximum number of basis orbitals overlapping a KB projector
    integer, save :: maxno = 500

    integer  :: ia, ina, ind, ino, io, iio, ioa, is, ispin, ix, ikb, &
                j, jno, jo, jx, ka, ko, ks, kua, dftuidx, ndftuproj, nna, nno,&
                no, nuotot, ja, lko, lkb, nprin_ko, nprin_kb, kg, ig, ipr, npri
    logical  :: first, within, pop_conv
    real(dp) :: Cijk, fik, rki, rmax, rmaxdftu, rmaxo, Sik, Sjk, volume, Ueff,&
                oc(nspin), dn, Dij, rci, Ski_t, grSki_t(3), ccoef_i

    type(species_info), pointer :: spp
    type(rad_func)    , pointer :: pp

    integer , pointer :: iano(:), iono(:)
    logical , pointer :: listed(:), listedall(:)
    real(dp), pointer :: Vi(:,:), Di(:,:), Ski(:,:), xno(:,:)
    real(dp), pointer :: grSki(:,:,:)
    real(dp), allocatable :: pSki(:,:), pgrSki(:,:,:)
#ifdef MPI
    ! Buffer for reduction operations
    real(dp), pointer :: buffer1(:,:) => null()
#endif
    logical , save    :: firstime = .true.

    ! Start time counter
    call timer( 'hubbard_cont', 1 )

    ! Nullify pointers
    nullify( grSki, Ski, xno, iono, iano )
    nullify( listedall, listed, Vi, Di )

    ! Make sure the energies are zero
    Edftu  = 0.0_dp
    DEdftu = 0.0_dp

    ! Determine whether this is the first SCF step for a given atomic
    ! configuration.
    first = (iscf == 1)
    if ( first ) DFTU_pop_iter = 0

    ! Initialization and allocation of matrices
    if( firstime ) then
      ! Find maximum number of DFT+U projectors on a given atom
      maxdftu = 0
      do ka = 1, na
        is  = isa(ka)
        spp => species(is)
        maxdftu = max( maxdftu, spp%nprojsdftu )
      enddo

      ! Allocate local array to store the occupations of the DFT+U projectors
      nullify( occu, occu_old )

      allocate( occu(maxdftu,maxdftu,nua,nspin) )
      call memory( 'A', 'D', size(occu), 'hubbard_cont' )

      allocate( occu_old(maxdftu,maxdftu,nua,nspin) )
      call memory( 'A', 'D', size(occu_old), 'hubbard_cont' )
      occu_old = 0.0_dp

      firstime  = .false.
    endif

    ! Here we determine whether the occupations are computed on the first
    ! SCF step or not.
    if ( first .and. ( .not. dftu_init ) ) then
      if ( Node == 0 ) write(6,'(2a)') 'hubbard_cont: ', &
                       'not computing occupations in the first SCF step'
      call timer( 'hubbard_cont', 2 )
      return
    endif

    ! Calculate occupations
    if ( first .or. (dDmax_current < dDmax_threshold) .or.  dftu_shift ) then
      ! Find unit cell volume
      volume = volcel( scell ) * nua / na

      ! Find maximum range of the atomic orbitals (rmaxo) and of the DFT+U
      ! projectors (rmaxdftu)
      rmaxo    = 0.0_dp
      rmaxdftu = 0.0_dp

      do is = 1, nspecies
        ! Species orbital range
        do io = 1, nofis(is)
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
      no     = lasto(na)
      nuotot = lasto(nua)

      ! Allocate local memory
      call re_alloc( Di, 1, no, 1, nspin, 'Di', 'hubbard_cont' )
      call re_alloc( Vi, 1, no, 1, nspin, 'Vi', 'hubbard_cont' )
      call re_alloc( listed   , 1, no, 'listed'   , 'hubbard_cont' )
      call re_alloc( listedall, 1, no, 'listedall', 'hubbard_cont' )

      Di = 0.0_dp
      Vi = 0.0_dp
      listed(1:no)    = .false.
      listedall(1:no) = .false.

      ! Make list of all orbitals needed for this node
      do io = 1, no_l
        call LocalToGlobalOrb( io,Node,Nodes,iio )
        listedall(iio) = .true.
        do j = 1, numh(io)
          jo            = listh( listhptr(io) + j )
          listedall(jo) = .true.
        enddo
      enddo

      ! Allocate local arrays that depend on saved parameters
      call realloc_arrays( maxno, maxdftu, .false., iano, iono, xno, Ski, &
                           grSki )

      ! Counter for the SCF loops to converge the population of the
      ! DFT+U projectors
      DFTU_pop_iter = DFTU_pop_iter + 1
      if ( Node == 0 ) write(6,'(a,i4)') &
         'hubbard_cont: recalculating local occupations ', DFTU_pop_iter

      ! Initialize occupations
      occu = 0.0_dp

      ! Initialize neighb subroutine
      call mneighb( scell, rmax, na, xa, 0, 0, nna )

      ! Loop on atoms with DFT+U projectors
      do ka = 1, na
        kua = indxua(ka)
        ks  = isa(ka)
        spp => species(ks)
        ndftuproj = spp%nprojsdftu
        if ( ndftuproj == 0 ) cycle

        ! Find neighbour atoms and then orbitals
        call mneighb( scell, rmax, na, xa, ka, 0, nna )

        nno = 0
        do ina = 1, nna
          ia  = iana(ina)
          is  = isa(ia)
          npri = noprims(is)
          rki  = sqrt(r2ki(ina))

          allocate( pgrSki(3, npri, ndftuproj), pSki(npri, ndftuproj)  )
          pSki   = 0.0_dp
          pgrSki = 0.0_dp

          do ko  = 1, ndftuproj
            dftuidx = spp%pjdftu_index(ko)
            pp => spp%pjdftu(dftuidx)
            rci = pp%cutoff

            do ipr = 1, npri
              if ( rki > (rci + rcut(is,ipr)) ) cycle
              ig = orb_gindex(is,ipr)
              kg = dftu_gindex(ks,ko)

              call new_MATEL( 'S', kg, ig, xki(1:3,ina), Ski_t, grSki_t )
              pSki(ipr,ko)       = Ski_t
              pgrSki(1:3,ipr,ko) = grSki_t(1:3)
            enddo
          enddo


          do io = lasto(ia-1)+1, lasto(ia)

            ! Only calculate if needed locally
            if ( .not. listedall(io) ) cycle
            ioa = iphorb(io)
            ig  = orb_gindex(is,ioa)
            rci = rcut(is,ioa)

            ! Find if orbital is within range
            within = .false.
            do ko = 1, ndftuproj
              dftuidx = spp%pjdftu_index(ko)
              pp     => spp%pjdftu(dftuidx)
              if ( rci + pp%cutoff > rki ) within = .true.
            enddo
            if ( .not. within ) cycle

            ! Find overlap between neighbour orbitals and DFT+U projectors
            ! Check maxno - if too small then increase array sizes
            if ( nno == maxno ) then
              maxno = maxno + 10
              call realloc_arrays( maxno, maxdftu, .true., iano, iono, xno, &
                                   Ski, grSki )
            endif

            nno = nno + 1
            ! The nno-eme neighbour orbital of the DFT+U projector is io,
            ! where io runs between 1 and the total number of orbitals in the
            ! supercell. That orbital belongs to atom ia.
            iono(nno) = io
            iano(nno) = ia

            ! The relative position between the center of the DFT+U projector
            ! and the center of the nno-eme neighbour orbital is xno.
            xno(1:3,nno) = xki(1:3,ina)

            ! Here we compute the overlap between a DFT+U projector and a
            ! neighbour atomic orbital
            do ko = 1, ndftuproj
              Ski(ko,nno)       = 0.0_dp
              grSki(1:3,ko,nno) = 0.0_dp

              do ipr = 1, npri
                ccoef_i = cont_coef(ia, ioa, ipr)
                Ski(ko,nno)       = Ski(ko,nno) + ccoef_i * pSki(ipr,ko)
                grSki(1:3,ko,nno) = grSki(1:3,ko,nno) &
                                    + ccoef_i * pgrSki(1:3,ipr,ko)
              enddo
            enddo
          enddo       ! End loop on neighbour orbitals

          deallocate( pgrSki, pSki )
        enddo         ! End loop on neighbour atoms

        ! Loop on neighbour orbitals
        do ino = 1,nno
          io = iono(ino)
          ia = iano(ino)

          ! Only atoms in the unit cell
          if ( ia > nua ) cycle

          ! Only local orbitals
          call GlobalToLocalOrb(io,Node,Nodes,iio)
          if ( iio < 1 ) cycle

          ! Scatter filter and density matrix row of orbital io
          do j = 1, numd(iio)
            ind = listdptr(iio) + j
            jo  = listd(ind)
            listed(jo) = .true.

            do ispin = 1, nspin
              Di(jo,ispin) = Di(jo,ispin) + Dscf(ind,ispin)
            enddo
          enddo

          ! Find matrix elements with other neighbour orbitals
          do jno = 1,nno
            jo = iono(jno)
            ja = iano(jno)

            if ( .not. listed(jo) ) cycle

            ! Loop on DFT+U projectors
            do ko = 1, ndftuproj
              Sik = Ski(ko,ino)

              do ikb = 1, ndftuproj
                Sjk = Ski(ikb,jno)

                do ispin = 1, nspin
                  Dij = Di(jo,ispin)
                  occu(ko,ikb,kua,ispin) = occu(ko,ikb,kua,ispin) + &
                                           Dij * Sik * &
                                           Sjk / ( 3.0_dp - dble(nspin) )
                enddo
              enddo
            enddo
          enddo

          ! Restore Di and listed
          do j = 1, numh(iio)
            jo = listh(listhptr(iio)+j)
            listed(jo) = .false.
            do ispin=1,nspin
              Di(jo,ispin) = 0.0_dp
            enddo
          enddo
        enddo            ! End loop on neighbour orbitals (ino)
      enddo              ! End of the loop on atoms with DFT+U projectors

#ifdef MPI
      ! Global reduction of occupation
      call re_alloc( buffer1, 1, maxdftu, 1, maxdftu, 'buffer1', 'hubbard_cont' )
      do ka = 1, nua
        is = isa(ka)
        spp => species(is)

        ndftuproj = spp%nprojsdftu
        if( ndftuproj == 0 ) cycle

        do ispin = 1, nspin
          call globalize_sum( occu(1:ndftuproj,1:ndftuproj,ka,ispin), &
                               buffer1(1:ndftuproj,1:ndftuproj) )
          occu(1:ndftuproj,1:ndftuproj,ka,ispin) = &
              buffer1(1:ndftuproj,1:ndftuproj)
        enddo
      enddo
      call de_alloc( buffer1, 'buffer1', 'hubbard_cont' )
#endif

      DFTU_dPop = 0.0_dp
      do ka = 1, nua
        is = isa(ka)
        spp => species(is)
        ndftuproj = spp%nprojsdftu
        if ( ndftuproj == 0 ) cycle

        oc = 0.0_dp
        if ( dftu_shift .and. (Node == 0) ) then
          write(6,*) 'hubbard_cont: projector occupations'
          write(6,*) 'hubbard_cont: atom, species: ', ka, is
        endif

        do ko  = 1, ndftuproj
          do ikb = 1, ndftuproj
            if ( dftu_shift .and. (Node == 0) ) write(6,'(2i4,2f12.5)') &
              ko, ikb, ( occu(ko,ikb,ka,ispin), ispin = 1, nspin )

            do ispin = 1, nspin
              dn = occu(ko,ikb,ka,ispin) - occu_old(ko,ikb,ka,ispin)
              DFTU_dPop = max( DFTU_dPop, dabs(dn) )
            enddo
          enddo

          if ( .not. dftu_shift ) cycle
          do ispin = 1 , nspin
            oc(ispin) = oc(ispin) + occu(ko,ko,ka,ispin)
          enddo
        enddo
        if ( dftu_shift .and. Node == 0 ) &
          write(6,'(a,/,a,3f12.6)') 'hubbard_cont: Total projector shell', &
                'Occupations: ', ( oc(ispin), ispin = 1, nspin ), sum(oc)
      enddo

      if ( Node == 0 ) write(6,'(a,f12.6)') &
       'hubbard_cont: maximum change in local occup.', DFTU_dPop

      pop_conv = ( DFTU_dPop < dtol_dftupop )
      if ( .not. pop_conv ) occu_old = occu

      ! Recalculate hamlitionian terms.
      if ( (.not. pop_conv) .or. first .or. &
                          (.not. matrix_elements_only) ) then
        if ( Node == 0 ) then
          if ( matrix_elements_only ) then
            write(6,'(a)') 'hubbard_cont: recalculating Hamiltonian'
          else
            write(6,'(a)') 'hubbard_cont: recalculating Hamiltonian and forces'
          endif
        endif
        Hdftu = 0.0_dp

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
            ia   = iana(ina)
            is   = isa(ia)
            npri = noprims(is)
            rki  = sqrt(r2ki(ina))

            allocate( pgrSki(3, npri, ndftuproj), pSki(npri, ndftuproj)  )
            pSki   = 0.0_dp
            pgrSki = 0.0_dp

            do ko  = 1, ndftuproj
              dftuidx = spp%pjdftu_index(ko)
              pp => spp%pjdftu(dftuidx)
              rci = pp%cutoff

              do ipr = 1, npri
                if ( rki > (rci + rcut(is,ipr)) ) cycle
                ig = orb_gindex(is,ipr)
                kg = dftu_gindex(ks,ko)

                call new_MATEL( 'S', kg, ig, xki(1:3,ina), Ski_t, grSki_t )
                pSki(ipr,ko)       = Ski_t
                pgrSki(1:3,ipr,ko) = grSki_t(1:3)
              enddo
            enddo

            do io = lasto(ia-1)+1, lasto(ia)
              ! Only calculate if needed locally
              if ( .not. listedall(io) ) cycle
                ioa = iphorb(io)
                ig  = orb_gindex(is,ioa)
                rci = rcut_contracted(is)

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
                  call realloc_arrays( maxno, maxdftu, .true., iano, iono, &
                                       xno, Ski, grSki )
                endif

                nno = nno + 1
                iono(nno) = io
                iano(nno) = ia
                xno(1:3,nno) = xki(1:3,ina)

                do ko = 1, ndftuproj
                  Ski(ko,nno)       = 0.0_dp
                  grSki(1:3,ko,nno) = 0.0_dp

                  do ipr = 1, npri
                    ccoef_i = cont_coef(ia, ioa, ipr)
                    Ski(ko,nno)       = Ski(ko,nno) + ccoef_i * pSki(ipr,ko)
                    grSki(1:3,ko,nno) = grSki(1:3,ko,nno) &
                                       + ccoef_i * pgrSki(1:3,ipr,ko)
                  enddo
                enddo
              enddo       ! end loop on neighbour orbitals

              deallocate( pSki, pgrSki )
            enddo         ! end loop on neighbour atoms

            ! Loop on neighbour orbitals
            do ino = 1,nno
              io = iono(ino)
              ia = iano(ino)

              ! Only atoms in the unit cell
              if ( ia > nua ) cycle

              ! Only local orbitals
              call GlobalToLocalOrb(io,Node,Nodes,iio)
              if ( iio < 1 ) cycle

              ! Scatter filter/density matrix row of orbital io
              do j = 1,numd(iio)
                ind = listdptr(iio)+j
                jo  = listd(ind)
                listed(jo) = .true.
                do ispin = 1, nspin
                   Di(jo,ispin) = Di(jo,ispin) + Dscf(ind,ispin)
                enddo
              enddo

              ! Find matrix elements with other neighbour orbitals
              do jno = 1,nno
                jo = iono(jno)
                ja = iano(jno)

                if ( listed(jo) ) then
                  ! Loop on DFT+U projectors
                  do ko = 1, ndftuproj
                    lko      = spp%pjdftu_l(ko)
                    nprin_ko = spp%pjdftu_n(ko)
                    dftuidx  = spp%pjdftu_index(ko)
                    Ueff     = spp%pjdftunl_U(dftuidx) -spp%pjdftunl_J(dftuidx)

                    if ( dftu_shift ) Ueff = 2.0_dp * Ueff
                    Sik = Ski(ko,ino)
                    Sjk = Ski(ko,jno)
                    do ispin = 1, nspin
                      Vi(jo,ispin) = Vi(jo,ispin) + 0.5_dp * Sik * Sjk * Ueff
                      Dij  = Di(jo,ispin)
                      Cijk = Ueff * Dij * Sjk

                      if ( .not. matrix_elements_only ) then
                        do ix = 1, 3
                          fik = Cijk * grSki(ix,ko,ino)
                          fa(ix,ia)  = fa(ix,ia)  - fik
                          fa(ix,kua) = fa(ix,kua) + fik
                          do jx = 1, 3
                            stress(jx,ix) = stress(jx,ix) + &
                                            xno(jx,ino) * fik / volume
                          enddo
                        enddo
                      endif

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

                        if ( matrix_elements_only ) cycle
                        do ix = 1, 3
                          fik = -2.0_dp * Dij * Cijk * grSki(ix,ko,ino)
                          fa(ix,ia)  = fa(ix,ia)  - fik
                          fa(ix,kua) = fa(ix,kua) + fik

                          do jx = 1, 3
                            stress(jx,ix) = stress(jx,ix) + xno(jx,ino) &
                                                          * fik / volume
                          enddo
                        enddo
                      enddo

                    enddo   ! Enddo ispin
                  enddo     ! Enddo ko, on DFT+U projectors
                endif       ! Endif if the orbital jo is listed
              enddo         ! Enddo on neighbour orbitals jno

              ! Add to Hdftu and restore Di, Vi and listed
              do j = 1,numh(iio)
                ind = listhptr(iio)+j
                jo  = listh(ind)
                do ispin = 1, nspin
                  Hdftu(ind,ispin) = Hdftu(ind,ispin) + Vi(jo,ispin)
                  Vi(jo,ispin) = 0.0_dp
                  Di(jo,ispin) = 0.0_dp
                enddo
                listed(jo) = .false.
              enddo
            enddo ! ino = 1, nno
        enddo   ! enddo loop on orbitals with DFT+U projectors (ka=1,na)
      endif ! recalc hamiltonian terms
    endif ! OCCUPATIONS

    if ( DFTU_pop_iter > 0 ) then ! add terms to H
      ! Add the Hamiltonian elements and calculate energy
      do iio = 1, no_l
      do j   = 1, numh(iio)
        ind = listhptr(iio) + j

        do ispin = 1, nspin
          Edftu = Edftu + 0.5_dp * Hdftu(ind,ispin) * Dscf(ind,ispin)
          H(ind,ispin) = H(ind,ispin) + Hdftu(ind,ispin)
        enddo
      enddo
      enddo

      do ia = 1,nua
        is = isa(ia)
        spp => species(is)
        ndftuproj = spp%nprojsdftu

        if ( ndftuproj < 1 ) cycle
        do ispin = 1, nspin
        do ko = 1 , ndftuproj
          dftuidx = spp%pjdftu_index(ko)
          Ueff    = spp%pjdftunl_U(dftuidx) - &
                    spp%pjdftunl_J(dftuidx)
          if ( dftu_shift ) Ueff = 2.0_dp * Ueff
          DEdftu = DEdftu + 0.25_dp * ( 3.0_dp - dble(nspin) ) * Ueff * &
                                        occu(ko,ko,ia,ispin)
        enddo
        enddo
      enddo
    endif

    call de_alloc( grSki    , 'grSki' )
    call de_alloc( Ski      , 'Ski' )
    call de_alloc( xno      , 'xno' )
    call de_alloc( iono     , 'iono' )
    call de_alloc( iano     , 'iano' )
    call de_alloc( listedall, 'listedall' )
    call de_alloc( listed   , 'listed' )
    call de_alloc( Vi       , 'Vi' )
    call de_alloc( Di       , 'Di' )

    call timer( 'hubbard_cont', 2 )
  end subroutine hubbard_cont

  subroutine realloc_arrays( mNO, mDFTU, copyarr, iano, iono, xno, &
                             Ski, grSki )
    !! Reallocates calculation arrays within main loop.
    use alloc    , only : re_alloc
    use precision, only : dp
    implicit none
    integer          , intent(in)    :: mNO
      !! Maximum number of basis orbitals overlapping a projector.
    integer          , intent(in)    :: mDFTU
      !! Maximum number of DFTU projectors.
    logical          , intent(in)    :: copyarr
      !! Whether we should copy array contents when reallocating.
    integer , pointer, intent(inout) :: iano(:)
      !! Atom that owns the nth-orbital neighbouring a projector.
    integer , pointer, intent(inout) :: iono(:)
      !! Index of the nth-orbital neighbouring a projector.
    real(dp), pointer, intent(inout) :: xno(:,:)
      !! Relative center between projector and neighbouring orbital.
    real(dp), pointer, intent(inout) :: Ski(:,:)
      !! Overlap.
    real(dp), pointer, intent(inout) :: grSki(:,:,:)
      !! Overlap gradient.

    call re_alloc( iano , 1,   mNO, 'iano', 'hubbard_cont', copyarr )
    call re_alloc( iono , 1,   mNO, 'iono', 'hubbard_cont', copyarr )
    call re_alloc( xno  , 1,     3, 1, mNO, 'xno', 'hubbard_cont', copyarr )
    call re_alloc( Ski  , 1, mDFTU, 1, mNO, 'Ski', 'hubbard_cont', copyarr )
    call re_alloc( grSki, 1,     3, 1, mDFTU, 1, mNO, 'grSki', &
                   'hubbard_cont', copyarr )
  end subroutine realloc_arrays
end module dftu_cont

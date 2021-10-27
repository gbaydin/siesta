!
! Copyright (C) 1996-2016       The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module dhscf_primit_m
  !! Calculates the grid contributions to the primitive H matrix.
  !!   This module is an adaptation of the dhscf module for calculations
  !! within the primitive space. These routines are called AFTER the
  !! SCF is done, so most of the setup and calculations are already done
  !! previously.
  !!   To facilitate the communication among dhscf_init and dhscf,
  !! some arrays that hold data which do not change during the SCF loop
  !! have been made into module variables. Some others are scratch,
  !! such as nmpl, or ntpl.

  implicit none
  private
  public :: dhscf_primit_init
  public :: dhscf_primit

contains

  subroutine dhscf_primit_init( nprimtot, numhpr, listhptrpr, listhpr )
    !! This subroutine only works under multiple CPU parallel schemes.
    !! It just calls the proper setup for grid-to-matrix routines in
    !! meshdscf_prim.
    ! Input:
    !   nprimtot     : Number of primitives in supercell.
    !   numhpr(*)    : Number of non-zero terms in each row of a matrix.
    !   listhptrpr(*): Pointer to the start of a given row in a matrix.
    !   listhpr(*)   : Original orbital index (j) for a given matrix element.
    !
    use alloc        , only : re_alloc, de_alloc
    use atmfuncs     , only : rcut
    use m_dhscf      , only : nml, nmpl, ntml, ntpl, xc_setup
    use meshsubs     , only : PrimOnMesh, distriPrimOnMesh
    use meshdscf_prim, only : CreateLocalDscfPointers_pr
    use moreMeshSubs , only : distMeshData, UNIFORM, QUADRATIC, KEEP, &
                              setMeshDistr
    use parallel     , only : Nodes
    use precision    , only : dp

    implicit none
    integer, intent(in) :: nprimtot
      !! Number of primitives in supercell.
    integer, intent(in) :: numhpr(*)
      !! Number of non-zero terms in each row of a matrix.
    integer, intent(in) :: listhptrpr(*)
      !! Pointer to the start of a given row in a matrix.
    integer, intent(in) :: listhpr(*)
      !! Original orbital index (column index j) for a given matrix element.

    if ( nodes < 2 ) return
    call timer( 'DHSCF_Init_Prim', 1 )

    call setMeshDistr( QUADRATIC, nml, nmpl, ntml, ntpl )
    call CreateLocalDscfPointers_pr( nmpl, nprimtot, numhpr, listhptrpr, &
                                    listhpr )

    call setMeshDistr( UNIFORM, nml, nmpl, ntml, ntpl )

    call timer( 'DHSCF_Init_Prim', 2 )

  end subroutine dhscf_primit_init

  subroutine dhscf_primit( nspin, norb, iaorb, iphorb, nuo, nuotot, nprim,   &
                          iaprim, iprimit, nupr, nuprtot, nua, na, isa, xa, &
                          ntm, maxnd, numd, listdptr, listd, Dscf, maxnh,   &
                          numh, listhptr, listh, Hmat, use_rhog )

    ! Calculates the self-consistent field contributions to Hamiltonian matrix.
    ! Based on dhscf.
    !
    ! Input :
    !  integer nspin           : Number of different spin polarisations, namely:
    !                            nspin=1 => Unpolarized, nspin=2 => polarized
    !                            nspin=4 => Noncollinear spin or spin-orbit.
    !  integer norb            : Total number of basis orbitals in supercell.
    !  integer iaorb(norb)     : Atom to which each orbital belongs.
    !  integer iphorb(norb)    : Orbital index (within atom) of each orbital.
    !  integer nuo             : Number of orbitals in a unit cell in this node.
    !  integer nuotot          : Number of orbitals in a unit cell.
    !  integer nprim           : Total number of primitive orbitals in supercell.
    !  integer iaprim(prim)    : Atom to which each primitive orbital belongs.
    !  integer iprimit(prim)   : Primitive index (within atom) of each primitive.
    !  integer nupr            : Number of primitives in a unit cell in this node.
    !  integer nuprtot         : Number of primitives in a unit cell.
    !  integer nua             : Number of atoms in unit cell.
    !  integer na              : Number of atoms in supercell.
    !  integer isa(na)         : Species index of all atoms in supercell.
    !  real*8  xa(3,na)        : Atomic positions of all atoms in supercell.
    !  integer ntm(3)          : Number of mesh divisions of each cell vector,
    !                            including subgrid.
    !  integer maxnd           : First dimension of listd and Dscf.
    !  integer numd(nuo)       : Number of nonzero density-matrix elements for
    !                            each matrix row.
    !  integer listdptr(nuo)   : Pointer to start of rows of density-matrix.
    !  integer listd(maxnd)    : Nonzero-density-matrix-element column indexes for
    !                            each matrix row.
    !  real*8  Dscf(maxnd,spin): SCF density-matrix elements.
    !  integer maxnh           : First dimension of listh and Hmat.
    !  integer numh(nupr)      : Number of nonzero Hamiltonian-matrix elements for
    !                            each matrix row.
    !  integer listhptr(nupr)  : Pointer to start of rows of Hamiltonian-matrix.
    !  integer listh(maxnh)    : Nonzero-Hamiltonian-matrix-element column index for
    !                            each matrix row.
    !  real*8  Hmat(maxnh,spin): Hamiltonian matrix in sparse form, to which are
    !                            added the matrix elements <ORB_I | DV | ORB_J>,
    !                            where:
    !                             DV = Vna + Vxc(SCF) + Vhartree(RhoSCF-RhoHarris)
    use alloc           , only : re_alloc, de_alloc
    use dipole_m        , only : get_field_from_dipole, SLABDIPOLECORR, &
                                SLABDIPOLECORR_NONE
    use iogrid_netcdf   , only : read_grid_netcdf
    use m_charge_add    , only : charge_add
    use m_dhscf         , only : rhopcc, rhoatm, Vna, npcc, nmpl, ntpl, dvol, &
                                ntml, nml, use_bsc_cellxc, cell
    use m_dipol         , only : dipol
    use m_doping_uniform, only : doping_active, doping_uniform
    use m_efield        , only : add_potential_from_field, acting_efield, &
                                user_specified_field
    use m_hartree_add   , only : hartree_add
    use m_rhoofd        , only : rhoofd
    use m_rhoofdsp      , only : rhoofdsp
    use m_rhofft        , only : rhofft, FORWARD, BACKWARD
    use m_rhog          , only : rhog_in
    use m_spin          , only : spin, Spiral, qSpiral
    use m_ts_global_vars, only : TSmode, TSrun
    use m_ts_hartree    , only : ts_hartree_fix
    use m_ts_options    , only : IsVolt
    use m_ts_voltage    , only : ts_voltage
    use vmat_primit_m   , only : vmat_primit, vmatsp_primit
    use mesh            , only : nsm, meshLim
    use moreMeshSubs    , only : setMeshDistr, distMeshData, UNIFORM, LINEAR, &
                                QUADRATIC, TO_SEQUENTIAL, TO_CLUSTER, KEEP
    use parallel        , only : Nodes
    use precision       , only : dp, grid_p
    use siesta_options  , only : read_charge_cdf, read_deformation_charge_cdf
    use gridXC, only : cellXC=>gridxc_cellXC       ! Finds xc energy and potential
    use sys             , only : die
#ifdef MPI
    use mpi_siesta
#endif

    implicit none
    integer , intent(in)    :: nspin
      !! Number of different spin components.
    integer , intent(in)    :: norb
      !! Total number of basis orbitals in supercell.
    integer , intent(in)    :: iaorb(norb)
      !! Atom to which each orbital belongs.
    integer , intent(in)    :: iphorb(norb)
      !! Orbital index (within atom) of each orbital.
    integer , intent(in)    :: nuo
      !! Number of orbitals in a unit cell in this node.
    integer , intent(in)    :: nuotot
      !! Number of orbitals in a unit cell.
    integer , intent(in)    :: nprim
      !! Total number of primitive orbitals in supercell.
    integer , intent(in)    :: iaprim(nprim)
      !! Atom to which each primitive orbital belongs.
    integer , intent(in)    :: iprimit(nprim)
      !! Primitive index (within atom) of each primitive.
    integer , intent(in)    :: nupr
      !! Number of primitives in a unit cell in this node.
    integer , intent(in)    :: nuprtot
      !! Number of primitives in a unit cell.
    integer , intent(in)    :: nua
      !! Number of atoms in unit cell.
    integer , intent(in)    :: na
      !! Number of atoms in supercell.
    integer , intent(in)    :: isa(na)
      !! Species index of all atoms in supercell.
    integer , intent(in)    :: ntm(3)
      !! Number of mesh divisions of each cell vector, including subgrid.
    integer , intent(in)    :: maxnd
      !! First dimension of listd and Dscf.
    integer , intent(in)    :: numd(nuo)
      !! Number of nonzero density-matrix elements for each matrix row.
    integer , intent(in)    :: listdptr(nuo)
      !! Pointer to start of rows of density-matrix.
    integer , intent(in)    :: listd(maxnd)
      !! Nonzero-density-matrix-element column indexes for each matrix row.
    integer , intent(in)    :: maxnh
      !! First dimension of listh and Hmat.
    integer , intent(in)    :: numh(nupr)
      !! Number of nonzero Hamiltonian-matrix elements for each matrix row.
    integer , intent(in)    :: listhptr(nupr)
      !!  Pointer to start of rows of Hamiltonian-matrix.
    integer , intent(in)    :: listh(maxnh)
      !! Nonzero-Hamiltonian-matrix-element column index for each matrix row.     
    logical , intent(in)    :: use_rhog
      !! Whether we are doing charge-mixing.
    real(dp), intent(in)    :: Dscf(:,:)
      !! SCF density-matrix elements.
    real(dp), intent(in)    :: xa(3,na)
      !! Atomic positions of all atoms in supercell.
    real(dp), intent(inout) :: Hmat(:,:)
      !! Hamiltonian matrix in sparse form, to which are added the matrix
      !! elements <ORB_I | DV | ORB_J>.

    ! Routines called internally:
    !   cellxc(...)  : Finds total exch-corr energy and potential.
    !   doping(...)  : Adds a background charge for doped systems.
    !   poison(...)  : Solves Poisson equation.
    !   rhoofd(...)  : Calculates SCF electron density in the mesh.
    !   rhoofdsp(...): Calculates SCF electron density in the mesh for a spiral
    !                  arrangement of spins.
    !   timer(...)   : Calculates CPU times.
    !   vmat(...)    : Adds matrix elements of SCF potential
    !   vmatsp(...)  : Adds matrix elements of SCF potential for a spiral
    !                  arrangement of spins.
    ! Internal variables and arrays:
    !   cell(3,3)   : Auxiliary lattice vectors (same as ucell).
    !   DEc         : Auxiliary variable to call cellxc.
    !   DEx         : Auxiliary variable to call cellxc.
    !   dvol        : Mesh-cell volume.
    !   field(3)    : External electric field.
    !   ia          : Atom index.
    !   io          : Orbital index.
    !   ip          : Point index.
    !   is          : Species index.
    !   ispin       : Spin index.
    !   myBox(2,3)  : My processor's mesh box.
    !   npcc        : Partial core corrections? (0=no, 1=yes)
    !   nsd         : Number of diagonal spin values (1 or 2).
    !   ntpl        : Number of mesh Total Points in unit cell locally.
    !   rhoatm(ntpl): Harris electron density.
    !   rhopcc(ntpl): Partial-core-correction density for xc.
    !   DRho(ntpl)  : Selfconsistent electron density difference.
    !   rhotot      : Total density at one point.
    !   Vaux(ntpl)  : Auxiliary potential array.
    !   Vna(ntpl)   : Sum of neutral-atom potentials.
    !   Vscf(ntpl)  : Hartree potential of selfconsistent density.
    integer      :: ip, ispin, nsd
    real(dp)     :: DEc, DEx, rhotot, Ex, Ec
    external     :: poison, timer, bsc_cellxc
    real(grid_p) :: rnsd

    real(grid_p), pointer :: Vscf(:,:), Vaux(:), Vscf_par(:,:), &
                            DRho(:,:), DRho_par(:,:), fsrc(:), fdst(:)
    ! Dummy arrays for bsc_cellxc call
    real(grid_p)          :: aux3(3,1), dummy_DVxcdn(1,1,1)
    real(grid_p), pointer :: Vscf_gga(:,:), DRho_gga(:,:)

    ! Interface to JMS's SiestaXC and dummies
    integer  :: myBox(2,3)
    real(dp) :: stress_dumm(3,3), dummy_e, field(3)

    if ( spin%H /= size(Dscf,dim=2) ) &
      call die('Spin components is not equal to options.')

    ! At the end of DHSCF_INIT, and also at the end of any previous
    ! call to dhscf, we were in the UNIFORM distribution
    ! Rhoatm, Rhopcc and Vna were in UNIFORM dist, sequential form
    ! The index array endpht was in the QUADRATIC distribution

#ifdef _TRACE_
    call MPI_Barrier( MPI_Comm_World, MPIerror )
    call MPItrace_restart( )
#endif
    call timer( 'DHSCF_Primit', 1 )

    call timer( 'DRho_primit1', 1 )
    nullify( Vscf, Vscf_par, DRho, DRho_par, Vaux )
    nullify( Vscf, DRho, DRho_par, Vaux )
    nullify( Vscf_gga, DRho_gga )

    ! Allocate memory for DRho using the UNIFORM data distribution
    call re_alloc( DRho, 1, ntpl, 1, nspin, 'DRho','dhscf_primit' )

    ! Find number of diagonal spin values
    nsd  = min( nspin, 2 )
    rnsd = 1._grid_p / nsd

    ! Find SCF electron density at mesh points. Store it in array DRho
    ! The reading routine works in the uniform distribution, in
    ! sequential form.
    if (use_rhog) then ! fourier transform back into drho
      call rhofft( cell, ntml(1), ntml(2), ntml(3), ntm, nspin, DRho, rhog_in, &
                  BACKWARD )

    else if (read_charge_cdf) then
      call read_grid_netcdf( ntm(1:3), nspin, ntpl, DRho, "Rho" )
      read_charge_cdf = .false.

    else if (read_deformation_charge_cdf) then
      call read_grid_netcdf( ntm(1:3), nspin, ntpl, DRho, "DeltaRho" )

      do ispin = 1, nsd ! Add to diagonal components only
        do ip  = 1, ntpl
          ! Rhoatm and Drho are in sequential mode
          DRho(ip,ispin) = DRho(ip,ispin) + rhoatm(ip) * rnsd
        enddo
      enddo
      read_deformation_charge_cdf = .false.
    else
      ! Set the QUADRATIC distribution and allocate memory for DRho_par
      ! since the construction of the density from the DM and orbital
      ! data needs that distribution
      if ( nodes > 1 ) then
        call setMeshDistr( QUADRATIC, nml, nmpl, ntml, ntpl )
      endif
      call re_alloc( DRho_par, 1, ntpl, 1, nspin, 'DRho_par','dhscf_primit' )

      if ( Spiral ) then
        call rhoofdsp( norb, nml, nmpl, maxnd, numd, listdptr, listd, nspin,   &
                      Dscf, DRho_par, nuo, nuotot, iaorb, iphorb, isa, qspiral )
      else
        call rhoofd( norb, nmpl, maxnd, numd, listdptr, listd, nspin, &
                     Dscf, DRho_par, nuo, nuotot, iaorb, iphorb, isa )
      endif
      ! DRHO_par is here in QUADRATIC, clustered form

      ! Set the UNIFORM distribution again and copy DRho to it
      if ( nodes > 1 ) call setMeshDistr( UNIFORM, nml, nmpl, ntml, ntpl )

      do ispin = 1, nspin
        fsrc => DRho_par(:,ispin)
        fdst => DRho(:,ispin)

        ! Sequential to be able to write it out
        ! if nodes==1, this call will just reorder
        call distMeshData( QUADRATIC, fsrc, UNIFORM, fdst, TO_SEQUENTIAL )
      enddo
      call de_alloc( DRho_par, 'DRho_par','dhscf_primit' )
    endif

    ! Proper place to integrate Hirshfeld and Voronoi code,
    ! since we have just computed rhoatm and Rho.
    ! Find difference between selfconsistent and atomic densities
    ! Both DRho and rhoatm are using a UNIFORM, sequential form
!$OMP parallel default(shared), private(ispin,ip)
    do ispin = 1, nsd
!$OMP do
      do ip = 1, ntpl
        DRho(ip,ispin) = DRho(ip,ispin) - rhoatm(ip) * rnsd
      enddo
!$OMP end do nowait
    enddo
!$OMP end parallel

    ! Transform spin density into sum and difference
    if ( nsd == 2 ) then
!$OMP parallel do default(shared), private(rhotot,ip)
      do ip = 1,ntpl
        rhotot     = DRho(ip,1) + DRho(ip,2)
        DRho(ip,2) = DRho(ip,2) - DRho(ip,1)
        DRho(ip,1) = rhotot
      enddo
!$OMP end parallel do
    endif
    call timer( 'DRho_primit1', 2 )
    call timer( 'DRho_primit2', 1 )

    ! Add a background charge to neutralize the net charge, to
    ! model doped systems. It only adds the charge at points
    ! where there are atoms (i.e., not in vacuum).
    ! First, call with 'task=0' to add background charge
    if (doping_active) &
        call doping_uniform( cell, ntpl, 0, DRho(:,1), rhoatm )

    ! Add doping in cell (from ChargeGeometries/Geometry.Charge)
    ! Note that this routine will return immediately if no dopant is present
    call charge_add( '+', cell, ntpl, DRho(:,1) )


    ! Find Hartree potential of DRho = rhoscf-rhoatm. Store it in Vaux
    ! Solve Poisson's equation
    call re_alloc( Vaux, 1, ntpl, 'Vaux', 'dhscf_primit' )
    call poison( cell, ntml(1), ntml(2), ntml(3), ntm, DRho, dummy_e, Vaux, &
                stress_dumm, nsm )

    ! Vscf is in the UNIFORM, sequential form, and only using the first
    ! spin index. We require that even the SIESTA potential is "fixed"
    ! NOTE, this will only do something if TS.Hartree.Fix is set
    call ts_hartree_fix( ntm, ntml, Vaux )

    ! Call doping with 'task=1' to remove background charge added previously
    ! The extra charge thus only affects the Hartree energy and potential.
    if ( doping_active ) &
       call doping_uniform( cell, ntpl, 1, DRho(:,1), rhoatm )

    ! Remove doping in cell (from ChargeGeometries/Geometry.Charge)
    ! Note that this routine will return immediately if no dopant is present
    call charge_add( '-', cell, ntpl, DRho(:,1) )

!$OMP parallel do default(shared), private(ip),
    do ip = 1, ntpl
     Vaux(ip) = Vaux(ip) + Vna(ip)
   enddo
!$OMP end parallel do
    ! Add potential from external electric field (if present)
    if ( acting_efield ) then

      select case ( SLABDIPOLECORR )
      case ( SLABDIPOLECORR_NONE )
        ! No dipole correction
        field(:) = 0._dp

      case default
        ! some kind of dipole correction
        field(:) = get_field_from_dipole(dipol, cell)

      end select

      ! Add the external electric field
      field(:) = field(:) + user_specified_field(:)

      ! This routine expects a sequential array, but it is distribution-blind
      ! Note that we do not need to specify a center, since we *just* need the
      ! saw-tooth to be located in the vacuum region (beyond orbitals)
      call add_potential_from_field( field, cell, nua, isa, xa, ntm, ntml, &
                                     nsm, Vaux )

    endif

    ! Transiesta: add the potential corresponding to the (possible)
    !   voltage-drop. note that ts_voltage is not sharing the reord
    !   with efield since we should not encounter both at the same time.
    ! This routine expects a sequential array, in whatever distribution
    if (TSmode .and. IsVolt .and. TSrun) call ts_voltage(cell, ntm, ntml, Vaux )

    ! Add potential from user defined geometries (if present)
    call hartree_add( cell, ntpl, Vaux )

    ! Get back spin density from sum and difference
    if (nsd == 2) then
!$OMP parallel do default(shared), private(ip,rhotot)
      do ip = 1, ntpl
        rhotot     = DRho(ip,1)
        DRho(ip,1) = 0.5_dp * (rhotot - DRho(ip,2))
        DRho(ip,2) = 0.5_dp * (rhotot + DRho(ip,2))
      enddo
!$OMP end parallel do
    endif

    ! Exchange-correlation energy
    call re_alloc( Vscf, 1, ntpl, 1, nspin, 'Vscf', 'dhscf_primit' )

    if (npcc == 1) then
!$OMP parallel default(shared), private(ip,ispin)
      do ispin = 1, nsd
!$OMP do
        do ip = 1 , ntpl
          DRho(ip,ispin) = DRho(ip,ispin) + (rhopcc(ip) + rhoatm(ip)) * rnsd
        enddo
!$OMP end do nowait
      enddo
!$OMP end parallel
    else
!$OMP parallel default(shared), private(ip,ispin)
      do ispin = 1, nsd
!$OMP do
        do ip = 1, ntpl
         DRho(ip,ispin) = DRho(ip,ispin) + rhoatm(ip) * rnsd
        enddo
!$OMP end do nowait
      enddo
!$OMP end parallel
    endif

    call timer( 'DRho_primit2', 2 )
    call timer( "XC_prim", 1 )
    ! Everything now is in UNIFORM, sequential form
    ! Switch to "zero/not-zero rho" distribution (miscalled 'LINEAR')
    if ( nodes > 1 ) then
      call setMeshDistr( LINEAR, nml, nmpl, ntml, ntpl )
    endif

    call re_alloc( Vscf_gga, 1, ntpl, 1, nspin, 'Vscf_gga', 'dhscf_primit' )
    call re_alloc( DRho_gga, 1, ntpl, 1, nspin, 'DRho_gga', 'dhscf_primit' )

    ! Redistribute all spin densities
    do ispin = 1, nspin
      fsrc => DRho(:,ispin)
      fdst => DRho_gga(:,ispin)
      call distMeshData( UNIFORM, fsrc, LINEAR, fdst, KEEP )
    enddo

    if (use_bsc_cellxc) then
      call timer( "BSC-CellXC_p", 1 )
      call bsc_cellxc( 0, 0, cell, ntml, ntml, ntpl, 0, aux3, nspin, DRho_gga,&
                      Ex, Ec, DEx, DEc, Vscf_gga, dummy_DVxcdn, stress_dumm )
      call timer( "BSC-CellXC_p", 2 )
    else
      call timer( "GXC-CellXC_p", 1 )

      ! Note that RG's meshLim is in blocks of nsm points, and 1-based
      myBox(1,:) = (meshLim(1,:) - 1) * nsm + 1
      myBox(2,:) = (meshLim(2,:) - 1) * nsm + nsm

      call cellXC( 0, cell, ntm, myBox(1,1), myBox(2,1), myBox(1,2),    &
                   myBox(2,2), myBox(1,3), myBox(2,3), nspin, DRho_gga, &
                   Ex, Ec, DEx, DEc, stress_dumm, Vscf_gga,             &
                   keep_input_distribution = .true. )
      ! Vscf is still sequential after the call to JMS's cellxc
      call timer( "GXC-CellXC_p", 2 )
    endif  ! use_bsc_cellxc

    ! Go back to uniform distribution
    if (nodes > 1) call setMeshDistr( UNIFORM, nml, nmpl, ntml, ntpl )

    ! Redistribute to the Vxc array
    do ispin = 1, nspin
      fsrc => Vscf_gga(:,ispin)
      fdst => Vscf(:,ispin)
      call distMeshData( LINEAR, fsrc, UNIFORM, fdst, KEEP )
    enddo

    call de_alloc( DRho_gga, 'DRho_gga', 'dhscf_primit' )
    call de_alloc( Vscf_gga, 'Vscf_gga', 'dhscf_primit' )
    call timer( "XC_prim", 2 )

    call timer( 'DscfV_primit', 1 )
    ! Vscf contains only Vxc, and is UNIFORM and sequential. Now we add up the
    ! other contributions to it, at the same time that we get DRho back to
    ! true DeltaRho form.
!$OMP parallel default(shared), private(ip,ispin)
    ! Hartree potential only has diagonal components
    do ispin = 1, nsd
      if ( npcc == 1 ) then
!$OMP do
        do ip = 1, ntpl
          Vscf(ip,ispin) = Vscf(ip,ispin) + Vaux(ip)
        enddo
!$OMP end do
      else
!$OMP do
        do ip = 1, ntpl
          Vscf(ip,ispin) = Vscf(ip,ispin) + Vaux(ip)
        enddo
!$OMP end do
      endif
    enddo
!$OMP end parallel

    ! Find SCF contribution to hamiltonian matrix elements
    if ( nodes > 1 ) call setMeshDistr( QUADRATIC, nml, nmpl, ntml, ntpl )

    ! This is a work array, to which we copy Vscf
    call re_alloc( Vscf_par, 1, ntpl, 1, nspin, 'Vscf_par', 'dhscf_primit' )

    do ispin = 1, nspin
      fsrc => Vscf(:,ispin)
      fdst => Vscf_par(:,ispin)
      call distMeshData( UNIFORM, fsrc, QUADRATIC, fdst, TO_CLUSTER )
    enddo

    if (Spiral) then
      call vmatsp_primit( nprim, nml, nmpl, dvol, nspin, Vscf_par, maxnh,    &
                          numh, listhptr, listh, Hmat, nupr, nuprtot, iaprim,&
                          iprimit, isa, qspiral )
    else
      call vmat_primit( nprim, nmpl, dvol, spin, Vscf_par, maxnh, numh, &
                        listhptr, listh, Hmat, nupr, nuprtot, iaprim,   &
                        iprimit, isa )
    endif
    call timer( 'DscfV_primit', 2 )

    call de_alloc( Vscf_par,  'Vscf_par', 'dhscf_primit' )

    ! Everything back to UNIFORM, sequential
    if ( nodes > 1 ) call setMeshDistr( UNIFORM, nml, nmpl, ntml, ntpl )

    call timer( 'DHSCF_Primit', 2 )

    call de_alloc( Vaux, 'Vaux', 'dhscf_primit' )
    call de_alloc( Vscf, 'Vscf', 'dhscf_primit' )
    call de_alloc( DRho, 'DRho', 'dhscf_primit' )

  end subroutine dhscf_primit

end module dhscf_primit_m

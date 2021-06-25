!
! Copyright (C) 1996-2016       The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!

! There is probably no need to re-setup everything, since we want
! to call this AFTER SCF to get contributions to contraction
! derivatives.


!
!  The old dhscf has been split in two parts: an initialization routine
!  (dhscf_init), which is called after every geometry change but before
!  the main scf loop, and a dhscf proper, which is called at every step
!  of the scf loop
!
!  NOTE that the mesh initialization part is now done *unconditionally*
!  in dhscf_init, i.e, after *every* geometry change, even if the
!  change does not involve a cell change. The reason is to avoid
!  complexity, since now the mesh parallel distributions will depend on
!  the detailed atomic positions even if the cell does not change.
!
!  Besides, the relative cost of a "mesh only" initialization is negligible.
!  The only real observable effect would be a printout of "initmesh" data
!  at every geometry iteration.
!
module m_dhscf_primit

!     To facilitate the communication among dhscf_init and dhscf,
!     some arrays that hold data which do not change during the SCF loop
!     have been made into module variables

!     Some others are scratch, such as nmpl, ntpl, etc

  implicit none
  private
  public :: dhscf_primit_init
  public :: dhscf_primit

 CONTAINS

subroutine dhscf_primit_init( nprims, iaprim, iprimit, isa, nprimtot, numhpr, &
                              listhptrpr, listhpr )
  use alloc        , only : re_alloc, de_alloc
  use atmfuncs     , only : rcut
  use m_dhscf      , only : nml, nmpl, ntml, ntpl, xc_setup
  use meshsubs     , only : PrimOnMesh, distriPrimOnMesh
  use mesh         , only : nmuc
  use meshdscf_prim, only : CreateLocalDscfPointers_pr
  use moreMeshSubs , only : distMeshData, UNIFORM, QUADRATIC, KEEP, &
                             setMeshDistr
  use parallel     , only : Nodes
  use precision    , only : dp

  implicit none
  integer, intent(in) :: nprims
  integer, intent(in) :: iaprim(nprims)
  integer, intent(in) :: iprimit(nprims)
  integer, intent(in) :: isa(*)
  integer, intent(in) :: nprimtot
  integer, intent(in) :: numhpr(*)
  integer, intent(in) :: listhptrpr(*)
  integer, intent(in) :: listhpr(*)

  integer          :: io
  integer, pointer :: numphi(:), numphi_par(:)
  logical          :: need_gradients_in_xc, is_vdw

  call timer( 'DHSCF_Init_Prim', 1 )

  ! Check if we need stencils in cellxc, and detect incompatibility
  ! with Harris forces
  call xc_setup(need_gradients_in_xc, is_vdw)

  ! Compute the number of orbitals on the mesh and recompute the
  ! partions for every processor in order to have a similar load
  ! in each of them.
  nullify( numphi )
  call re_alloc( numphi, 1, nmpl, 'numphi', 'dhscf_primit_init' )

!$OMP parallel do default(shared), private(i)
  do io = 1, nmpl
    numphi(io) = 0
  enddo
!$OMP end parallel do

  if ( nodes > 1 ) call setMeshDistr( UNIFORM, nml, nmpl, ntml, ntpl )
  call distriPrimOnMesh( nmuc, nmpl, nprims, iaprim, iprimit, &
                         isa, numphi, need_gradients_in_xc )

  ! Calculate orbital values on mesh
  ! numphi has already been computed in distriPhiOnMesh
  ! in the UNIFORM distribution
  if ( nodes == 1 ) then
    numphi_par => numphi
  else
    call setMeshDistr( QUADRATIC, nml, nmpl, ntml, ntpl )
    nullify(numphi_par)
    call re_alloc( numphi_par, 1, nmpl, 'numphi_par', 'dhscf_primit_init' )
    call distMeshData( UNIFORM, numphi, QUADRATIC, numphi_par, KEEP )
  endif

  call PrimOnMesh( nmpl, nprims, iaprim, iprimit, isa, numphi_par )

  if ( nodes > 1 ) then
    call CreateLocalDscfPointers_pr( nmpl, nprimtot, numhpr, listhptrpr, &
                                     listhpr )

    call de_alloc( numphi_par, 'numphi_par', 'dhscf_primit_init' )
    call setMeshDistr( UNIFORM, nml, nmpl, ntml, ntpl )
  endif
  call de_alloc( numphi, 'numphi', 'dhscf_primit_init' )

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
!  integer numh(nupr)      : Number of nonzero density-matrix elements for
!                            each matrix row.
!  integer listhptr(nupr)  : Pointer to start of rows of density-matrix
!  integer listh(maxnh)    : Nonzero-density-matrix-element column index for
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
  use m_vmat_primit   , only : vmat_primit, vmatsp_primit
  use mesh            , only : nsm, meshLim
  use moreMeshSubs    , only : setMeshDistr, distMeshData, UNIFORM, LINEAR, &
                               QUADRATIC, TO_SEQUENTIAL, TO_CLUSTER, KEEP
  use parallel        , only : Nodes
  use precision       , only : dp, grid_p
  use siesta_options  , only : read_charge_cdf, read_deformation_charge_cdf
  use siestaXC        , only : cellXC
  use sys             , only : die
#ifdef MPI
  use mpi_siesta
#endif

  implicit none
  integer , intent(in)    :: nspin
  integer , intent(in)    :: norb
  integer , intent(in)    :: iaorb(norb)
  integer , intent(in)    :: iphorb(norb)
  integer , intent(in)    :: nuo
  integer , intent(in)    :: nuotot
  integer , intent(in)    :: nprim
  integer , intent(in)    :: iaprim(nprim)
  integer , intent(in)    :: iprimit(nprim)
  integer , intent(in)    :: nupr
  integer , intent(in)    :: nuprtot
  integer , intent(in)    :: nua
  integer , intent(in)    :: na
  integer , intent(in)    :: isa(na)
  integer , intent(in)    :: ntm(3)
  integer , intent(in)    :: maxnd
  integer , intent(in)    :: numd(nuo)
  integer , intent(in)    :: listdptr(nuo)
  integer , intent(in)    :: listd(maxnd)
  integer , intent(in)    :: maxnh
  integer , intent(in)    :: numh(nupr)
  integer , intent(in)    :: listhptr(nupr)
  integer , intent(in)    :: listh(maxnh)

  logical , intent(in)    :: use_rhog
  real(dp), intent(in)    :: Dscf(:,:)
  real(dp), intent(in)    :: xa(3,na)
  real(dp), intent(inout) :: Hmat(:,:)

!----------------------------------------------------------------------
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
!                  arrangement of spins
!
! Internal variables and arrays:
!   real*8  cell(3,3)   : Auxiliary lattice vectors (same as ucell).
!   real*8  const       : Auxiliary variable (constant within a loop).
!   real*8  DEc         : Auxiliary variable to call cellxc.
!   real*8  DEx         : Auxiliary variable to call cellxc.
!   real*8  dvol        : Mesh-cell volume.
!   real*8  field(3)    : External electric field.
!   integer i           : General-purpose index.
!   integer ia          : Atom index.
!   integer io          : Orbital index.
!   integer ip          : Point index.
!   integer is          : Species index.
!   logical IsDiag      : Is supercell diagonal?
!   integer ispin       : Spin index.
!   integer j           : General-purpose index.
!   integer myBox(2,3)  : My processor's mesh box.
!   integer npcc        : Partial core corrections? (0=no, 1=yes)
!   integer nsd         : Number of diagonal spin values (1 or 2).
!   integer ntpl        : Number of mesh Total Points in unit cell locally.
!   real*4  rhoatm(ntpl): Harris electron density.
!   real*4  rhopcc(ntpl): Partial-core-correction density for xc.
!   real*4  DRho(ntpl)  : Selfconsistent electron density difference.
!   real*8  rhotot      : Total density at one point.
!   real*4  Vaux(ntpl)  : Auxiliary potential array.
!   real*4  Vna(ntpl)   : Sum of neutral-atom potentials.
!   real*4  Vscf(ntpl)  : Hartree potential of selfconsistent density.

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
      call rhoofdsp( norb, nml, nmpl, maxnd, numd, listdptr, listd, nspin,    &
                     Dscf, DRho_par, nuo, nuotot, iaorb, iphorb, isa, qspiral )
    else
      call rhoofd( norb, nmpl, maxnd, numd, listdptr, listd, nspin, Dscf, &
                   DRho_par, nuo, nuotot, iaorb, iphorb, isa )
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

  ! Add a background charge to neutralize the net charge, to
  ! model doped systems. It only adds the charge at points
  ! where there are atoms (i.e., not in vacuum).
  ! First, call with 'task=0' to add background charge
  if (doping_active) call doping_uniform( cell, ntpl, 0, DRho(:,1), rhoatm)

  ! Add doping in cell (from ChargeGeometries/Geometry.Charge)
  ! Note that this routine will return immediately if no dopant is present
  call charge_add( '+', cell, ntpl, DRho(:,1) )

  ! Find Hartree potential of DRho = rhoscf-rhoatm. Store it in Vaux
  ! Solve Poisson's equation
  call re_alloc( Vaux, 1, ntpl, 'Vaux', 'dhscf_primit' )
  call poison( cell, ntml(1), ntml(2), ntml(3), ntm, DRho, dummy_e, Vaux, &
               stress_dumm, nsm )

  ! Vscf is in the UNIFORM, sequential form, and only using the first spin index

  ! We require that even the SIESTA potential is "fixed"
  ! NOTE, this will only do something if TS.Hartree.Fix is set
  call ts_hartree_fix( ntm, ntml, Vaux )

  ! Call doping with 'task=1' to remove background charge added previously
  ! The extra charge thus only affects the Hartree energy and potential.
  if ( doping_active ) call doping_uniform(cell, ntpl, 1, DRho(:,1), rhoatm)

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

    ! This routine expects a sequential array,
    ! but it is distribution-blind
    ! Note that we do not need to specify a center
    ! Since we *just* need the saw-tooth to be located
    ! in the vacuum region (beyond orbitals)
    call add_potential_from_field( field, cell, nua, isa, xa, ntm, ntml, nsm, Vaux )

  endif

  ! Transiesta: add the potential corresponding to the (possible) voltage-drop.
  !             note that ts_voltage is not sharing the reord wih efield since
  !             we should not encounter both at the same time.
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

  ! Everything now is in UNIFORM, sequential form
  call timer( "XC", 1 )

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
    call timer( "BSC-CellXC", 1 )
    call bsc_cellxc( 0, 0, cell, ntml, ntml, ntpl, 0, aux3, nspin, DRho_gga, &
                     Ex, Ec, DEx, DEc, Vscf_gga, dummy_DVxcdn, stress_dumm )
    call timer( "BSC-CellXC", 2 )
  else
    call timer( "GXC-CellXC", 1 )

    ! Note that RG's meshLim is in blocks of nsm points, and 1-based
    myBox(1,:) = (meshLim(1,:) - 1) * nsm + 1
    myBox(2,:) = (meshLim(2,:) - 1) * nsm + nsm

    call cellXC( 0, cell, ntm, myBox(1,1), myBox(2,1), myBox(1,2), myBox(2,2),&
                 myBox(1,3), myBox(2,3), nspin, DRho_gga, Ex, Ec, DEx, DEc,   &
                 stress_dumm, Vscf_gga, keep_input_distribution = .true. )
    ! Vscf is still sequential after the call to JMS's cellxc
    call timer( "GXC-CellXC", 2 )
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
  call timer( "XC", 2 )

  ! Vscf contains only Vxc, and is UNIFORM and sequential. Now we add up the other
  ! contributions to it, at the same time that we get DRho back to true DeltaRho form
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
    call vmatsp_primit( nprim, nml, nmpl, dvol, nspin, Vscf_par, maxnh, numh, &
                        listhptr, listh, Hmat, nupr, nuprtot, iaprim, iprimit,&
                        isa, qspiral )
  else
    call vmat_primit( nprim, nmpl, dvol, spin, Vscf_par, maxnh, numh, &
                      listhptr, listh, Hmat, nupr, nuprtot, iaprim,   &
                      iprimit, isa )
  endif

  call de_alloc( Vscf_par,  'Vscf_par', 'dhscf_primit' )

  ! Everything back to UNIFORM, sequential
  if ( nodes > 1 ) call setMeshDistr( UNIFORM, nml, nmpl, ntml, ntpl )

  call timer( 'DHSCF_Primit', 2 )

  call de_alloc( Vaux, 'Vaux', 'dhscf_primit' )
  call de_alloc( Vscf, 'Vscf', 'dhscf_primit' )
  call de_alloc( DRho, 'DRho', 'dhscf_primit' )

end subroutine dhscf_primit

end module m_dhscf_primit

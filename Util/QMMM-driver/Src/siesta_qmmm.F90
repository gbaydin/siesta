program SIESTA_QMMM

!! Program for QM-MM calculations. It uses the SIESTA code to treat at
!! DFT leVel the QM subsystem, and an in-house implementation of the
!! Amber99 forcefield parametrization to treat the MM subsystem.
!!
!! Original idea by D. Scherlis, D. Estrin and P. Ordejon. 2001.
!! Original QM-MM interfase with Siesta by D. Scherlis and P. Ordejon. 2001.
!! Original subroutines by D. Scherlis. 2001/2002.
!!
!! Solvent implementation using the Amber99 force field parametrization
!! by A. Crespo and M. Marti. subroutines by M. Marti. 2003.
!! Further modifications of QM-MM Siesta by A. Crespo and P. Ordejon. 2004.
!! DeVeloping of SIESTA-QMMM: programf or QM-MM calculations using the SIESTA
!! as SUBROUTINE by A. Crespo and P. Ordejon. 2004.
!! Crespo, May 2005.
!!
!! C. F. Sanz-Navarro (2008-2012)
!!
!! Code re-habilitation and modernization by Ernane de Freitas Martins and
!! Federico Pedron, 2021-2023.

  !! Modules that come from SIESTA.
  use alloc               , only : re_alloc, de_alloc
  use atomlist            , only : amass
  use fdf                 , only : fdf_shutdown, fdf_get
  use files               , only : slabel
  use qmmm_fsiesta        , only : siesta_units, siesta_quit, create_fifos, &
                                   siesta_send_coordinates, &
                                   siesta_receive_forces
  use m_energies          , only : Ekinion, Etot
  use m_fixed             , only : fixed
  use m_forces            , only : fa, cfa, ntcon
  use m_intramol_pressure , only : remove_intramol_pressure
  use m_kinetic           , only : tempion
  use m_siesta_move       , only : siesta_move
  use m_steps             , only : inicoor, fincoor, istp
  use m_stress            , only : cstress, kin_stress, mstress, tstress, stress
  use m_timestamp         , only : timestamp
  use parallel            , only : Node, IOnode, Nodes
  use precision           , only : dp
  use siesta_geom         , only : na_u, ucell, vcell, xa, va, isa, &
                                   volume_of_some_cell
  use sys                 , only : die
  use siesta_cml          , only : cml_p
  use siesta_options      , only : bulkm, charnet, dt, sname, strtol, usesavexv, &
                                   RemoveIntraMolecularPressure, tp, tempinit
  use units               , only : amu, Ang, eV
  use write_subs          , only : siesta_write_forces, &
                                   siesta_write_stress_pressure
  use zmatrix             , only : lUseZmatrix, iofaZmat, &
                                   CartesianForce_to_ZmatForce
#ifdef MPI
  use mpi_siesta          , only : MPI_Comm_World, MPI_Init, MPI_Comm_Rank, &
                                   MPI_Comm_Size, MPI_Finalize
#endif

  ! Modules from this QMMM implementation.
  use assign_qmmm         , only : assign_atoms
  use center_all          , only : centermol
  use electric_field      , only : elecfield
  use ewald               , only : ewald_coeff
  use ioxvconstr_m        , only : ioxvconstr
  use linkatoms           , only : linkatom, numlink, linkmm, linkmm2, linkqm, &
                                   fa_link, elink, distl, kch, rch, pclinkmm,  &
                                   Emlink, parametro, link_bondeq, link_kbond, &
                                   link_kAngle, num_linkqm, num_linkmm,        &
                                   linkqmtype, num_resonances, resonance, rlink
  use linkatoms           , only : link1, link2, link3, get_link_ff_parameters,&
                                   get_numlink
  use m_libsiesta_init    , only : libsiesta_init
  use m_qmmm_fdf          , only : fdf_block_qmmm
  use mm_assign_m         , only : mm_assign
  use mm_ene_frc          , only : mm_ene_fce, mm_dealloc
  use qm_read             , only : read_qm, readcrd
  use qmmm_constraints    , only : qmmm_fixed1, qmmm_fixed2, &
                                   add_siesta_qmmm_ntcon
  use qmmm_ioxv_m         , only : qmmm_ioxv
  use qmmm_list_block     , only : qmmm_lst_blk
  use qmmm_lj             , only : ljef
  use qmmm_mm_neighbour   , only : update_qmmm_mneighb
  use qmmm_pbc            , only : get_lattice_type, reinserting_atoms_in_box
  use qmmm_reinit_m       , only : qmmm_reinit
  use qmmm_timers         , only : qmmm_timer
  use qmmm_write          , only : wri_set_filenames, write_energy, write_lab, &
                                   write_input_debug, write_react_crd,         &
                                   write_pdbcrd, write_restr
  use restr_subs          , only : restr_read, restr_calc, restr_update
  use siesta_qmmm_options , only : mneigh_freq, center_qm_system, opt_idyn,    &
                                   siesta_qmmm_usesavexv, fc_idyn, therm_idyn, &
                                   include_qmqm_vdw, read_siesta_qmmm_options, &
                                   mmsteps, wricoord
  implicit none

  ! General variables.
  integer  :: i, ia, istep, ix, j, jx, nspec, step, iunit
  logical  :: foundxv, relaxd, qm, mm
  real(dp) :: alat, ewald_alpha, kewald_cutoff, volume, &
              electrode_length, smooth_length

  character(len=80) :: coulombtype
  character(len=224):: siesta_qmmmslabel
  character(len=40) :: siestaslabel

  ! These should probably have their initialisations elsewhere.
  integer :: restart_istep   = 0
  logical :: null_mm_charges = .true. , &
             smoothpotential = .false.

  real(dp)  :: volcel
  external  :: memory

  ! MM-related general variables
  ! These should also be changed to pointers probably.
  character(len=2) , allocatable :: atsym(:)
  character(len=4) , allocatable :: atname(:), aaname(:), attype(:), qmattype(:)
  character(len=5) , allocatable :: bondtype(:)
  character(len=8) , allocatable :: Angletype(:)
  character(len=11), allocatable :: dihetype(:), imptype(:)

  integer, pointer :: isa_qm(:), iza_qm(:), aanum(:), multidihe(:),      &
                      multiimp(:), bondxat(:), Angexat(:), dihexat(:),   &
                      dihmxat(:), Angmxat(:), impxat(:), graph_layer(:), &
                      blocklist(:), blockqmmm(:), listqmmm(:), qmstep(:),&
                      izs(:), atxres(:)
  integer, pointer :: ng1(:,:)
  integer, pointer :: atAnge(:,:,:), atAngm(:,:,:), &
                      atdihe(:,:,:), atdihm(:,:,:), atimp(:,:,:)

  real(dp), pointer :: kbond(:), bondeq(:), kAngle(:) , Angleeq(:), &
                       kdihe(:), diheeq(:), perdihe(:), kimp(:)   , &
                       impeq(:), perimp(:), rmm(:,:)  , masst(:)  , &
                       Em(:)   , Rm(:)    , pc(:)     , rqm(:,:)  , &
                       rclas(:,:), fce_amber(:,:)

  integer  :: na_qm, na_mm, natot, nfree, nparm, imm, nroaa, nbond, nAngle, &
              ndihe, nimp, totcoor, ncount, int_dummy, nrestr
  logical  :: constropt, actualiz, free, water, foundcrd, &
              foundvat, foundva, writeipl, debug
  real(dp) :: Etots, Etot_amber, sfc, kcal, rcorteqm, rcortemm, &
              Elj, Eelec, stress_amber(3,3), fovermp, kin, tempe, &
              mscell(3,3), scell(3,3)

  ! Constrained optimization variables
  integer  :: nstepconstr, istepconstr, istep_mv
  real(dp) :: rt(20)

  ! QM-MM cut-off variables
  real(dp) :: rcorteqmmm, radbloqmmm

  ! Solvent-related external variables
  external :: qmmm_prversion

  ! Periodic boundary conditions
  character         :: lattice_type
  character(len=13) :: string_path

  ! Format strings
  character(len=50) :: fmt1, fmtIERR, fmt2

#ifdef MPI
  integer  :: MPIerror  ! Return error code in MPI routines

  ! Initialise MPI and set processor number
  call MPI_Init( MPIerror )
  call MPI_Comm_Rank( MPI_Comm_World, Node , MPIerror )
  call MPI_Comm_Size( MPI_Comm_World, Nodes, MPIerror )
#endif

  fmt1    = '(/,"siesta-qmmm: ",71(1h*))'
  fmt2    = '("siesta-qmmm: ",71(1h*))'
  fmtIERR = '("siesta-qmmm:                  INPUT ERROR")'

  ! Initialise some variables
  relaxd   = .false.; qm = .true.; mm = .true.
  ntcon    = 0
  tempion  = 0.0_dp; tp    = 0.0_dp; vcell = 0.0_dp;
  strtol   = 0.0_dp; bulkm = 0.0_dp; nparm = 500
  lattice_type = 'D'

  ! So far only serial version of siesta-qmmm
  IOnode = .true.

  ! Print version information
  call qmmm_prversion
  write(6,'(/,a,i4,a)') 'siesta-qmmm: Running in serial mode'

  ! Start time counters
  call timestamp('Start of run')
  call qmmm_timer( 'all', 0 )
  call qmmm_timer( 'Siesta-qmmm', 1 )
  call qmmm_timer( 'Setup', 1 )

  ! Factors of conversion to internal units
  kcal = 1.602177E-19_dp * 6.02214E23_dp / 4184.0_dp

  call qmmm_reinit( sname )
  siesta_qmmmslabel = slabel
  call wri_set_filenames( siesta_qmmmslabel )

  ! Read the number of QM atoms. Some of this options are re-read in SIESTA.
  na_qm = fdf_get( 'NumberOfAtoms', 0 )
  if ( na_qm == 0 ) then
    write(6,'(/a)') 'siesta-qmmm: Running with no QM atoms.'
    qm = .false.
  else
    siestaslabel = trim(siesta_qmmmslabel) // '.siesta'
  endif

  ! Read the number of species
  nspec = fdf_get( 'NumberOfSpecies', 0 )
  allocate( atsym(1) )
  nullify( isa_qm, iza_qm, rqm )
  call re_alloc( isa_qm, 1, 1, 'isa_qm', 'siesta_qmmm' )
  call re_alloc( iza_qm, 1, 1, 'iza_qm', 'siesta_qmmm' )

  if ( qm ) then
    if ( nspec == 0) &
      call die("siesta-qmmm: You must specify the number of QM species.")

    ! Read QM coordinates and labels
    write(6,*)
    write(6,"('read: ',73(1h*))")
    deallocate( atsym )
    allocate( atsym(nspec) )

    call re_alloc( isa_qm, 1, na_qm, 'isa_qm', 'siesta_qmmm' )
    call re_alloc( iza_qm, 1, na_qm, 'iza_qm', 'siesta_qmmm' )
    call re_alloc( rqm   , 1, 3, 1, na_qm, 'rqm', 'siesta_qmmm' )

    write(6,*)
    write(6,"('read: ',73(1h*))")

    call read_qm( na_qm, nspec, isa_qm, iza_qm, rqm, atsym )
    allocate( qmattype(na_qm) )
    call memory( 'A', 'D', na_qm, 'siesta-qmmm' )
  else
    allocate( qmattype(1) )
  endif


  ! Read the number of MM atoms
  na_mm = fdf_get( 'NumberOfSolventAtoms', 0 )
  if ( na_mm == 0 ) then
    write(6,'(/a)') 'siesta-qmmm: Running with no MM atoms'
    mm = .false.
  endif

  call redcel( alat, ucell, scell, mscell )
  lattice_type = get_lattice_type( ucell )

  ! Read and assign Solvent variables
  nullify( rmm, pc )
  call re_alloc( rmm, 1, 3, 1, na_mm, 'rmm', 'siesta_qmmm' )
  call re_alloc( pc ,       1, na_mm, 'pc' , 'siesta_qmmm' )

  allocate( attype(na_mm), atname(na_mm), aaname(na_mm) )
  allocate( bondtype(nparm), Angletype(nparm) )
  allocate( dihetype(nparm), imptype(nparm) )

  nullify( aanum, blockqmmm, listqmmm, graph_layer, ng1, fce_amber )
  call re_alloc( aanum      , 1, na_mm       , 'aanum'      , 'siesta_qmmm' )
  call re_alloc( blockqmmm  , 1, na_mm       , 'blockqmmm'  , 'siesta_qmmm' )
  call re_alloc( listqmmm   , 1, na_mm       , 'listqmmm'   , 'siesta_qmmm' )
  call re_alloc( graph_layer, 1, na_mm       , 'graph_layer', 'siesta_qmmm' )
  call re_alloc( ng1        , 1, na_mm,  1, 6, 'ng1'        , 'siesta_qmmm' )
  call re_alloc( fce_amber  , 1, 3, 1, na_mm , 'fce_amber'  , 'siesta_qmmm' )

  nullify( kbond, bondeq, kAngle, Angleeq )
  call re_alloc( kbond  , 1, nparm, 'kbond'  , 'siesta_qmmm' )
  call re_alloc( bondeq , 1, nparm, 'bondeq' , 'siesta_qmmm' )
  call re_alloc( kAngle , 1, nparm, 'kAngle' , 'siesta_qmmm' )
  call re_alloc( Angleeq, 1, nparm, 'Angleeq', 'siesta_qmmm' )

  nullify( multidihe, multiimp, kdihe, diheeq, perdihe, kimp, impeq, perimp )
  call re_alloc( multidihe, 1, nparm, 'multidihe', 'siesta_qmmm' )
  call re_alloc( multiimp , 1, nparm, 'multiimp' , 'siesta_qmmm' )
  call re_alloc( kdihe    , 1, nparm, 'kdihe'    , 'siesta_qmmm' )
  call re_alloc( diheeq   , 1, nparm, 'diheeq'   , 'siesta_qmmm' )
  call re_alloc( perdihe  , 1, nparm, 'perdihe'  , 'siesta_qmmm' )
  call re_alloc( kimp     , 1, nparm, 'kimp'     , 'siesta_qmmm' )
  call re_alloc( impeq    , 1, nparm, 'impeq'    , 'siesta_qmmm' )
  call re_alloc( perimp   , 1, nparm, 'perimp'   , 'siesta_qmmm' )

  nullify( atAnge, atAngm, atdihe, atdihm, atimp )
  call re_alloc( atAnge , 1, na_mm, 1, 25, 1, 2, 'atAnge' , 'siesta_qmmm' )
  call re_alloc( atAngm , 1, na_mm, 1, 25, 1, 2, 'atAngm' , 'siesta_qmmm' )
  call re_alloc( atDihe , 1, na_mm, 1,100, 1, 3, 'atDihe' , 'siesta_qmmm' )
  call re_alloc( atDihm , 1, na_mm, 1,100, 1, 3, 'atDihm' , 'siesta_qmmm' )
  call re_alloc( atImp  , 1, na_mm, 1, 25, 1, 4, 'atImp'  , 'siesta_qmmm' )

  nullify( bondxat, angexat, dihexat, dihmxat, angmxat, impxat )
  call re_alloc( bondxat, 1, na_mm, 'bondxat', 'siesta_qmmm' )
  call re_alloc( angexat, 1, na_mm, 'angexat', 'siesta_qmmm' )
  call re_alloc( dihexat, 1, na_mm, 'dihexat', 'siesta_qmmm' )
  call re_alloc( dihmxat, 1, na_mm, 'dihmxat', 'siesta_qmmm' )
  call re_alloc( angmxat, 1, na_mm, 'angmxat', 'siesta_qmmm' )
  call re_alloc( impxat , 1, na_mm, 'impxat' , 'siesta_qmmm' )

  nullify( Em, Rm )
  call re_alloc( Em, 1, na_qm+na_mm, 'Em', 'siesta_qmmm' )
  call re_alloc( Rm, 1, na_qm+na_mm, 'Rm', 'siesta_qmmm' )

  if ( mm ) then
    blockqmmm = 0
    listqmmm  = 0
    nparm     = 500

    nullify( atxres )
    call re_alloc( atxres, 1, 200000, 'atxres', 'siesta_qmmm')
    call mm_assign( na_qm, na_mm, nroaa, Em, Rm, attype, pc, ng1, bondxat,  &
                    Angexat, atAnge, Angmxat, atAngm, dihexat, atdihe,      &
                    dihmxat, atdihm, impxat, atimp, nbond, kbond, bondeq,   &
                    bondtype, nAngle, kAngle, Angleeq, Angletype, ndihe,    &
                    kdihe, diheeq, dihetype, multidihe, perdihe, nimp, kimp,&
                    impeq, imptype, multiimp, perimp, nparm, aaname, atname,&
                    aanum, qmattype, rmm, graph_layer, rcorteqmmm,    &
                    rcorteqm, rcortemm, sfc, radbloqmmm, atxres, ucell,     &
                    lattice_type )

    ! Substract the MM charge from the total charge in order to calculate the
    ! charge on the QM region.
    null_mm_charges = .true.
    do i=1,na_mm
      if ( abs( pc(i) ) > 1.d-8 ) null_mm_charges = .false.
      charnet = charnet - pc(i)
    enddo

    if ( abs(charnet) < 0.001 ) charnet = 0.0_dp
  endif ! mm

  debug = fdf_get( 'SolventDebug', .false. )
  linkatom = .false.

  if ( qm .and. (.not. mm) ) then
    allocate( resonance(num_resonances) )
    resonance(1)%path   = './'
    resonance(1)%weight = 1.0_dp

  else if ( qm .and. mm ) then
    call get_numlink( na_qm, na_mm, rqm, rmm, attype, qmattype, nparm, nbond, &
                      bondtype, bondeq, debug, ucell, lattice_type )
    allocate( resonance(num_resonances) )
    resonance(1)%path   = './'
    resonance(1)%weight = 1.0_dp

    if ( numlink > 0 ) then
      linkatom = .true.

      do i = 1, num_resonances
        allocate( resonance(i)%atype(numlink) )
        allocate( resonance(i)%isa(numlink) )
        allocate( resonance(i)%iza(numlink) )
      enddo
      if ( num_resonances > 1 ) then
        do i = 2, num_resonances
          write( string_path, '(a,i2.2,a)' ) 'RESONANCE-', i, '/'
          resonance(i)%path=trim(string_path)

          ! IS THIS A GOOD IDEA??
          call system( 'mkdir -p '//trim(resonance(i)%path) )
          call system( 'cp *.psf '//trim(resonance(i)%path) )
        enddo
      endif

      do i = 1, num_resonances
      do j = 1, numlink
        resonance(i)%iza(j) = 0
      enddo
      enddo

      ! Allocate LinkAtom variables
      allocate( rlink(num_resonances,3,numlink), &
                fa_link(num_resonances,3,numlink) )

      allocate( num_linkqm(numlink), num_linkmm(numlink), linkqm(numlink,4), &
                linkmm(numlink,4), linkmm2(numlink,4,3) )

      allocate( parametro(num_resonances,numlink,25,4),&
                link_bondeq(num_resonances,numlink),   &
                link_kbond(num_resonances,numlink),    &
                link_kAngle(num_resonances,numlink,3)  )

      allocate( pclinkmm(numlink,4)  , Emlink(numlink,4), distl(numlink), &
                linkqmtype(numlink,4), kch(numlink), rch(numlink) )

      rlink      = 0.0_dp ; fa_link    = 0.0_dp
      num_linkqm = 0      ; num_linkmm = 0
      linkqm     = 0      ; linkmm     = 0     ; linkmm2 = 0

      ! Sets parameters for all LinkAtoms
      call link1( ng1, na_qm, na_mm, attype, qmattype, nparm, nbond, bondtype, &
                  bondeq, rqm, rmm, nspec, debug, ucell, lattice_type )
      call get_link_ff_parameters( na_mm, nparm, nbond, nAngle, ndihe,       &
                                   bondtype, Angletype, dihetype, linkqmtype,&
                                   attype, kbond, bondeq, kAngle, kdihe )
      ! Sets to zero Em for HL and CQM
      do i = 1, numlink
        Em(linkqm(i,1:num_linkqm(i))) = 0.0_dp
      enddo
    endif ! numlink > 0
  endif   ! qm .and. mm

  ! Allocation of solvent+solute variables
  natot = na_mm + na_qm
  nullify( izs, rclas )
  call re_alloc( izs, 1, natot, 'izs', 'siesta_qmmm' )
  call re_alloc( rclas, 1, 3, 1, natot, 'rclas', 'siesta_qmmm' )

  if ( qm ) then
    do i = 1, na_qm
      rclas(1:3, i) = rqm(1:3, i)
    enddo
    call de_alloc( rqm, 'rqm', 'siesta_qmmm' )
  endif
  if ( na_mm > 0 ) then
    do i = 1, na_mm
      rclas(1:3,na_qm+i) = rmm(1:3,i)
    enddo
    call de_alloc( rmm, 'rmm', 'siesta_qmmm' )
  endif

  nullify( masst )
  call re_alloc( masst, 1, natot, 'masst', 'siesta_qmmm' )

  ! More initializations.
  Elj   = 0.0_dp; Elink = 0.0_dp; Etots = 0.0_dp;
  Etot  = 0.0_dp; Eelec = 0.0_dp;
  nfree = natot ; step = 0; nstepconstr = 0
  constropt = .false.; free = .false.; foundvat = .false.

  constropt = fdf_block_qmmm( 'ConstrainedOpt', iunit )
  free      = fdf_get( 'FreeEnergy'    , .false.   )
  writeipl  = fdf_get( 'WriteIniParLas', .false. )

  ! Variables related to the smooth of the MM potential
  smoothpotential  = fdf_get( 'SmoothPotential', .false. )
  electrode_length = fdf_get( 'ElectrodeLength', 5.0_dp, 'Bohr' )
  smooth_length    = fdf_get( 'SmoothLength'   , 5.0_dp, 'Bohr' )

  ! Read simulation data
  call read_siesta_qmmm_options( )

  ! Assignation of masses and species
  call assign_atoms( na_qm, na_mm, atname, iza_qm, izs, masst )

  ! Center system  to make the QM system to coincide with SIESTA QM grid.
  if ( qm .and. center_qm_system ) &
    call centermol( na_qm, rclas, ucell, natot )

  ! Read fixed atom constraints
  nullify( blocklist )
  call re_alloc( blocklist, 1, natot, 'blocklist', 'siesta_qmmm')
  blocklist = 0
  call qmmm_fixed1( na_qm, na_mm, natot, nroaa, xa, blocklist, atname, aaname,&
                    aanum, water )

  call reinserting_atoms_in_box( lattice_type, natot, na_qm, na_mm, aaname, &
                                 rclas, blocklist, ucell )

  ! Sets LinkAtoms positions
  if ( linkatom ) then
    call link3( rclas, na_qm, natot, nparm, bondeq, ucell, lattice_type )
    ! Sets to zero pc and Em for MMLink
    do i = 1, numlink
      pclinkmm(i,1:num_linkmm(i))   = pc(linkmm(i,1:num_linkmm(i)))
      pc(linkmm(i,1:1))             = 0.0_dp
      pc(linkmm(i,2:num_linkmm(i))) = pc(linkmm(i,2:num_linkmm(i))) &
                           + pclinkmm(i,1) / real(num_linkmm(i)-1,kind=dp)

      ! There are two options: Em(linkmm(i,1:1))=0.0 or Em(linkmm(i,1:4))=0.0
      Emlink(i,1:num_linkmm(i))           = Em(na_qm+linkmm(i,1:num_linkmm(i)))
      Em(na_qm+linkmm(i,1:num_linkmm(i))) = 0.0_dp
    enddo
  endif

  ! Read the Coulomb type cut-off (non-periodic) or ewald (periodic) for the MM
  ! potential and QM/MM interaction calculation.
  coulombtype = fdf_get( 'Coulombtype', 'cut-off' )
  call ewald_coeff( rcortemm, ewald_alpha, kewald_cutoff )
  if ( (.not. qm) .and. mm ) then
    call write_input_debug( na_mm, na_qm, nspec, isa_qm, rclas, ucell, .true. )
    call fdf_shutdown( )
  else
    call write_input_debug( na_mm, na_qm, nspec, isa_qm, rclas, ucell, .false. )
    call fdf_shutdown( )
  endif

  ! The following call assumes that the subroutine reinit is going to read data
  ! from INPUT_DEBUG rather than from STANDARD INPUT.
  call libsiesta_init()

  ! Now the file 'INPUT_DEBUG' must be removed to preVent the SIESTA program
  ! to read from this file.
  call rename( "INPUT_DEBUG", "FORMER_INPUT_DEBUG" )

  if ( natot /= na_u-numlink ) then
    write(*,*)'natot= '  , natot
    write(*,*)'numlink= ', numlink
    write(*,*)'na_u= '   , na_u
    call die( 'natot /= na_u - numlink' )
  endif

  natot = na_u
  na_u  = na_qm + na_mm
  usesavexv = siesta_qmmm_usesavexv
  va = 0.0_dp
  amass(1:na_u) = masst(1:na_u)
  call de_alloc( masst, 'masst', 'siesta_qmmm' )

  foundxv  = .false.
  foundvat = .false.
  ! Read cell shape and atomic positions from a former run.
  if ( siesta_qmmm_usesavexv ) then
    call qmmm_ioxv( siesta_qmmmslabel, 'r', int_dummy, restart_istep, na_u, &
                    ucell, vcell, xa, va, foundxv, foundvat )
    lattice_type = get_lattice_type(ucell)
  endif

  ! Read a crd file from a former run
  call readcrd( na_qm, na_mm, amass, xa, va, foundcrd, foundvat )

  if( qm .and. mm ) then ! Calculate Rcut & block list QM-MM
    call qmmm_lst_blk( na_qm, na_mm, nroaa, atxres, xa, rcorteqmmm, &
                       radbloqmmm, blockqmmm, listqmmm, siesta_qmmmslabel )
  endif

  if ( (.not. opt_idyn ) .and. ( .not. fc_idyn ) .and. (.not. foundvat) ) then
    ! Build initial velocities according to Maxwell-Bolzmann distribution
    call vmb( na_u, tempinit, amass, xa, isa, va )

    ! Impose constraints to atomic movements by chAnging forces
    call qmmm_fixed2( na_qm, na_mm, na_u, nfree, blocklist, blockqmmm, fa, &
                      cfa, va )
    call add_siesta_qmmm_ntcon( ucell, na_qm, na_mm, isa, amass, xa, blocklist,&
                                blockqmmm, ntcon )

    ncount = 0
    if ( qm .and. mm ) then
      ! Convert F/m in (Ry/Bohr)/amu  to  Bohr/fs**2
      fovermp = 0.009579038_dp * Ang * Ang / eV

      ! Calculate kinetic energy and temperature
      kin    = 0.0_dp
      do ia = 1, na_u
        if ( sqrt( va(1,ia)**2 + va(2,ia)**2 + va(3,ia)**2 ) == 0.0_dp ) cycle
        ncount = ncount+1
        do i = 1, 3
          kin = kin + 0.5_dp * amass(ia) * va(i,ia)**2 / fovermp
        enddo
      enddo

      tempe = 2.0_dp * kin / (3.0_dp * ncount - 3.0_dp) / 8.617d-5 / eV
      do i = 1, na_u
        if ( sqrt( va(1,i)**2 + va(2,i)**2 + va(3,i)**2 ) < 1.0d-14 ) cycle
        do ix = 1, 3
          va(ix,i) = va(ix,i) * dsqrt(tempinit/tempe)
        enddo
      enddo

      if ( (3*ncount) /= (3*natot-ntcon) ) call die('3*ncount/=3*natot-ntcon')
    endif
  endif

  ! Dump initial coordinates after qmmm_ioxv for debuging in PDB format
  if ( debug ) then
    write(6,'(/a)') 'Dump of initial coordinates for debuging: '
    if ( qm ) write(6,'(A4,I7,2x,A2,2x,A4,A,I4,4x,3f8.3)') &
         ( 'ATOM', i, atsym(isa_qm(i)), 'STO ', 'A', i, xa(1,i) / Ang, &
           xa(2,i) / Ang, xa(3,i) / Ang, i = 1, na_qm )
    if ( mm ) write(6,'(A4,I7,2x,A4,A4,A,I4,4x,3f8.3)') &
         ( 'ATOM', na_qm+i, atname(i), aaname(i), 'A', aanum(i),         &
           xa(1,na_qm+i) / Ang, xa(2,na_qm+i) / Ang, xa(3,na_qm+i) / Ang,&
           i = 1, na_mm )
    write(6,'(A3)') 'END'
  endif

  ! Sets LinkAtoms positions for new positions
  if ( linkatom .and. ( foundxv .or. foundcrd ) ) &
    call link3( xa, na_qm, natot, nparm, bondeq, ucell, lattice_type )

  ! Dump initial coordinates to output
  if ( writeipl ) then
    write(6,*)
    write(6,"('siesta-qmmm: ',71(1h=))")
    if ( qm ) then
      write(6,'(a)') 'siesta-qmmm: Atomic coordinates (Ang) and species.'
      write(6,"(i6,2x,3f10.5,2x,i3)") &
         ( ia, xa(1,ia) / Ang, xa(2,ia) / Ang, xa(3,ia) / Ang, isa_qm(ia), &
           ia = 1, na_qm )
    endif

    ! Dump initial MM coordinates to output
    if ( mm ) then
      write(6,*)
      write(6,"('siesta-qmmm: Number of MM atoms: ',i6)") na_mm
      write(6,"('siesta-qmmm: Number of residues: ',i4)") nroaa
      write(6,'(/a)')'siesta-qmmm: MM atom coordinates (Ang)'
      write(6,"(i6,2x,A4,2x,A4,2x,i5,2x,3f12.6)") &
       ( i, atname(i), aaname(i), aanum(i), xa(1,i+na_qm) / Ang, &
         xa(2,i+na_qm) / Ang, xa(3,i+na_qm) / Ang, i = 1, na_mm )
      write(6,'(/a)') 'siesta-qmmm: Atoms parameters'
    endif

    if ( qm .and. mm ) &
      write(6,"(i6,2x,A4,2x,f12.7,2x,f12.7)") &
        ( i, qmattype(i), Em(i), Rm(i), i = 1, na_qm )
    if ( mm ) &
      write(6,"(i6,2x,A4,2x,f9.6,2x,f9.6,2x,f9.6)") &
        ( i, attype(i), Em(i+na_qm), Rm(i+na_qm), pc(i), i = 1, na_mm )
      write(6,"('siesta-qmmm: ',71(1h=))")
  endif
  call pxfflush(6)

  if ( qm ) then
    ! Launch siesta process

    if ( num_resonances > 1 )  then
      call system('rm -f directories')

      do i = 1, num_resonances
        call system( 'echo '//trim(resonance(i)%path)//' >> directories' )
      enddo
    endif

    ! Write the 'siesta_qmmmslabel.siesta.fdf' file to be read by siesta
    ! as subroutine
    call write_lab( siestaslabel, mm, na_qm, isa, rclas, null_mm_charges, &
                    coulombtype, rcorteqmmm, rcorteqm, rcortemm, &
                    smoothpotential, smooth_length, electrode_length )

    ! Set physical units for communication with siesta
    call siesta_units( 'Bohr', 'Ry' )
    call create_fifos( siestaslabel )

    write( 6,'(a)' ) &
      'siesta-qmmm: unit cell vectors (Ang) from siesta run:    '
    write( 6,'(3f12.6)' ) ucell(1,1) / Ang, ucell(2,1) / Ang, ucell(3,1) / Ang
    write( 6,'(3f12.6)' ) ucell(1,2) / Ang, ucell(2,2) / Ang, ucell(3,2) / Ang
    write( 6,'(3f12.6)' ) ucell(1,3) / Ang, ucell(2,3) / Ang, ucell(3,3) / Ang
  endif
  call de_alloc( rclas, 'rclas', 'siesta_qmmm' )

  call qmmm_timer( 'Setup', 2 )

  ! Start loop over constrained optimization steps
  nrestr = 1
  if ( constropt ) call restr_read( nstepconstr, constropt, nrestr )
  nullify( qmstep )
  call re_alloc( qmstep, 1, nstepconstr+1, 'qmstep', 'siesta_qmmm' )
  qmstep = 0

  Etot   = 0.0_dp ; Etots  = 0.0_dp
  fa     = 0.0_dp ; stress = 0.0_dp
  lattice_type = get_lattice_type(ucell)

  do istepconstr = 1, nstepconstr +1
    if ( constropt ) then
      write(6,*)
      write(6,'(A)')    '*******************************'
      write(6,'(A,i5)') '  Constrained Step : ', istepconstr
      write(6,'(A)')    '*******************************'
    endif

    totcoor = fincoor - inicoor + 1

    ! Start loop over coordinate changes
    istp = 0
    if ( restart_istep > 0 ) inicoor = restart_istep +1
    if ( inicoor > fincoor ) relaxd = .true.

    do istep = inicoor, fincoor
      ! This check should not be necessary.
      if ( inicoor > fincoor ) exit

      cml_p = .false.
      call timer( 'IterMD', 1 )

      call qmmm_timer( 'IterMD', 1 )
      istp = istp + 1

      write(6,'(2/,7x,A)')    '********************************'
      write(6,'(9x,a,2x,i6)')'siesta-qmmm:  Begin Step= ',istep
      write(6,'(7x,A,2/)')    '********************************'

      ! Update the Neb list eVery mneigh_freq steps
      actualiz = .false.
      if ( (mod(istep,mneigh_freq) == 0) .or. (istep == inicoor) ) &
        actualiz = .true.

      ! Reinsert atoms in the box to have better images unless the Nose
      ! thermostat is used since the self-consistency in the Nose algorithm
      ! is not compatible with the reinsertion of atoms
      if ( actualiz .and. (.not. therm_idyn) ) &
        call reinserting_atoms_in_box( lattice_type, na_u, na_qm, na_mm, &
                                        aaname, xa, blocklist, ucell )


      if ( qm .and. mm .and. actualiz ) &
        call update_qmmm_mneighb( na_qm, na_mm, na_u, atname, aaname, xa,&
                                  ucell, pc, rcorteqmmm, actualiz,       &
                                  lattice_type, include_qmqm_vdw )

      ! Calculate Energy and Forces using Siesta as Subroutine
      if ( qm ) then
        call qmmm_timer( 'Siesta', 1 )
        call siesta_send_coordinates( siestaslabel, na_qm, xa, ucell, &
                                      na_mm, pc, istep == fincoor )
        call siesta_receive_forces( siestaslabel, na_qm, na_mm, Etots, &
                                    fa, stress )
        call qmmm_timer( 'Siesta', 2 )
        qmstep(istepconstr) = qmstep(istepconstr) + 1
      endif ! qm

      ! Start MMxQM loop
      do imm = 1, mmsteps
        step = step +1

        if ( mmsteps > 1 ) then
          write(6,*)
          write(6,'(A)')    '*******************************'
          write(6,'(A,i5)') '   MM x QM Step : ', imm
          write(6,'(A)')    '*******************************'
        endif

        if ( qm .and. mm ) call qmmm_timer( 'QM-MMcoupl', 1 )

        ! Calculation of last QM-MM interaction: LJ Energy and Forces only
        if ( qm .and. mm ) then
          call ljef( na_qm, na_u, xa, Em, Rm, fa, stress, Elj, &
                     rcorteqmmm, ucell, lattice_type )
          call qmmm_timer( 'QM-MMcoupl', 2 )
        endif !qm & mm

        ! LinkAtom: set again linkmm atoms parameters
        if ( qm .and. mm .and. linkatom )  then
          do i = 1, numlink
            pc( linkmm(i,1:num_linkmm(i)) )= pclinkmm(i,1:num_linkmm(i))
            Em(na_qm+linkmm(i,1:num_linkmm(i)))= Emlink(i,1:num_linkmm(i))
          enddo
        endif

        ! Calculate pure Solvent energy and forces
        if ( mm ) then
          call qmmm_timer( 'MMenergy', 1 )
          call mm_ene_fce( na_u, na_qm, na_mm, ng1, xa, Em, Rm, pc,     &
                           Etot_amber, fce_amber, stress_amber, attype, &
                           nbond, nAngle, ndihe, nimp, multidihe,       &
                           multiimp, kbond, bondeq, kAngle, Angleeq,    &
                           kdihe, diheeq, kimp, impeq, perdihe, perimp, &
                           bondtype, Angletype, dihetype, imptype,      &
                           bondxat, Angexat, Angmxat, dihexat, dihmxat, &
                           impxat, atAnge, atAngm, atdihe, atdihm,      &
                           atimp, nparm, graph_layer, actualiz,   &
                           rcortemm, atname, aaname, sfc, water, amass, &
                           ucell, lattice_type, coulombtype, ewald_alpha,&
                           kewald_cutoff )
          call qmmm_timer( 'MMenergy', 2 )
        endif

        ! converts fa to Kcal/mol/Ang
        fa(1:3,1:na_u) = fa(1:3,1:na_u) * Ang / eV * kcal
        if ( numlink > 0 ) &
          fa_link(1:num_resonances,1:3,1:numlink) = &
            fa_link(1:num_resonances,1:3,1:numlink) * Ang / eV * kcal
        stress(1:3,1:3) = stress(1:3,1:3) * Ang * Ang * Ang / eV * kcal

        ! add famber to fa
        if ( mm ) then
          fa(1:3,na_qm+1:na_u) = fa(1:3,na_qm+1:na_u) &
                                + fce_amber(1:3,1:na_mm)
          stress(1:3,1:3) = stress(1:3,1:3) + stress_amber(1:3,1:3)
        endif

        ! Calculation of LinkAtom Energy and Forces
        if ( qm .and. mm .and. linkatom ) then
          call link2( xa, na_u, na_mm, fa, stress, nparm, ndihe, &
                      multidihe, kbond, bondeq, kAngle, Angleeq, &
                      kdihe, diheeq, perdihe, Elink, lattice_type, ucell )
          ! Set again link atmos parameters to zero for next step
          do i = 1, numlink
            pclinkmm(i,1:num_linkmm(i))   = pc(linkmm(i,1:num_linkmm(i)))
            pc(linkmm(i,1:num_linkmm(i))) = 0.0_dp
            pc(linkmm(i,2:num_linkmm(i))) = pc(linkmm(i,2:num_linkmm(i))) &
                                          + pclinkmm(i,1) / &
                                            real( num_linkmm(i)-1, kind=dp )
            Em(na_qm+linkmm(i,1:num_linkmm(i))) = 0.0_dp
          enddo
        endif

        ! Calculation of Constrained Optimization Energy and Forces
        if ( (imm == 1) .and. constropt ) &
          call restr_calc( rt, nstepconstr, na_u, xa, fa, istp, &
                           istepconstr, ucell, lattice_type )

        ! Free Energy calculation using Jarzynski formula
        if ( (imm == 1) .and. free ) call die('Free-energy option deactivated')

        ! Calculate electric field.
        if ( mm ) call elecfield( na_mm, xa(1:3,na_qm+1:na_u), ucell, pc, &
                                  fa(1:3,na_qm+1:na_u), Eelec )

        ! Converts fa to Ry/Bohr since the SIESTA subroutines for
        ! siesta_move has got targeted parameters in SIESTA internal
        ! units (Ry, Bohr, etc..)
        fa(1:3,1:na_u)  = fa(1:3,1:na_u)  / Ang * eV / kcal
        stress(1:3,1:3) = stress(1:3,1:3) / (Ang * Ang * Ang) * eV / kcal

        ! Writes final energy decomposition
        Etot = Etots + Elj + ( ( Etot_amber + Elink + Eelec ) / kcal*eV )

        write(6,*)
        write(6,'(/,a)') 'siesta-qmmm: Energy Decomposition (eV):'
        if ( qm ) write(6,'(a,2x,F16.6)')          'Esiesta:', Etots / eV
        if ( qm .and. mm ) write(6,'(a,2x,F16.6)') 'Elj:    ', Elj / eV
        if ( mm )          write(6,'(a,2x,F16.6)') 'Esolv:  ', &
                                                    Etot_amber / kcal
        if ( abs(Elink) > 0.0_dp ) write(6,'(a,2x,F16.6)') 'Elink:  ', &
                                                            Elink / kcal
        if ( abs(Eelec) > 0.0_dp ) write(6,'(a,2x,F16.6)') 'Eefield:', &
                                                            Eelec / kcal
        if ( qm .or. mm ) write(6,'(a,2x,F16.6)') 'Etot:  ', Etot / eV
        call pxfflush(6)

        ! Sets fa to zero inside mmxqm step
        if ( qm .and. mm .and. (imm /= 1) ) then
          fa(1:3,1:na_qm) = 0.0_dp
          va(1:3,1:na_qm) = 0.0_dp
          if ( linkatom ) then
            do i = 1, numlink
              fa(1:3,linkmm(i,1)+na_qm) = 0.0_dp
              va(1:3,linkmm(i,1)+na_qm) = 0.0_dp
            enddo
          endif
        endif

        ! Compute stress without internal molecular pressure
        call remove_intramol_pressure( ucell, stress, na_u, xa, fa, mstress)

        ! Impose constraints to atomic movements by chAnging forces
        if ( RemoveIntraMolecularPressure ) then
          ! Consider intramolecular pressure-removal as another
          ! kind of constraint
          call fixed( ucell, mstress, na_qm, isa, amass, xa, fa, cstress, &
                      cfa, ntcon )
        else
          call fixed( ucell, stress, na_qm, isa, amass, xa, fa, cstress, &
                      cfa, ntcon )
        endif

        ! Impose constraints to atomic movements by chAnging forces
        call qmmm_fixed2( na_qm, na_mm, na_u, nfree, blocklist, blockqmmm,&
                          fa, cfa, va )
        call add_siesta_qmmm_ntcon( ucell, na_qm, na_mm, isa, amass, xa, &
                                    blocklist, blockqmmm, ntcon )

        ! Calculate and output Zmatrix forces
        if ( lUseZmatrix .and. opt_idyn ) then
          call CartesianForce_to_ZmatForce( na_u, xa, fa )
          if ( IOnode ) call iofaZmat()
        endif

        ! Compute kinetic contribution to stress
        kin_stress(1:3,1:3) = 0.0_dp
        volume = volcel(ucell)
        volume_of_some_cell = volume
        do ia = 1, na_u
        do jx = 1, 3
        do ix = 1, 3
          kin_stress(ix,jx) = kin_stress(ix,jx) - &
              amu * amass(ia) * va(ix,ia) * va(jx,ia) / volume
        enddo
        enddo
        enddo

        ! Add kinetic term to stress tensor
        tstress = stress + kin_stress

        ! Force output
        if ( IOnode ) then
          call siesta_write_forces( istep )
          call siesta_write_stress_pressure()
        endif

        ! Accumulate coordinates in PDB/CRD file for animation
        call write_pdbcrd( na_qm, xa, na_u, step, wricoord, na_mm, atname, &
                           aaname, aanum, nspec, atsym, isa_qm, listqmmm,  &
                           blockqmmm, ucell )

        istep_mv = istep ! Used only since siesta_move uses istep as "inout".
        call siesta_move( istep_mv, relaxd ) ! Move atoms
        if ( (.not. opt_idyn) .and. (.not. fc_idyn) ) then
          write(6,'(/,a,f12.6)') 'siesta-qmmm: Kinetic Energy (eV):', &
                                  Ekinion / eV
          write(6,'(/,a,f12.6)') &
            'siesta-qmmm: Total Energy + Kinetic (eV):', (Etot+Ekinion) / eV
          write(6,'(/,a,f12.3,a)') 'siesta-qmmm: System Temperature:', &
                                    tempion, ' K'
        endif

        ! Write Energy in file
        call write_energy( istep, dt, Etot, Ekinion, tempion, na_u, cfa )

        ! Save last atomic positions and velocities
        call qmmm_ioxv( siesta_qmmmslabel, 'w', istep, int_dummy, na_u, ucell,&
                        vcell, xa, va, foundxv, foundva )

        ! Write atomic constraints each step
        call write_restr( rt, nrestr )

        ! Sets variables for next siesta cycle
        fa           = 0.0_dp
        stress       = 0.0_dp
        lattice_type = get_lattice_type(ucell)

        ! Calculation Hlink's New positions
        if ( qm .and. mm .and. linkatom ) &
          call link3( xa, na_qm, na_u, nparm, bondeq, ucell, lattice_type )

      enddo ! imm

      if ( ( mmsteps /= 1 ) .and. ( imm /= 1 ) ) relaxd = .false.

      call qmmm_timer( 'IterMD', 2 )
    enddo ! istep, end of coordinate-relaxation loop

    if ( constropt ) then
      call restr_update( rt(1), Etot )
      call write_react_crd( Etot, rt(1), istepconstr, na_qm, na_mm, na_u,   &
                            xa, atname, aaname, aanum, nspec, atsym, isa_qm )
      call ioxvconstr( na_u, ucell, xa, va, istepconstr )
    endif
  enddo ! istepconstr, end of constrain optimization loop

  ! Stop siesta process
  if ( qm ) call siesta_quit( 'all' )

  ! Dump last coordinates to output
  if ( writeipl ) then
    if( qm ) then
      write(6,'(/a)')'siesta-qmmm: Last atomic coordinates (Ang) and'//&
                      ' species'
      write(6,"(i6,2x,3f10.5,2x,i3)") ( ia, xa(1,ia) / Ang, xa(2,ia) / Ang, &
                                        xa(3,ia) / Ang, isa_qm(ia), ia = 1, &
                                        na_qm )
    endif
    if ( mm ) then
      write(6,'(/a)') 'siesta-qmmm: Last solvent coordinates (Ang)'
      write(6,'(A4,I7,2x,A4,A4,A,I4,4x,3f8.3)') &
        ( 'ATOM', i, atname(i), aaname(i), 'A', aanum(i), xa(1,na_qm+i) / Ang,&
          xa(2,na_qm+i) / Ang, xa(3,na_qm+i) / Ang, i = 1, na_mm )
    endif
  endif
  call pxfflush(6)

  call mm_dealloc( )

  call de_alloc( isa_qm     , 'isa_qm'     , 'siesta_qmmm' )
  call de_alloc( iza_qm     , 'iza_qm'     , 'siesta_qmmm' )
  call de_alloc( atxres     , 'atxres'     , 'siesta_qmmm' )
  call de_alloc( aanum      , 'aanum'      , 'siesta_qmmm' )
  call de_alloc( blocklist  , 'blocklist'  , 'siesta_qmmm' )
  call de_alloc( blockqmmm  , 'blockqmmm'  , 'siesta_qmmm' )
  call de_alloc( listqmmm   , 'listqmmm'   , 'siesta_qmmm' )
  call de_alloc( graph_layer, 'graph_layer', 'siesta_qmmm' )
  call de_alloc( ng1        , 'ng1'        , 'siesta_qmmm' )
  call de_alloc( multidihe  , 'multidihe'  , 'siesta_qmmm' )
  call de_alloc( multiimp   , 'multiimp'   , 'siesta_qmmm' )
  call de_alloc( atAnge     , 'atAnge'     , 'siesta_qmmm' )
  call de_alloc( atAngm     , 'atAngm'     , 'siesta_qmmm' )
  call de_alloc( atDihe     , 'atDihe'     , 'siesta_qmmm' )
  call de_alloc( atDihm     , 'atDihm'     , 'siesta_qmmm' )
  call de_alloc( atImp      , 'atImp'      , 'siesta_qmmm' )
  call de_alloc( bondxat    , 'bondxat'    , 'siesta_qmmm' )
  call de_alloc( angexat    , 'angexat'    , 'siesta_qmmm' )
  call de_alloc( dihexat    , 'dihexat'    , 'siesta_qmmm' )
  call de_alloc( dihmxat    , 'dihmxat'    , 'siesta_qmmm' )
  call de_alloc( angmxat    , 'angmxat'    , 'siesta_qmmm' )
  call de_alloc( impxat     , 'impxat'     , 'siesta_qmmm' )
  call de_alloc( qmstep     , 'qmstep'     , 'siesta_qmmm' )
  call de_alloc( izs        , 'izs'        , 'siesta_qmmm' )
  call de_alloc( kbond      , 'kbond'      , 'siesta_qmmm' )
  call de_alloc( bondeq     , 'bondeq'     , 'siesta_qmmm' )
  call de_alloc( kAngle     , 'kAngle'     , 'siesta_qmmm' )
  call de_alloc( Angleeq    , 'Angleeq'    , 'siesta_qmmm' )
  call de_alloc( multidihe  , 'multidihe'  , 'siesta_qmmm' )
  call de_alloc( multiimp   , 'multiimp'   , 'siesta_qmmm' )
  call de_alloc( kdihe      , 'kdihe'      , 'siesta_qmmm' )
  call de_alloc( diheeq     , 'diheeq'     , 'siesta_qmmm' )
  call de_alloc( perdihe    , 'perdihe'    , 'siesta_qmmm' )
  call de_alloc( kimp       , 'kimp'       , 'siesta_qmmm' )
  call de_alloc( impeq      , 'impeq'      , 'siesta_qmmm' )
  call de_alloc( perimp     , 'perimp'     , 'siesta_qmmm' )
  call de_alloc( Em         , 'Em'         , 'siesta_qmmm' )
  call de_alloc( Rm         , 'Rm'         , 'siesta_qmmm' )
  call de_alloc( pc         , 'pc'         , 'siesta_qmmm' )

  deallocate( qmattype, atsym, attype, atname, aaname, bondtype,&
              Angletype, dihetype, imptype )

  ! Stop time counter and print final date/time
  call qmmm_timer( 'Siesta-qmmm', 2 )
  call qmmm_timer( 'all', 3 )
  call timestamp('End of run')

#if MPI
  call MPI_Finalize( MPIerror )
#endif

end program SIESTA_QMMM

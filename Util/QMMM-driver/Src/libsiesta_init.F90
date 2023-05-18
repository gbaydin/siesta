module m_libsiesta_init
  !! Initializes the 'siesta' data structures used by the qmmm-driver
  !! program.
  private
  public :: libsiesta_init

  ! Most of the functionality here is not needed, but a careful
  ! analysis is needed before pruning, due to interactions
  ! between sections. The work can be re-used for general refactoring.
contains

  subroutine libsiesta_init()
    !! Calls SIESTA data structure initializations.
    use alloc             , only : re_alloc
    use atomlist          , only : amass, qtot, iza, zvaltot, initatomlists, &
                                   qtots
    use atm_types         , only : species, nspecies
    use chemical          , only : read_chemical_types, number_of_species
    use files             , only : slabel
    use m_energies        , only : DUext, Eharrs, Eions, Ekinion,   &
                                   Emad, Emeta, Emm, Entropy, FreeE
    use m_forces          , only : fa, cfa
    use m_iostruct        , only : write_struct, read_struct
    use m_ioxv            , only : xv_file_read
    use m_mpi_utils       , only : broadcast
    use m_steps           , only : inicoor, fincoor, istp
    use m_struct_init     , only : struct_init
    use m_timestamp       , only : timestamp
    use m_wallclock       , only : wallclock
    use metaforce         , only : initmeta
    use molecularmechanics, only : inittwobody
    use parallel          , only : Node, Nodes, IOnode
    use precision         , only : dp
    use siesta_cmlsubs    , only : siesta_cml_init
    use siesta_geom       , only : na_u, ucell, scell, shape, mscell, xa, &
                                   va, isa
    use siesta_options    , only : atmonly, idyn, struct_only, tempinit,  &
                                   rcoor, sname, nmove, neigwanted, negl, &
                                   charnet, do_pdos, fixspin, ia1, ia2,   &
                                   ifinal, isolve, istart, total_spin
    use sys               , only : die, bye
    use zmatrix           , only : lUseZmatrix, &
                                   write_canonical_ucell_and_Zmatrix
#ifdef MPI
    use mpi_siesta        , only : mpi_comm_world
#endif
    use fdf               , only : fdf_get
    use m_spin            , only : spin
    use memory_log        , only : memory_report
    use reinit_m          , only : reinit
    use spin_subs_m       , only : init_spin

    implicit none
    integer :: iCrd, ispin, neigmin, ispec, nspin, maxk
    logical :: gamma, use_aux_cell


#ifdef MPI
    integer  :: MPIerror  ! Return error code in MPI routines

    ! Initialise MPI and set processor number
    call MPI_Init( MPIerror )
    call MPI_Comm_Rank( MPI_Comm_World, Node , MPIerror )
    call MPI_Comm_Size( MPI_Comm_World, Nodes, MPIerror )
#endif

    IOnode = ( Node == 0 )
    ! Print version information
    if ( IOnode ) then
      write(6,"(/,a,/)") " --- Initializing libsiesta data structures --- "
#ifdef MPI
      if ( Nodes > 1 ) then
        write(6,'(/,a,i4,a)') "* Running on ", Nodes, " nodes in parallel."
      else
        write(6,'(/,a,i4,a)') "* Running in serial mode with MPI."
      endif
#else
      write(6,'(/,a,i4,a)') "* Running in serial mode."
#endif
    endif

    ! Start time counter
    call timer( 'siesta', 0 )
    call timer( 'siesta', 1 )
    call timer( 'Setup', 1 )

    ! Variable initialization.
    DUext = 0.0_dp ; Eharrs  = 0.0_dp ; Entropy = 0.0_dp
    Eions = 0.0_dp ; Ekinion = 0.0_dp ; FreeE   = 0.0_dp
    Emad  = 0.0_dp ; Emeta   = 0.0_dp ; Emm     = 0.0_dp

    call reinit( sname )
    call siesta_cml_init( ) ! Initialize CML (relies on reinit)
    call memory_report( level     = fdf_get('alloc_report_level',0), &
                        file      = trim(slabel)//'.alloc', &
                        threshold = fdf_get('alloc_report_threshold', 0._dp), &
                        printNow  = .false. )

    ! Initialise force field component
    call inittwobody( )

    ! Initialize pseudopotentials and atomic orbitals
    call read_chemical_types( )
    nspecies = number_of_species()
    allocate( species(nspecies) )
    do ispec = 1, nspecies
      species(ispec)%vna%cutoff = 10.0_dp
    enddo

    atmonly = fdf_get( 'Atom-Setup-Only', .false. )
    if ( atmonly ) call bye("End of atom setup")

    ! Read geometry and initialize atom lists.
    call struct_init()   ! Sets na_u, isa, ucell
    call initatomlists() ! Sets iza

    ! Early exit if only checking the structure.
    struct_only = fdf_get( 'Output-Structure-Only', .false. )

    if ( IONode ) then
      call write_struct( ucell, na_u, isa, iza, xa )
      if ( lUseZmatrix ) &
        call write_canonical_ucell_and_Zmatrix( filename = &
                                                "OUT.UCELL.ZMATRIX.INITIAL" )
    endif
    if ( struct_only ) call bye( "End of structure processing." )
    ! End of Initial Structure Processing.

    if ( Node == 0 ) then
      write(6,'(/,a,20("*"),a,28("*"))') "siesta: ", " Simulation parameters "
      write(6,'(a)') 'siesta:'
      write(6,'(a)') 'siesta: The following are some of the parameters'//&
                     ' of the simulation.'
      write(6,'(a)') 'siesta: A complete list of the parameters '// &
                     'used, including default values,'
      write(6,'(a,a)') 'siesta: can be found in file out.fdf'
      write(6,'(a)') 'siesta:'
    endif

    ! Allocate other arrays based on read sizes
    nullify( fa, cfa )
    call re_alloc( fa , 1, 3, 1, na_u, "fa" , "siesta_init" )
    call re_alloc( cfa, 1, 3, 1, na_u, "cfa", "siesta_init" )

    call init_spin()

    nspin = spin%H
    call read_options( na_u, nspecies, nspin )

    qtot = qtot - charnet ! qtot set in initatomlists, charnet set in redata

    if ( IOnode ) then
      write(6,fmt="(a,f12.6)") "Total number of electrons: ", qtot
      write(6,fmt="(a,f12.6)") "Total ionic charge: "       , zvaltot
    endif

    ! Warn the user: if not doing a direct optimization, the Zmatrix
    ! coordinates are no longer updated. Only coordinates are treated.
    if ( lUseZmatrix ) then
      if ( idyn /= 0 ) then
        write(6,"(a)") " WARNING: Zmatrix form will be used only for input !"
        write(0,"(a)") " WARNING: Zmatrix form will be used only for input !"
      endif
    endif

    ! Calculate spin populations for fixed spin case...
    if ( fixspin ) then
      if ( .not.spin%Col ) call die( 'siesta: ERROR: ' //&
             'You can only fix the spin of the system' //&
             ' for collinear spin polarized calculations.' )

      qtots(1) = (qtot + total_spin) * 0.5_dp
      qtots(2) = (qtot - total_spin) * 0.5_dp
      if ( IOnode ) then
        write(6,"(a,f12.6)") 'Total number of UP electrons: '  , qtots(1)
        write(6,"(a,f12.6)") 'Total number of DOWN electrons: ', qtots(2)
      endif
    else
      ! Distribute electrons equally per spin
      ! (For spin%spinor = 1, qtots(2) should not be referenced)
      qtots(:) = qtot / spin%spinor
    endif

    ! Madelung correction for charged systems.
    if ( abs(charnet) > 1.0e-10_dp) call madelung( ucell, shape, charnet, Emad )

    ! Initialise metadynamic forces if required
    call initmeta( )

    if ( idyn == 0) then
      inicoor = 0
      fincoor = nmove
    else if ( (idyn >= 1) .and. (idyn <= 5) ) then
      inicoor = istart
      fincoor = ifinal
    else if ( idyn == 6 ) then
      inicoor = 0
      fincoor = (ia2-ia1+1)*3*2
    else if ( idyn == 7 ) then
      call die( "'PHONON' support is deprecated" )

    else if ( idyn == 8 ) then
      inicoor = 0
      fincoor = huge(1)
    else
      call die('siesta: Wrong value for idyn.')
    endif

    ! Build initial velocities according to Maxwell-Bolzmann distribution.
    if ( (idyn /= 0) .and. (idyn /= 6) .and. (.not. xv_file_read) ) &
      call vmb( na_u, tempinit, amass, xa, isa, va )

    istp = 0
    call timer( 'Setup', 2 )
    if ( ionode ) call pxfflush( 6 )

  end subroutine libsiesta_init
end module m_libsiesta_init

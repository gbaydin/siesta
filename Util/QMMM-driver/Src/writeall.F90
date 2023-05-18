module qmmm_write
  !! This module contains subroutines that handle the output for the
  !! QMMM driver.
  use precision, only : dp

  implicit none
  public :: wri_set_filenames
  public :: write_energy
  public :: write_react_crd
  public :: write_input_debug
  public :: write_lab
  public :: write_restr
  public :: write_pdbcrd

  private
  real(dp), parameter :: Ang = 1.0_dp / 0.529177_dp
  real(dp), parameter :: eV  = 1.0_dp / 13.60580_dp

  character(len=224) :: system_label
    !! Backup of the system label to avoid multiple passes.
  character(len=255) :: fname_ene
    !! Energy and temperature output file.
  character(len=255) :: fname_cpdb
    !! PDB file when running restrained optimizations.
  character(len=255) :: fname_cene
    !! Energy output file when running restrained optimizations.
  character(len=255) :: fname_pdbi
    !! Initial structure PDB file.
  character(len=255) :: fname_pdbl
    !! Last structure PDB file.
  character(len=255) :: fname_mcrd
    !! MDCRD file with the trajectory.
  character(len=255) :: fname_wrt
  character(len=255) :: fname_fdf
    !! Input fdf file.
contains

  subroutine wri_set_filenames( slabel )
    !! Sets filenames for all outputs in order to avoid re-setting
    !! them every time.
    implicit none
    character(len=*)  , intent(in) :: slabel
      !! System label (root name).

    system_label = trim(slabel)
    fname_ene    = trim(slabel) // '.ene'
    fname_cpdb   = trim(slabel) // '.ctr.pdb'
    fname_cene   = trim(slabel) // '.ctr.ene'
    fname_pdbi   = trim(slabel) // '.init.pdb'
    fname_mcrd   = trim(slabel) // '.mdcrd'
    fname_pdbl   = trim(slabel) // '.last.pdb'
    fname_wrt    = trim(slabel) // '.wrt'
    fname_fdf    = trim(slabel) // '.fdf'
  end subroutine wri_set_filenames

  subroutine write_energy( istp, dt, Epot, Ekin, temper, natoms, cfa )
    !! Writes energy contributions and temperature to a *.ene file.

    use precision          , only : dp
    use siesta_qmmm_options, only : opt_idyn, fc_idyn

    implicit none
    integer , intent(in) :: istp
      !! Current MD step.
    real(dp), intent(in) :: dt
      !! Time step in fs.
    real(dp), intent(in) :: Epot
      !! Potential energy of the system.
    real(dp), intent(in) :: Ekin
      !! Kinetic energy of the system.
    real(dp), intent(in) :: temper
      !! Average temperature of the system.
    integer , intent(in) :: natoms
      !! Number of atoms in unit cell.
    real(dp), intent(in) :: cfa(3,natoms)
      !! Atomic (constrained) forces.

    integer  :: funit
    real(dp) :: cfmax
    external :: io_assign, io_close

    cfmax = maxval( abs(cfa) )

    call io_assign( funit )
    open( funit, file = fname_ene, form = 'formatted', position = 'append', &
          status = 'unknown' )

    if ( opt_idyn .or. fc_idyn ) then
      if ( istp == 0 ) &
        write( funit, * ) '#step   Energy(eV)   Max. Force (eV/Ang)   '
      write( funit, '(i5,2x,F14.7,2x,F14.7)' ) istp, Epot / eV, cfmax * Ang / eV
    else
      if ( istp == 1 ) &
        write( funit, * ) '# time(fs)      K.E.(eV)     P.E.(ev)      '//&
                          'T.E.(eV)    Temp(k)'
        write( funit, '(F9.2,2x,F12.4,2x,F12.4,2x,F12.4,2x,F7.2)' ) &
          istp * dt, Ekin / eV, Epot / eV, (Epot + Ekin) / eV, temper
    endif

    call io_close( funit )
  end subroutine write_energy

  subroutine write_pdbcrd( naqm, rclas, natot, istp, wricoord, namm, atname, &
                        aaname, aanum, nesp, atsym, isa, list, block, mmcell )

    !! Writes atomic coordinates to an output *.pdb file.
    use linkatoms, only : numlink, rlink, resonance
    use precision, only : dp
    use sys      , only : die

    implicit none
    integer         , intent(in) :: naqm
      !! Number of QM atoms.
    integer         , intent(in) :: namm
      !! Number of MM atoms.
    integer         , intent(in) :: natot
      !! Total number of QM+MM atoms.
    integer         , intent(in) :: istp
      !! Current MD step.
    integer         , intent(in) :: wricoord
      !! Every wricoord steps we write the MDCRD file too.
    real(dp)        , intent(in) :: rclas(3,natot)
      !! Atomic coordinates.
    character(len=4), intent(in) :: atname(namm)
      !! Atom names for the MM region.
    character(len=4), intent(in) :: aaname(namm)
      !! Residue names for each atom in the MM region.
    integer         , intent(in) :: aanum(namm)
      !! Residue indices for each atom in the MM region.
    integer         , intent(in) :: nesp
      !! Total number of different atomic species.
    character(len=2), intent(in) :: atsym(nesp)
      !! Atom symbols for each species.
    integer         , intent(in) :: isa(naqm)
      !! Species index for QM atoms.
    integer         , intent(in) :: list(namm)
      !! List of "active" QM-MM atoms.
    integer         , intent(in) :: block(namm)
      !! Whether the atom is constrained.
    real(dp)        , intent(in) :: mmcell(3,3)
      !! Simulation cell.

    character(len=30) :: title
    character(len=4)  :: ch
    character(len=1)  :: chain(natot)
    integer           :: unitp, unitc, unitl, iat, ios
    logical           :: foundc
    real(dp)          :: degtorad

    logical , save    :: frstme = .true.
    real(dp), save    :: cell_a, cell_b, cell_c, &
                         cell_alp, cell_bet, cell_gam

    chain(1:natot) = 'A'
    do iat = 1, namm
      if( list(iat)  == 0 ) chain(iat+naqm) = 'L'
      if( block(iat) == 0 ) chain(iat+naqm) = 'B'
      if( (list(iat) == 0) .and. (block(iat) == 0) ) chain(iat+naqm) = 'C'
    enddo

    if ( frstme ) then
      degtorad = 4.0_dp * atan( 1.0_dp ) / 180.0_dp
      call uncell( mmcell, cell_a, cell_b, cell_c, cell_alp, &
                   cell_bet, cell_gam, degtorad )

      ! Writes initial PDB coords in .init.pdb file
      call io_assign( unitp )
      open( unitp, file = fname_pdbi, form = 'formatted', status = 'unknown' )
      write( unitp, '(A,3(F9.3),3(F7.2),A)' ) 'CRYST1', &
        cell_a / Ang, cell_b / Ang, cell_c / Ang, &
        cell_alp, cell_bet, cell_gam, ' P 1           1'

      do iat = 1, naqm
        write( unitp, '(A4,I7,2x,A2,2x,A4,A,I4,4x,3f8.3)' ) &
          'ATOM', iat, atsym(isa(iat)), 'STO ', chain(iat), iat, &
          rclas(1,iat) / Ang, rclas(2,iat) / Ang, rclas(3,iat) / Ang
      enddo

      if ( namm > 9999 ) then
        do iat = 1, namm
          write( unitp, '(A4,I7,2x,A4,A4,I5,4x,3f8.3)' ) &
            'ATOM', naqm+iat, atname(iat), aaname(iat), aanum(iat), &
            rclas(1,iat+naqm) / Ang, rclas(2,iat+naqm) / Ang,       &
            rclas(3,iat+naqm) / Ang
        enddo
      else
        do iat = 1, namm
          write( unitp, '(A4,I7,2x,A4,A4,A,I4,4x,3f8.3)' ) &
            'ATOM', naqm+iat, atname(iat), aaname(iat), chain(naqm+iat),  &
            aanum(iat), rclas(1,iat+naqm) / Ang, rclas(2,iat+naqm) / Ang, &
            rclas(3,iat+naqm) / Ang
        enddo
      endif

      do iat = 1, numlink
      write( unitp, '(A4,I7,2x,A2,2X,A4,A,I4,4x,3f8.3)' ) &
        'ATOM', naqm+namm+iat, atsym(resonance(1)%isa(iat)), 'LA  ', 'A', &
        iat, rlink(1,1,iat) / Ang, rlink(1,2,iat) / Ang,  rlink(1,3,iat) / Ang
      enddo
      write( unitp, '(A3)' ) 'END'
      call io_close( unitp )

      ! Writes in .crd file at begining
      inquire( file = fname_mcrd, exist = foundc )
      if ( foundc ) then
        call io_assign( unitc )
        open( unitc, file = fname_mcrd, status = 'old' )
        read( unitc, '(a30)', iostat = ios ) title
        if ( ios /= 0 ) &
          call die ('write_pdbcrd: Problem while reading from CRD file.' )

        call io_close( unitc )

        ch = title(1:4)
        if ( ch /= 'File' ) then
          call io_assign( unitc )
          open( unitc, file = fname_mcrd, form = 'formatted', &
                status = 'unknown' )
          write( unitc, '(20a)' ) 'File CRD'
          call io_close( unitc )
        endif
      else
        call io_assign( unitc )
        open( unitc, file = fname_mcrd, form = 'formatted', &
              status = 'unknown' )
        write( unitc, '(20a)' ) 'File CRD'
        call io_close( unitc )
      endif

      frstme = .false.
    endif ! frstme
    call pxfflush( 6 )

    ! Writes in the .crd file if needed.
    if ( mod(istp, wricoord) == 0 ) then
      call io_assign( unitc )
      open( unitc, file = fname_mcrd, form = 'formatted', position = 'append',&
            status = 'unknown' )
      write( unitc, '(10F8.3)' ) ( rclas(1:3,iat)   / Ang, iat = 1, natot ), &
                                 ( rlink(1,1:3,iat) / Ang, iat = 1, numlink )
      call io_close( unitc )
    endif

    ! Writes current coordinates in PDB format on the .last.pdb file.
    call io_assign( unitl )
    open( unitl, file = fname_pdbl, form = 'formatted', status = 'unknown' )
    write( unitl, '(A,3(F9.3),3(F7.2),A)' ) 'CRYST1', &
      cell_a / Ang, cell_b / Ang, cell_c / Ang, &
      cell_alp, cell_bet, cell_gam, ' P 1           1'

    do iat = 1, naqm
      write( unitl, '(A4,I7,2x,A2,2x,A4,A,I4,4x,3f8.3)' ) &
        'ATOM', iat, atsym(isa(iat)), 'STO ', chain(iat), iat, &
        rclas(1,iat) / Ang, rclas(2,iat) / Ang, rclas(3,iat) / Ang
    enddo

    if ( namm > 9999 ) then
      do iat = 1, namm
        write( unitl, '(A4,I7,2x,A4,A4,I5,4x,3f8.3)' ) &
          'ATOM', naqm+iat, atname(iat), aaname(iat), aanum(iat), &
          rclas(1,naqm+iat) / Ang, rclas(2,naqm+iat) / Ang,       &
          rclas(3,naqm+iat) / Ang
      enddo
    else
      do iat = 1, namm
        write( unitl, '(A4,I7,2x,A4,A4,A,I4,4x,3f8.3)' ) &
          'ATOM', naqm+iat, atname(iat), aaname(iat), chain(naqm+iat), &
          aanum(iat), rclas(1,naqm+iat) / Ang, rclas(2,naqm+iat) / Ang, &
          rclas(3,naqm+iat) / Ang
      enddo
    endif

    do iat = 1, numlink
      write( unitl, '(A4,I7,2x,A2,2X,A4,A,I4,4x,3f8.3)' ) &
        'ATOM', naqm+namm+iat, atsym(resonance(1)%isa(iat)), 'LA  ', 'A', &
        iat, rlink(1,1,iat) / Ang, rlink(1,2,iat) / Ang,  rlink(1,3,iat) / Ang
    enddo
    write( unitl, '(A3)' ) 'END'
    call io_close( unitl )
  end subroutine write_pdbcrd

  subroutine write_react_crd( Etots, rtot, irestrstep, naqm, namm, natot, rclas, &
                              atname, aaname, aanum, nesp, atsym, isa )
    !! Writes the reaction coordinate and its associated PDB file.
    use precision, only : dp

    implicit none
    real(dp)        , intent(in) :: Etots
      !! Total energy.
    real(dp)        , intent(in) :: rtot
      !! Total coordinate value.
    integer         , intent(in) :: naqm
      !! Number of QM atoms.
    integer         , intent(in) :: namm
      !! Number of MM atoms.
    integer         , intent(in) :: natot
      !! Total number of QM+MM atoms.
    integer         , intent(in) :: irestrstep
      !! Current restrained optimization step.
    real(dp)        , intent(in) :: rclas(3,natot)
      !! Atomic coordinates.
    character(len=4), intent(in) :: atname(namm)
      !! Atom names for the MM region.
    character(len=4), intent(in) :: aaname(namm)
      !! Residue names for each atom in the MM region.
    integer         , intent(in) :: aanum(namm)
      !! Residue indices for each atom in the MM region.
    integer         , intent(in) :: nesp
      !! Total number of different atomic species.
    character(len=2), intent(in) :: atsym(nesp)
      !! Atom symbols for each species.
    integer         , intent(in) :: isa(naqm)
      !! Species index for QM atoms.

    integer           iat, funit

    ! Writes .rce file
    call io_assign( funit )
    open( funit, file = fname_cene, form = 'formatted', position = 'append', &
          status = 'unknown' )
    write( funit, '(F10.4,2x,F14.7)' ) rtot, Etots / eV
    call io_close( funit )

    ! Writes .rcg file
    call io_assign( funit )
    open( funit, file = fname_cpdb, form = 'formatted', position = 'append', &
          status = 'unknown' )
    write( funit, '(A4,I7,2x,A2,2x,A4,A,I4,4x,3f8.3)' )

    do iat = 1, naqm
      write( funit, '(A4,I7,2x,A2,2x,A4,A,I4,4x,3f8.3)' ) &
            'ATOM', iat, atsym(isa(iat)), 'STO ', 'A', iat, &
            rclas(1,iat) / Ang, rclas(2,iat) / Ang, rclas(3,iat) / Ang
    enddo
    do iat = 1, namm
      write( funit, '(A4,I7,2x,A4,A4,A,I4,4x,3f8.3)' ) &
             'ATOM', naqm+iat, atname(iat), aaname(iat), 'A', &
             aanum(iat), rclas(1,naqm+iat) / Ang, rclas(2,naqm+iat) / Ang, &
             rclas(3,naqm+iat) / Ang
    enddo
    write( funit, '(A3,i3)' ) 'END', irestrstep
    call io_close( funit )
  end subroutine write_react_crd

  subroutine write_input_debug( na_mm, na_qm, nspec, isa, rclas, mmcell, mmonly )
    !! Writes again the fdf input file with modifications.
    use fdf                , only : fdf_integer, fdf_string
    use linkatoms          , only : numlink, rlink, num_resonances, resonance
    use m_qmmm_fdf         , only : chrlen_qmmm, leqi
    use precision          , only : dp
    use siesta_qmmm_options, only : fc_idyn
    use sys                , only : die

    implicit none
    integer , intent(in) :: na_qm
      !! Number of QM atoms.
    integer , intent(in) :: na_mm
      !! Number of MM atoms.
    integer , intent(in) :: nspec
      !! Total number of different atomic species.
    integer , intent(in) :: isa(na_qm)
      !! Species index for QM atoms.
    real(dp), intent(in) :: rclas(3,na_qm+na_mm)
      !! Atomic coordinates.
    real(dp), intent(in) :: mmcell(3,3)
      !! Simulation cell.
    logical , intent(in) :: mmonly
      !! Whether this is an MM only simulation.

    character(len=255) :: fileout
    character(len=150) :: lineaux
    character(len=22)  :: acf
    integer            :: nlines, unit, iunit, ios, iat, ireson, &
                          iline, local_ia1, local_ia2
    real(dp)           :: fscale
    logical            :: paobasis_read_flag

    character(len=150), allocatable :: line(:)
    integer           , allocatable :: length(:)


    paobasis_read_flag = .false.
    allocate( line(100000), length(100000) )
    call io_assign( iunit )
    open( iunit, file = fname_fdf )

    iline = 1
    ios   = 0
    do while ( .true. )
      read( iunit, iostat = ios, fmt = '(a)' ) line(iline)
      if ( ios /= 0 ) exit

      call chrlen_qmmm( line(iline), 0, length(iline) )
      if ( length(iline) /= 0 ) iline = iline +1
    enddo

    nlines = iline - 1
    call io_close( iunit )

    ! Format of atomic coordinates
    acf = fdf_string( 'AtomicCoordinatesFormat', 'Ang' )

    fscale = 1.0_dp
    if ( leqi(acf,'NotScaledCartesianBohr') .or. leqi(acf,'Bohr') ) then
      write( 6, '(a,a)' ) &
        'write_input_debug: Atomic-coordinates input format  = ', &
        '    Cartesian coordinates (in Bohr)'
    elseif ( leqi(acf,'NotScaledCartesianAng') .or. leqi(acf,'Ang') ) then
      fscale = 0.529177_dp
      write( 6, '(a,a)' ) &
        'write_input_debug: Atomic-coordinates input format  = ',&
        '    Cartesian coordinates (in Ang)'
    else
      write( 6, "(/,'write_input_debug: ',73(1h*))")
      write( 6, "('write_input_debug:                  INPUT ERROR')")
      write( 6, '(2a)' ) &
        'write_input_debug: You must use one of the following', &
        'coordinate options:'
      write( 6, '(a)' ) &
        'write_input_debug:     - NotScaledCartesianBohr (or '//&
        'Bohr)'
      write( 6, '(a)' ) &
        'write_input_debug:     - NotScaledCartesianAng (or '//&
        'Ang) '
      write( 6, "('read: ',73(1h*))")
      call die( 'Wrong coordinates unit.' )
    endif

    do ireson = 1, num_resonances
      if ( mmonly ) then
        fileout = 'INPUT_DEBUG'
      else
        fileout = trim(resonance(ireson)%path)//'INPUT_DEBUG'
      endif

      call io_assign( unit )
      open( unit, file = fileout)

      write( unit, fmt = '(a)' ) 'LatticeConstant   1.0   Bohr'
      write( unit, fmt = '(a)' ) '%block LatticeVectors'

      do iline = 1, 3
        write( unit, fmt = '(3(2x,f20.14))' ) &
          mmcell(1,iline), mmcell(2,iline), mmcell(3,iline)
      enddo
      write( unit, fmt = '(a,/)' ) '%endblock LatticeVectors'

      iline = 0
      do while ( .true. )
        iline = iline +1

        if ( iline > nlines ) exit
        lineaux = line(iline)

        if ( lineaux(1:10) == 'SystemName' ) then
          write( unit, '(a,2x,a)' ) 'SystemName', system_label

        elseif ( lineaux(1:11) == 'SystemLabel' ) then
          if ( mmonly ) then
            write( unit, '(a,2x,a)' ) 'SystemLabel', system_label
          else
            write( unit, '(a)' ) lineaux(1:length(iline))
          endif
        elseif ( lineaux(1:12) == 'MD.UseSaveXV' ) then
          ! Do nothing
        elseif ( lineaux(1:12) == 'DM.UseSaveDM' ) then
          ! Do nothing
        elseif ( lineaux(1:11) == 'WriteMDXmol' ) then
          write( unit, '(a)' ) 'WriteMDXmol .false.'
        elseif ( lineaux(1:11) == 'WriteMDXmol' ) then
          write( unit, '(a)' ) 'WriteMDXmol .false.'
        elseif ( lineaux(1:15) == 'NumberOfSpecies' ) then
          if ( .not. mmonly ) &
            write( unit, '(a,2X,I5)' ) 'NumberOfSpecies   ', nspec+1
        elseif ( lineaux(1:13) == 'NumberOfAtoms' ) then
          if ( .not. mmonly ) &
            write( unit, '(a,3x,I6)' ) 'NumberOfAtoms ', na_qm+na_mm+numlink
        elseif ( lineaux(1:15) == 'LatticeConstant' ) then
          ! Do nothing
        elseif ( lineaux(1:21) == '%block LatticeVectors' ) then
          ! Jump 4 lines
          iline = iline + 4
        elseif ( lineaux(1:17) == '%block LatticeParameters' ) then
          ! Jump 2 lines
          iline = iline + 2
        elseif ( lineaux(1:27) == '%block ChemicalSpeciesLabel' ) then
          if ( mmonly ) then
            do while ( .true. )
              iline   = iline +1
              lineaux = line(iline)
              if ( lineaux(1:9) == '%endblock' ) exit
            enddo
          else
            write( unit, '(a)' ) lineaux(1:length(iline))
          endif
        elseif ( lineaux(1:30) == '%endblock ChemicalSpeciesLabel' ) then
          if ( .not. mmonly ) then
            write( unit, '(I2,2X,A)' ) nspec+1, '-1  MM'
            write( unit, '(a)' ) '%endblock ChemicalSpeciesLabel'
            write( unit, '(a)' ) '%block AtomicCoordinatesAndAtomicSpecies'

            if ( na_qm > 0 ) then
              do iat = 1, na_qm
                write( iunit, '(1X,3F20.14,I4)' ) fscale * rclas(1:3,iat), &
                                                 isa(iat)
              enddo
            endif
            if ( na_mm > 0) then
              do iat = 1, na_mm
                write( iunit, '(1X,3F20.14,I4)' ) fscale * rclas(1:3,na_qm+iat),&
                                                 nspec+1
              enddo
            endif
            if ( numlink > 0 ) then
              do iat = 1, numlink
                write( iunit, '(1X,3F20.14,I4)' ) rlink(ireson,1:3,iat) * &
                                     fscale, resonance(ireson)%isa(iat)
              enddo
            endif
            write( unit, '(a)' ) '%endblock AtomicCoordinatesAndAtomicSpecies'
          endif
        elseif ( lineaux(1:40) == '%block AtomicCoordinatesAndAtomicSpecies' )&
          then

          do while ( .true. )
            iline   = iline +1
            lineaux = line(iline)
            if ( lineaux(1:9) == '%endblock' ) exit
          enddo
        elseif ( lineaux(1:19) == '%block PAO.Basis' ) then
          if ( mmonly ) then
            iline   = iline +1
            lineaux = line(iline)
            if ( lineaux(1:9) == '%endblock' ) exit
          else
            write( unit, '(a)' ) lineaux(1:length(iline))
          endif
        elseif ( lineaux(1:19) == '%endblock PAO.Basis' ) then
          write( unit,fmt = '(A)' ) 'MM    0    0.00000'
          write( unit,fmt = '(a)' ) '%endblock PAO.Basis'
          paobasis_read_flag=.true.

        elseif ( lineaux(1:22) == '%block SoluteAtomTypes' ) then
          do while ( .true. )
            iline   = iline +1
            lineaux = line(iline)
            if ( lineaux(1:25) == '%endblock SoluteAtomTypes' ) exit
          enddo
        elseif ( lineaux(1:19) == '%block SolventInput' ) then
          do while ( .true. )
            iline   = iline +1
            lineaux = line(iline)
            if ( lineaux(1:22) == '%endblock SolventInput' ) exit
          enddo
        elseif ( lineaux(1:19) == '%block CutOffRadius' ) then
          do while ( .true. )
            iline   = iline +1
            lineaux = line(iline)
            if ( lineaux(1:22) == '%endblock CutOffRadius' ) exit
          enddo
        elseif ( lineaux(1:20) == 'NumberOfSolventAtoms' ) then
          if ( mmonly ) then
            write( unit, '(a)' ) 'NumberOfSpecies   1'
            write( unit, '(a)' ) '%block ChemicalSpeciesLabel'
            write( unit, '(A)' ) ' 1   -1  MM'
            write( unit, '(a)' ) '%endblock ChemicalSpeciesLabel'
            write( unit, '(a,3x,I6)' ) 'NumberOfAtoms ', na_mm
            write( unit, '(a,a)' ) 'AtomicCoordinatesFormat  ',acf
            write( unit, '(a)' ) '%block AtomicCoordinatesAndAtomicSpecies'
            if ( na_mm > 0 ) then
              do iat = 1, na_mm
                write( iunit, '(1X,3F12.6,I4)' ) fscale * rclas(1:3,iat), 1
              enddo
            endif
            write( unit, '(a)' ) '%endblock AtomicCoordinatesAndAtomicSpecies'

            write( unit, fmt = '(a)' ) '%block PAO.Basis'
            write( unit, fmt = '(A)' ) ' MM    0    0.00000'
            write( unit, fmt = '(a)' ) '%endblock PAO.Basis'
          endif
        elseif ( lineaux(1:12) == 'MD.TypeOfRun' ) then
          if (fc_idyn .and. ( .not. mmonly ) ) then
            ! First and last atoms to displace for calculation of
            ! force constants
            local_ia1 = fdf_integer( 'MD.FCfirst' , 1 )
            local_ia2 = fdf_integer( 'MD.FClast'  , na_mm+na_qm )

            if ( local_ia1 > (na_mm + na_qm) ) local_ia1 = na_mm
            if ( local_ia2 > (na_mm + na_qm) ) local_ia2 = na_mm
            write( iunit, '(a)' ) 'MD.TypeOfRun    FC'
            write( iunit, '(a,2x,I6)' ) 'MD.FCfirst', local_ia1
            write( iunit, '(a,2x,I6)' ) 'MD.FClast' , local_ia2
          else
            write( unit, '(a)' ) trim( lineaux )
          endif
        elseif ( lineaux(1:10) == 'MD.FCfirst' ) then
          ! Do nothing
        elseif ( lineaux(1:9) == 'MD.FClast' ) then
          ! Do nothing
        elseif ( lineaux(1:10) == 'LongOutput' ) then
          ! Do nothing
        elseif ( lineaux(1:12) == 'WriteKpoints' ) then
          ! Do nothing
        elseif ( lineaux(1:16) == 'WriteEigenvalues' ) then
          ! Do nothing
        elseif ( lineaux(1:11) == 'WriteKbands' ) then
          ! Do nothing
        elseif ( lineaux(1:10) == 'WriteBands' ) then
          ! Do nothing
        elseif ( lineaux(1:18) == 'WriteWaveFunctions' ) then
          ! Do nothing
        elseif ( lineaux(1:16) == 'WriteMullikenPop' ) then
          write( iunit, '(a)' ) 'WriteMullikenPop  0'
        elseif ( lineaux(1:27) == '%block LocalDensityOfStates' ) then
          ! Jump 2 more lines to end of block
          iline = iline +2
        elseif ( lineaux(1:31) == '%block ProjectedDensityOfStates' ) then
          !     Jump 2 more lines to end of block
          iline = iline +2
        elseif ( lineaux(1:24) == '%block PolarizationGrids' ) then
          !     Jump 4 more lines to end of block
          iline = iline +4
        elseif ( lineaux(1:10) == 'COOP.Write' ) then
          ! Do nothing
        elseif ( lineaux(1:7) == 'SaveRho' ) then
          ! Do nothing
        elseif ( lineaux(1:12) == 'SaveDeltaRho' ) then
          ! Do nothing
        elseif ( lineaux(1:26) == 'SaveElectrostaticPotential' ) then
          ! Do nothing
        elseif ( lineaux(1:18) == 'SaveTotalPotential' ) then
          ! Do nothing
        elseif ( lineaux(1:15) == 'SaveIonicCharge' ) then
          ! Do nothing
        elseif ( lineaux(1:15) == 'SaveTotalCharge' ) then
          ! Do nothing
        elseif ( lineaux(1:18) == 'OpticalCalculation' ) then
          ! Do nothing
        elseif ( lineaux(1:18) == 'BornCharge' ) then
          ! Do nothing
        else
          write( unit, '(a)' ) lineaux(1:length(iline))
        endif
      enddo

      if ( .not. paobasis_read_flag ) then
        write( unit,fmt = '(a)' ) '%block PAO.Basis'
        write( unit,fmt = '(A)' ) 'MM    0    0.00000'
        write( unit,fmt = '(a)' ) '%endblock PAO.Basis'
      endif
      write( unit, '(a)' ) 'WriteXML .false.'
      write( unit, '(a)' ) 'MD.UseSaveXV .false.'
      write( unit, '(a)' ) 'DM.UseSaveDM .false.'

      call io_close( unit)
    enddo
    deallocate( line, length )
  end subroutine write_input_debug

  subroutine write_lab( siestaslabel, do_mm, na_qm, isa, rqm, null_mm_charges, &
                        coulombtype, rcut_qmmm, rcut_density, rcut_ew, &
                        do_smooth, smooth_l, electr_l )
    !! Writes an additional fdf for SIESTA to read as an interface.
    use fdf                , only : fdf_string
    use linkatoms          , only : numlink, rlink, num_resonances, resonance
    use m_qmmm_fdf         , only : chrlen_qmmm, leqi
    use precision          , only : dp
    use siesta_qmmm_options, only : new_siesta
    use sys                , only : die

    implicit none
    character(len=*) , intent(in) :: siestaslabel
      !! Special filename for files read by siesta.
    integer          , intent(in) :: na_qm
      !! Number of QM atoms.
    logical          , intent(in) :: do_mm
      !! Whether we are doing MM.
    integer          , intent(in) :: isa(na_qm)
      !! Species index for QM atoms.
    real(dp)         , intent(in) :: rqm(3,na_qm)
      !! Atomic coordinates for the QM region.
    logical          , intent(in) :: null_mm_charges
      !! Whether all MM partial charges are null.
    character(len=10), intent(in) :: coulombtype
      !! Either ewald or cut-off coulomb interaction types.
    real(dp)         , intent(in) :: rcut_qmmm
      !! Cut-off radius for QM-MM interactions.
    real(dp)         , intent(in) :: rcut_density
      !! Cut-off radius for partial charge-density point proximity.
    real(dp)         , intent(in) :: rcut_ew
      !! Cut-off radius for Ewald direct summations.
    logical          , intent(in) :: do_smooth
      !! Whether we are using a smoothing potential.
    real(dp)         , intent(in) :: smooth_l
      !! Smoothing region length when using smoothing potentials.
    real(dp)         , intent(in) :: electr_l
      !! Electrode region length when using smoothing potentials.

    character(len=10)  :: chsn
    character(len=11)  :: chsl, chmdx
    character(len=12)  :: chtr
    character(len=13)  :: chna
    character(len=22)  :: acf
    character(len=23)  :: chlv
    character(len=40)  :: chcas
    character(len=150) :: lineaux
    character(len=255) :: fileout
    integer            :: iline, ivec, iat, nlines, unit, iunit, ireson, ios
    real(dp)           :: fscale

    character(len=150), allocatable :: line(:)
    integer           , allocatable :: length(:)

    call io_assign( iunit )
    open( iunit, file = fname_fdf )
    allocate( line(100000), length(100000) )

    iline = 1
    ios   = 0
    do while ( .true. )
      read( iunit, fmt = '(a)', iostat = ios ) line(iline)
      if ( ios /= 0 ) exit

      call chrlen_qmmm( line(iline), 0, length(iline) )
      if ( length(iline) /= 0 ) iline = iline +1
    enddo

    nlines = iline -1
    call io_close( iunit )

    ! Format of atomic coordinates
    acf = fdf_string( 'AtomicCoordinatesFormat', 'Ang' )

    fscale = 1.0_dp
    if ( leqi(acf, 'NotScaledCartesianBohr') .or. leqi(acf, 'Bohr') ) then
      write( 6, '(a,a)' ) 'write_lab: Atomic-coordinates input format  = ',&
                          '    Cartesian coordinates (in Bohr)'
    else if (leqi(acf, 'NotScaledCartesianAng') .or. leqi(acf, 'Ang' ) ) then
      fscale = 0.529177_dp
      write( 6, '(a,a)' ) 'write_lab: Atomic-coordinates input format  = ',&
                          '    Cartesian coordinates (in Ang)'
    else
      write( 6, "(/, 'write_lab: ',73(1h*))")
      write( 6, "('write_lab:                  INPUT ERROR' )")
      write( 6, '(2a)' ) 'write_lab: You must use one of the following', &
                         'coordinate options:'
      write( 6, '(a)' ) 'write_lab:     - NotScaledCartesianBohr (or '//&
                        'Bohr)'
      write( 6, '(a)' ) 'write_lab:     - NotScaledCartesianAng (or '//&
                        'Ang) '
      write( 6, "('read: ',73(1h*))")
      call die( 'Wrong coordinates unit.' )
    endif

    do ireson = 1, num_resonances
      fileout = trim( trim(resonance(ireson)%path) // siestaslabel ) // '.fdf'

      call io_assign( unit )
      open( unit, file = fileout)

      iline = 0
      do while ( .true. )
        iline = iline +1
        if ( iline > nlines ) exit

        lineaux = line(iline)
        chsn = lineaux(1:10) ; chsl  = lineaux(1:11) ; chtr  = lineaux(1:12)
        chna = lineaux(1:13) ; chmdx = lineaux(1:11) ; chcas = lineaux(1:40)
        chlv = lineaux(1:21)

        if ( chsn == 'SystemName' ) then
          write( unit, '(a,2x,a)' ) 'SystemName', siestaslabel
        elseif ( chsl == 'SystemLabel' ) then
          write( unit, '(a,2x,a)' ) 'SystemLabel', siestaslabel
        elseif ( chtr == 'MD.TypeOfRun' ) then
          if ( new_siesta ) then
            write( unit, '(a)' ) 'MD.TypeOfRun qmmm'
          else
            write( unit, '(a)' ) 'MD.TypeOfRun forces'
          endif
        elseif ( chmdx == 'WriteMDXmol' ) then
          write( unit, '(a)' ) 'WriteMDXmol .false.'
        elseif ( chna == 'NumberOfAtoms' ) then
          write( unit, '(a,3x,I6)' ) 'NumberOfAtoms ', na_qm+numlink
        elseif ( chlv == '%block LatticeVectors' ) then
          write( unit, '(a)' ) '%block LatticeVectors'
          do ivec = 1,3
            iline   = iline +1
            lineaux = line(iline)
            write( unit, '(a)' ) trim( lineaux )
          enddo
          iline = iline +1
          write( unit, '(a,3x,I6)' ) '%endblock LatticeVectors'
        elseif ( chcas == '%block AtomicCoordinatesAndAtomicSpecies' ) then
          write( unit, '(a)' ) lineaux(1:length(iline))
          do iat = 1, na_qm
            iline = iline +1
            write( iunit, '(1X,3F8.3,I4)' ) fscale * rqm(1:3,iat), isa(iat)
          enddo

          if ( numlink > 0 ) then
            do iat = 1, numlink
              write( iunit, '(1X,3F8.3,I4)' ) fscale * rlink(ireson,1:3,iat), &
                                              resonance(ireson)%isa(iat)
            enddo
          endif

          iline   = iline +1
          lineaux = line(iline)
          write( unit, '(a)' ) lineaux(1:length(iline))

        elseif ( lineaux(1:22) == '%block SoluteAtomTypes' ) then
          do while ( .true. )
            iline   = iline +1
            lineaux = line(iline)
            if ( lineaux(1:25) == '%endblock SoluteAtomTypes' ) exit
          enddo
        elseif ( lineaux(1:19) == '%block SolventInput' ) then
          do while ( .true. )
            iline   = iline +1
            lineaux = line(iline)
            if ( lineaux(1:22) == '%endblock SolventInput' ) exit
          enddo
        elseif ( lineaux(1:19) == '%block CutOffRadius' ) then
          do while ( .true. )
            iline   = iline +1
            lineaux = line(iline)
            if ( lineaux(1:22) == '%endblock CutOffRadius' ) exit
          enddo
        elseif ( lineaux(1:20) == 'NumberOfSolventAtoms' ) then
          ! Do nothing
        else
          write( unit, '(a)' ) lineaux(1:length(iline))
        endif
      enddo

      if ( (.not. null_mm_charges) .and. (.not. new_siesta) ) then
        if ( do_mm ) write( unit, '(a)' ) 'ReadVext .true.'
        write( unit, '(a)' ) 'SaveTotalCharge .true.'
      endif

      if ( new_siesta ) then
        ! Imprimir los cutoff?
        write( unit, '(a)') 'QMMM.Enabled T'
        write( unit, '(a)') 'QMMM.Driver SIESTA_DRIVER'
        write( unit, '(a)') 'QMMM.Driver.Type pipe'

        write( unit, '(a,a)') 'QMMM.Driver.QMRegionFile ', &
                              trim(siestaslabel)//'.coords'
        write( unit, '(a,a)') 'QMMM.Driver.MMChargeFile ', &
                              trim(siestaslabel)//'.pc'
        write( unit, '(a,a)') 'QMMM.Driver.ForceOutFile ', &
                              trim(siestaslabel)//'.forces'

        write( unit, '(a,F14.7,a)') &
          'QMMM.Cutoff      ', rcut_qmmm   , ' Ang'
        write( unit, '(a,F14.7,a)') &
          'QMMM.DensityCut  ', rcut_density, ' Ang'

        if ( trim(coulombtype) == 'ewald' ) then
          write( unit, '(a)') 'QMMM.CoulombType 1'
          write( unit, '(a,F14.7,a)') &
            'QMMM.Ewald.rcut', rcut_ew, ' Ang'
        else
          write( unit, '(a)') 'QMMM.CoulombType 2'
        endif

        if ( do_smooth ) then
          write( unit, '(a)') 'QMMM.SmoothElectrode T'
          write( unit, '(a,F14.7,a)') &
            'QMMM.SmoothElectrode.Electrode', electr_l , ' Bohr'
          write( unit, '(a,F14.7,a)') &
            'QMMM.SmoothElectrode.Smooth'   , smooth_l , ' Bohr'
        endif
      endif

      write( unit, '(a)' ) 'WriteXML .false.'
      call io_close( unit )
    enddo

    deallocate( line, length )

  end subroutine write_lab

  subroutine write_restr( rtot, nrestr )
    !! Writes the restrained reaction coordinate. See subconstr for more
    !! details.
    use precision , only : dp

    implicit none
    real(dp) , intent(in) :: rtot(20)
      !! Restraints coordinate values.
    integer  , intent(in) :: nrestr
      !! Total number of restraints.

    integer :: unit

    if ( nrestr < 1 ) return
    call io_assign( unit )
    open( unit, file = fname_wrt, form = 'formatted', position = 'append',&
          status = 'unknown' )
    write( unit, '(20f14.8)' ) rtot(1:nrestr)
    call io_close( unit )
  end subroutine write_restr

end module qmmm_write

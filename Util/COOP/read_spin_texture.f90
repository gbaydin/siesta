! This file has been contributed by Roberto Robles,
! and modified by Alberto Garcia to adapt it to the
! (shortcomings) of the current output format of the
! 'spin_texture' program.
!
!************************************************************
! WARNING: In this version, the number of k-points, energies,
! Efermi, and bands to process, are entered through standard
! input.
!************************************************************

! It is included to provide some perspective on ways to
! plot the spin-texture information.
! It might need some re-formatting of the default spin-texture
! data provided by the program 'spin_texture' in this directory.
! An alternative to the procedure indicated is to select a single
! band with 'spin_texture', and do some semi-automatic processing
! of the resulting file for input to gnuplot or similar tools.
!
! One needs to plot a vector field where each point k is assigned a
! vector (Sx, Sy, Sz). To achieve this satisfactorily is not
! completely trivial, and different techniques can be used.
!
!  Program to extract the spin texture from file spin_texture.dat as
!  printed by SIESTA. It requires the number of bands and their index
!  provided interactively.
!
!  If executed as "read_spin_texture_xsf" it gives the output as the
!  head of a xsf file, elsewhere it produces a .xyz file.
!
      program read_spin_texture

      double precision, allocatable :: kpoints(:,:), st(:,:,:), en(:,:)

      integer, allocatable :: bands(:)

      integer :: nkp, nen, nb, band, ext_ind
      double precision:: ef

      logical :: xyz

      character(len=100) :: ofile, ab, exe_name
      character(len=3)   :: exe_extension

      open(unit=9,file='spin_texture.dat',status='old')

      !     Skip two lines
      read(9,'(a)')


      ! Read from standard input
      write(*,*) "Enter number of k-points, bands per k-point, and Efermi"
      read(*,*) nkp, nen, ef

      write(*,"(a,2i6,f10.4)") " --> k-points, bands per k-point, Efermi:", nkp, nen, ef

      allocate( kpoints(3,nkp) )
      allocate( st(3,nkp,nen) )
      allocate( en(nkp,nen) )
      allocate( bands(nen) )

      call get_command_argument(0,exe_name)
      ext_ind = index(exe_name, "_x")
      exe_extension = exe_name(ext_ind+1:ext_ind+4)

      xyz = .false.
      if ( exe_extension == "xyz" ) xyz = .true.

      if (xyz) then
        write(*,*) "Output in .xyz format"
      else
        write(*,*) "Output in .xsf format"
      endif

      do ik = 1, nkp
        read(9,*) ! Skip empty line.
        read(9,'(14x,3f12.6)') (kpoints(j,ik),j=1,3)
        !write(*,'(i4,3f12.6)') ik,(kpoints(j,ik),j=1,3)
        read(9,'(A)') ! Skip "ie     e(eV)      Sx      Sy      Sz" line.
        do ie = 1, nen
          read(9,'(7x,f12.5,3f8.4)') en(ik,ie),(st(j,ik,ie),j=1,3)
          !write(*,'(i4,f12.5,3f8.4)') ie,en(ik,ie),(st(j,ik,ie),j=1,3)
        enddo
      enddo

      write(*,'(a)') "Number of bands: "
      read(*,'(i4)') nb
      do ib=1,nb
        write(*,'(a,i4)') "Index of band # ", ib
        read(*,'(i4)') bands(ib)
        if (bands(ib) .gt. nen) then
          write(*,*) "Band index can not be bigger than ", nen
          stop
        endif

        write(ab,'(i0)') bands(ib)
        ofile = "st_band_"//trim(ab)//".xsf"
        if (xyz) ofile = "st_band_"//trim(ab)//".xyz"

        ifile = 67

        open(ifile,file=ofile)

        if (xyz) write(ifile,'(i4/)') nkp
        if (.not.xyz) write(ifile,'(a/a)') "set xsfStructure {","ATOMS"

        do ik=1,nkp
          if(xyz) write(ifile,'(a,3f12.6,3f8.4)') "X ",&
               (kpoints(j,ik)*10,j=1,2), (en(ik,bands(ib))-ef), &
               (st(j,ik,bands(ib)),j=1,3)
          if(.not.xyz) write(ifile,'(i3,3f12.6,3f8.4)') 0,&
               (kpoints(j,ik)*10,j=1,2), (en(ik,bands(ib))-ef), &
               (st(j,ik,bands(ib)),j=1,3)
        enddo
        if (.not.xyz) write(ifile,'(a)') "}"
        close(ifile)
     enddo


      end program read_spin_texture

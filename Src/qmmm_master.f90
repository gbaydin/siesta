!
! Copyright (C) 1996-2021	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module qmmm_interface
  !! This module handles information passage from the MM driver to SIESTA
  !! and vice-versa. Essentially:
  !!   - Siesta receives coordinates for QM atoms, coordinates for partial
  !!     charges and the values of said charges.
  !!   - After SCF, SIESTA sends forces over QM atoms and partial charges to
  !!     the MD driver (master) code.
  !!
  !! Possible interfaces include:
  !!   1 - pipes
  !!   2 - sockets

  type qmmm_comm_t
    integer            :: ctyp = 2
      !! Communication type for MM program-SIESTA interactions.
      !! 1 for pipes, 2 for sockets.
    character(len=224) :: driver = 'unknown'
      !! Placeholder in case specifying the MM driver program is needed.

    ! These are used for pipe or file communication.
    character(len=224) :: qmfile = 'siesta.qmatoms'
      !! File or pipe containing the QM atom coordinates.
    integer            :: qm_uid = 0
      !! Unit for the QM atoms file/pipe.
    character(len=224) :: pcfile = 'siesta.mmatoms'
      !! File or pipe containing the partial charges and their coordinates.
    integer            :: pc_uid = 0
      !! Unit for the partial charges file/pipe.
    character(len=224) :: frfile = 'siesta.allforces'
      !! File or pipe where siesta outputs forces over QM atoms and partial
      !! charges.
    integer            :: fr_uid = 0
      !! Unit for the forces file/pipe.

    ! The following options are only used in the socket implementation.
    integer             :: socket = 0
      !! Socket identificator for socket communications.
    character(len=1024) :: shost  = 'localhost'
      !! Socket host address.
    integer             :: sport  = 10002
      !! Socket port.
    character(len=32)   :: stype  = 'inet'
      !! Socket type, usually 'inet' but might be 'unix'.
  end type qmmm_comm_t

  type(qmmm_comm_t) :: qmmm_comm
    !! Structure containing communication information for QMMM.
contains

  subroutine qmmm_communication_setup( )
    !! Sets up all the data needed for QM-MM communicators.
    implicit none


    ! if (leqi(stype,'unix')) then
    !   inet = 0
    ! elseif (leqi(stype,'inet')) then
    !   inet = 1
    ! else
    !   call die(myName//'ERROR: unknown socket type '//trim(stype))
    ! endif

    ! if (IOnode) then
    !   write(*,'(/,a,i4,i8,2x,a)') &
    !       myName//'opening socket: inet,port,host=',inet,port,trim(host)
    !   call open_socket(socket, inet, port, host)
    ! endif


  end subroutine qmmm_communication_setup

  subroutine qmmm_get_qm_coords( n_qm, qm_crd, ucell )
    !! Gets the coordinates for QM atoms in a QMMM simulation.
    use f90sockets, only : readbuffer
    use parallel  , only : IONode
    use precision , only : dp
    use sys       , only : die
#ifdef MPI
    use mpi_siesta, only : MPI_Double_Precision, MPI_Comm_World
#endif

    implicit none
    integer , intent(in)    :: n_qm
      !! Total number of QM atoms.
    real(dp), intent(inout) :: qm_crd(3,n_qm)
      !! QM atom coordinates.
    real(dp), intent(inout) :: ucell(3,3)
      !! Simulation box.

    integer  :: nat_in
    real(dp) :: cell_in(9)
    real(dp), allocatable :: crd_in(:)
#ifdef MPI
    integer :: MPIerror
#endif

    select case( qmmm_comm%typ )
    case (1) ! Pipes
      if ( IONode ) then
        read( qmmm_comm%qm_uid, * ) ucell

        read( qmmm_comm%qm_uid, * ) nat_in
        if ( nat_in /= n_qm ) &
          call die( 'ERROR: qmmm_get_qm_coords - unexpected number of atoms.' )
        read( qmmm_comm%qm_uid, * ) qm_crd
      endif

#ifdef MPI
      call MPI_Bcast( ucell(1,1) , 9   , MPI_Double_Precision, 0, &
                      MPI_Comm_World, MPIerror )
      call MPI_Bcast( qm_crd(1,1), 3*n_qm, MPI_Double_Precision, 0, &
                      MPI_Comm_World, MPIerror )
#endif

    case (2) ! Sockets
      if ( IONode ) call readbuffer( qmmm_comm%socket, cell_in, 9 )
#ifdef MPI
      call MPI_Bcast( cell_in, 9, MPI_Double_Precision, 0, MPI_Comm_World, &
                      MPIerror )
#endif
      ucell = reshape( cell_in, (/3,3/) )

      ! Read and check number of atoms
      if ( IONode ) then
        call readbuffer( qmmm_comm%socket, nat_in )
        if ( nat_in /= n_qm ) &
          call die( 'ERROR: qmmm_get_qm_coords - unexpected number of atoms.' )
      endif

      ! Read and broadcast atomic coordinates
      allocate( crd_in(3*n_qm) )
      if ( IONode ) call readbuffer( qmmm_comm%socket, crd_in, 3*n_qm)
#ifdef MPI
      call MPI_Bcast( crd_in, 3*n_qm, MPI_Double_Precision, 0, MPI_Comm_World, &
                      MPIerror )
#endif
      qm_crd = reshape( crd_in, (/3, n_qm/) )
      deallocate( crd_in )

    case default
      call die( 'ERROR: qmmm_get_qm_coords - wrong type of communication.' )

    end select

    ! Print for verification.
    if ( IONode ) then
      write(*,'(A)') 'QM/MM cell and QM coordinates received (Bohr).'
      write(*,'(/,4a,/,(3f12.6))') 'cell ='  , ucell
      write(*,'(4a,/,(3f12.6))')   'coords =', crd_in
    end if
  end subroutine qmmm_get_qm_coords

  subroutine qmmm_get_partialcharges( n_pc, pc_crd, pc_chrg )
    !! Gets the coordinates and charge values for classical partial
    !! charges in a QMMM simulation.
    use alloc     , only : de_alloc, re_alloc
    use f90sockets, only : readbuffer
    use parallel  , only : IONode
    use precision , only : dp
    use sys       , only : die
#ifdef MPI
    use mpi_siesta, only : MPI_Integer, MPI_Double_Precision, MPI_Comm_World
#endif

    implicit none
    integer , intent(out) :: n_pc
      !! Total number of classical partial charges.
    real(dp), intent(out) :: pc_crd(:,:)
      !! Partial charges' coordinates.
    real(dp), intent(out) :: pc_chrg(:)
      !! Partial charges' values.

    integer :: icrg
    real(dp), allocatable :: pc_data(:)

    select case( qmmm_comm%typ )
    case (1) ! Pipes
      if ( IONode ) then
        read( qmmm_comm%pc_uid, * ) n_pc

        if ( n_pc < 0 ) call die( ' ERROR: qmmm_get_partialcharges - number '//
                                  'of partial charges cannot be less than 1.' )
      endif

#ifdef MPI
      call MPI_Bcast( n_pc, 1, MPI_Integer, 0, MPI_Comm_World, MPIerror )
#endif

      if ( associated(pc_crd) ) &
        call de_alloc( pc_crd, 'pc_crd', 'qmmm_get_partialcharges')
      if ( associated(pc_chrg) ) &
        call de_alloc( pc_chrg, 'pc_chrg', 'qmmm_get_partialcharges')
      nullify( pc_crd, pc_chrg )

      call re_alloc( pc_crd, 1, 3, 1, n_pc, 'pc_crd', &
                     'qmmm_get_partialcharges' )
      call re_alloc( pc_chrg,      1, n_pc, 'pc_chrg', &
                     'qmmm_get_partialcharges' )

      if ( n_pc < 1 ) return

      if ( IONode ) then
        do icrg = 1, n_pc
          read( qmmm_comm%pc_uid, * ) pc_crd(1:3,icrg), pc_chrg(icrg)
        enddo
      endif

#ifdef MPI
      call MPI_Bcast( pc_crd(1,1), 3*n_pc, MPI_Double_Precision, 0, &
                      MPI_Comm_World, MPIerror )
      call MPI_Bcast( pc_chrg(1) ,   n_pc, MPI_Double_Precision, 0, &
                      MPI_Comm_World, MPIerror )
#endif

    case (2) ! Sockets
      if ( IONode ) then
        read( qmmm_comm%pc_uid, * ) n_pc

        if ( n_pc < 0 ) call die( ' ERROR: qmmm_get_partialcharges - number '//
                                  'of partial charges cannot be less than 1.' )
      endif

#ifdef MPI
      call MPI_Bcast( n_pc, 1, MPI_Integer, 0, MPI_Comm_World, MPIerror )
#endif

      if ( associated(pc_crd) ) &
        call de_alloc( pc_crd, 'pc_crd', 'qmmm_get_partialcharges')
      if ( associated(pc_chrg) ) &
        call de_alloc( pc_chrg, 'pc_chrg', 'qmmm_get_partialcharges')
      nullify( pc_crd, pc_chrg )

      call re_alloc( pc_crd, 1, 3, 1, n_pc, 'pc_crd', &
                     'qmmm_get_partialcharges' )
      call re_alloc( pc_chrg,      1, n_pc, 'pc_chrg', &
                     'qmmm_get_partialcharges' )

      if ( n_pc < 1 ) return

      if ( IONode ) then
        allocate( pc_data(3*n_pc) )
        call readbuffer( qmmm_comm%socket, pc_data, 3*n_pc)

        pc_crd = reshape( pc_data, (/3, n_pc/) )

        call readbuffer( qmmm_comm%socket, pc_data, n_pc)

        pc_chrg(1:n_pc) = pc_data(1:n_pc)

        deallocate( pc_data )
      endif

#ifdef MPI
      call MPI_Bcast( pc_crd(1,1), 3*n_pc, MPI_Double_Precision, 0, &
                      MPI_Comm_World, MPIerror )
      call MPI_Bcast( pc_chrg(1) ,   n_pc, MPI_Double_Precision, 0, &
                      MPI_Comm_World, MPIerror )
#endif

    case default
      call die( 'ERROR: qmmm_get_partialcharges - '//&
                'wrong type of communication.' )

    end select

  end subroutine qmmm_get_partialcharges

  subroutine qmmm_send_forces( n_qm, n_pc, qm_frc, pc_frc, Etot, stress )
    !! Sends forces over QM atoms and over classical partial charges
    !! to the MM program, in addition to cell stress and total energy.
    use f90sockets, only : writebuffer
    use parallel  , only : IONode
    use precision , only : dp

    implicit none
    integer , intent(in) :: n_qm
      !! Total number of QM atoms.
    integer , intent(in) :: n_pc
      !! Total number of classical partial charges.
    real(dp), intent(in) :: qm_frc(3,n_qm)
      !! Forces over QM atoms.
    real(dp), intent(in) :: pc_frc(3,n_pc)
      !! Forces over classical partial charges.
    real(dp), intent(in) :: Etot
      !! Total energy.
    real(dp), intent(in) :: stress(3,3)
      !! Cell stress.

    integer :: iat
    real(dp), allocatable :: str_v(:), qmf_v(:), pcf_v(:)

    select case( qmmm_comm%typ )
    case (1) ! Pipes
      if ( IONode )then
        write( qmmm_comm%fr_uid, * ) Etot

        do iat = 1,3
          write( qmmm_comm%fr_uid, * ) stress(:,iat)
        end do

        write( qmmm_comm%fr_uid, * ) n_qm
        do iat = 1, n_qm
          write( qmmm_comm%fr_uid, * ) qm_frc(:,iat)
        end do

        write( qmmm_comm%fr_uid, * ) n_pc
        do iat = 1, n_pc
          write( qmmm_comm%fr_uid, * ) pc_frc(:,iat)
        end do

        call pxfflush( qmmm_comm%fr_uid )
      endif

    case (2) ! Sockets
      allocate( str_v(9), qmf_v(3*n_qm) )

      qmf_v(:) = reshape( qm_frc, (/3*n_qm/) )
      str_v(:) = reshape( stress, (/9/) )

      call writebuffer( qmmm_comm%socket, Etot )
      call writebuffer( qmmm_comm%socket, str_v, 9 )
      call writebuffer( qmmm_comm%socket, n_qm )
      call writebuffer( qmmm_comm%socket, qmf_v, 3*n_qm )

      deallocate( str_v, qmf_v )

      if ( n_pc > 0 ) then
        allocate( pcf_v(3*n_pc) )
        pcf_v = reshape( pc_frc, (/3*n_pc/) )

        call writebuffer( qmmm_comm%socket, n_pc )
        call writebuffer( qmmm_comm%socket, pcf_v, 3*n_pc )

        deallocate( pcf_v )
      endif

    case default
      call die( 'ERROR: qmmm_send_forces - wrong type of communication.' )

    end select

  end subroutine qmmm_send_forces

end module qmmm_interface
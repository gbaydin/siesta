! ---
! Copyright (C) 1996-2021       The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt .
! See Docs/Contributors.txt for a list of contributors.
! ---
program f2fmaster

  use f90sockets, only: create_socket, open_socket, writebuffer, readbuffer

  ! This should be the IP address or fully-qualified host name on which the
  ! master is running in order to use UNIX sockets, this should be the name
  ! of the socket on which master will listen.
  character(len=1024)  :: shost = 'localhost'
  integer              :: inet  = 0     ! 0 for UNIX socket, 1 for TCP/IP
  integer              :: port  = 21212 ! port number, only used for TCP/IP sockets
  integer              :: socket

  integer      :: nat = 3, npc = 3
  real(kind=8) :: ucell(3,3), qm_crd(3,3), mm_crd(3,3), mm_crg(3), &
                  dpbuffer(9), Etot, qm_frc(3,3), mm_frc(3,3), stress(3,3)

  real(kind=8), parameter :: ANG = 1.0d0 / 0.529177d0
  real(kind=8), parameter :: EV  = 1.0d0 / 13.60580d0

  ucell(1:3,1) = (/20.0d0,  0.0d0,  0.0d0/)
  ucell(1:3,2) = (/ 0.0d0, 20.0d0,  0.0d0/)
  ucell(1:3,3) = (/ 0.0d0,  0.0d0, 20.0d0/)

  qm_crd(1:3,1) = (/1.000d0, 0.000d0, 0.0d0/)
  qm_crd(1:3,2) = (/1.757d0, 0.586d0, 0.0d0/)
  qm_crd(1:3,3) = (/0.243d0, 0.586d0, 0.0d0/)

  mm_crd(1:3,1) = (/1.000d0, 2.500d0, 0.0d0/)
  mm_crd(1:3,2) = (/1.757d0, 3.086d0, 0.0d0/)
  mm_crd(1:3,3) = (/0.243d0, 3.086d0, 0.0d0/)

  mm_crg(:) = (/-0.834d0, 0.417d0, 0.417d0/)


  shost = TRIM(shost)//achar(0)
  call create_socket( socket, inet, port, shost )

  dpbuffer = reshape( ucell, (/9/) ) * ANG
  call writebuffer( socket, dpbuffer, 9 )
  call writebuffer( socket, nat )

  dpbuffer = reshape( qm_crd, (/9/) ) * ANG
  call writebuffer( socket, dpbuffer, 9 )
  call writebuffer( socket, 'last', 4 )

  print*, "DRIVER - QM Coordinates sent."

  call writebuffer( socket, npc )
  dpbuffer = reshape( mm_crd, (/9/) ) * ANG
  call writebuffer( socket, dpbuffer, 9 )
  call writebuffer( socket, mm_crg, 3 )

  print*, "DRIVER - MM Coordinates sent."

  call readbuffer( socket, Etot)
  call readbuffer( socket, dpbuffer, 9 )
  stress = reshape( dpbuffer, (/3,3/) )

  call readbuffer( socket, nat )
  call readbuffer( socket, dpbuffer, 9 )
  qm_frc = reshape( dpbuffer, (/3,3/) )

  call readbuffer( socket, npc )
  call readbuffer( socket, dpbuffer, 9 )
  mm_frc = reshape( dpbuffer, (/3,3/) )

  print*, "DRIVER - Forces, energy and stress received."

  open( unit = 36155, file = "driver_results.out" )
  write( 36155,'(A,F17.6)' ) "Total Energy (eV) = ", Etot
  write( 36155,'(/,A,3(/,A,3F12.6))' ) "Stress tensor (eV/Ang**3):", &
    "      ", stress(:,1) * ANG * ANG * ANG / EV, &
    "      ", stress(:,2) * ANG * ANG * ANG / EV, &
    "      ", stress(:,3) * ANG * ANG * ANG / EV

  write( 36155, * )
  write( 36155,'(A,I6)' ) "QM Atoms = ", nat
  write( 36155,'(/,A,3(/,A,3F12.6))' ) "Forces on QM (eV/Ang):", &
    "      ", qm_frc(:,1) * ANG / EV, &
    "      ", qm_frc(:,2) * ANG / EV, &
    "      ", qm_frc(:,3) * ANG / EV

  write( 36155, * )
  write( 36155,'(A,I6)' ) "MM Atoms = ", npc
  write( 36155,'(/,A,3(/,A,3F12.6))' ) "Forces on MM (eV/Ang):", &
    "      ", mm_frc(:,1) * ANG / EV, &
    "      ", mm_frc(:,2) * ANG / EV, &
    "      ", mm_frc(:,3) * ANG / EV

  close( 36155 )

  call system( 'unlink /tmp/ipi_'//trim(shost) )

end program f2fmaster


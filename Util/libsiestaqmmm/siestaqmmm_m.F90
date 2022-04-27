module siestaqmmm_m
  !! This module contains all the helper routines needed for
  !! communication with SIESTA.
  implicit none

  public :: send_coordinates
  public :: recv_forces
  public :: close_communicators

  private
  logical :: siesta_launched = .false.
    !! Indicates whether SIESTA has already been launched.
  logical :: using_sockets   = .false.
    !! Indicates whether we are using the socket interface
    !! (if not, pipes).

  ! Variables for pipe interface.
  character(len=224)   :: qmfile = 'siesta.qmatoms'
    !! Pipe for QM atom information (coordinates, cell).
  character(len=224)   :: pcfile = 'siesta.mmatoms'
    !! Pipe for MM atom information (coordinates, charges).
  character(len=224)   :: frfile = 'siesta.allforces'
    !! Pipe for forces and stress.

  ! Variables for socket interface.
  character(len=1024)  :: shost = 'localhost'
    !! Socket host address.
  integer              :: inet  = 0
    !! Type of socket, 0 for UNIX socket, 1 for TCP/IP.
  integer              :: port  = 10002
    !! Port number, only used for TCP/IP sockets.
  integer              :: socket
    !! Socket identifier.

contains




end module siestaqmmm_m
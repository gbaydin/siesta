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
  !!   0 - files
  !!   1 - pipes
  !!   2 - sockets

  type qmmm_comm_t
    integer            :: ctyp = 0
      !! Communication type for MM program-SIESTA interactions.
      !! 0 for files, 1 for pipes, 2 for sockets.
    character(len=224) :: qmfile = 'siesta.qmatoms'
      !! File or pipe containing the QM atom coordinates.
    character(len=224) :: pcfile = 'siesta.mmatoms'
      !! File or pipe containing the partial charges and their coordinates.
    character(len=224) :: frfile = 'siesta.allforces'
      !! File or pipe where siesta outputs forces over QM atoms and partial
      !! charges.
    character(len=224) :: driver = 'unknown'
      !! Placeholder in case specifying the MM driver program is needed.

    ! The following options are only used in the socket implementation.
    character(len=1024) :: shost = 'localhost'
      !! Socket host address.
    integer             :: sport = 10002
      !! Socket port.
    character(len=32)   :: stype = 'inet'
      !! Socket type, usually 'inet' but might be 'unix'.
  end type qmmm_comm_t

  type(qmmm_comm_t) :: qmmm_comm
    !! Structure containing communication information for QMMM.
contains

  subroutine qmmm_communication_setup( )
    !! Sets up all the data needed for QM-MM communicators.
    implicit none

  end subroutine qmmm_communication_setup


  subroutine qmmm_get_qm_coords( n_qm, qm_crd )
    !! Gets the coordinates for QM atoms in a QMMM simulation.
    use precision, only : dp

    implicit none
    integer , intent(in)  :: n_qm
      !! Total number of QM atoms.
    real(dp), intent(out) :: qm_crd(3,n_qm)
      !! QM atom coordinates.


  end subroutine qmmm_get_qm_coords

  subroutine qmmm_get_partialcharges( n_pc, pc_crd, pc_chrg )
    !! Gets the coordinates and charge values for classical partial
    !! charges in a QMMM simulation.
    use precision, only : dp

    implicit none
    integer , intent(out) :: n_pc
      !! Total number of classical partial charges.
    real(dp), intent(out) :: pc_crd(3,n_pc)
      !! Partial charges' coordinates.
    real(dp), intent(out) :: pc_chrg(n_pc)
      !! Partial charges' values.

  end subroutine qmmm_get_partialcharges

  subroutine qmmm_send_forces( n_qm, n_pc, qm_frc, pc_frc )
    !! Sends forces over QM atoms and over classical partial charges
    !! to the MM program.
    use precision, only : dp

    implicit none
    integer , intent(in)  :: n_qm
      !! Total number of QM atoms.
    integer , intent(in) :: n_pc
      !! Total number of classical partial charges.
    real(dp), intent(in) :: qm_frc(3,n_qm)
      !! Forces over QM atoms.
    real(dp), intent(in) :: pc_frc(3,n_pc)
      !! Forces over classical partial charges.

  end subroutine qmmm_send_forces


! use f90sockets,   only: open_socket, writebuffer, readbuffer, close_socket


  !!iface = fdf_get( "Master.interface",  "pipe")
  !!  if ( iface == "pipe") call forcesToPipe( na, Etot, fa, stress )
  !!  if ( iface == "socket") call forcesToSocket( na, Etot, fa, stress )


end module qmmm_interface
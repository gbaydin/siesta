!!
!! This file contains modules that are true dummies, used only
!! to avoid more complex dependencies within siesta. Most of these
!! are only used in read_options.
module spin_subs_m
  implicit none
  private
  public :: print_spin_options
contains
  subroutine print_spin_options( )
  end subroutine print_spin_options
end module spin_subs_m

module m_mixing_scf
  implicit none
  private
  public :: mixers_scf_init
  public :: mixers_scf_print
  public :: mixers_scf_print_block
contains
  subroutine mixers_scf_init( dummy_nspin )
    integer, intent(in) :: dummy_nspin
    integer :: dumm
    dumm = dummy_nspin ! Prevents "unused variable" warnings.
  end subroutine mixers_scf_init

  subroutine mixers_scf_print( dummy_nspin )
    integer, intent(in) :: dummy_nspin
    integer :: dumm
    dumm = dummy_nspin  ! Prevents "unused variable" warnings.
  end subroutine mixers_scf_print

  subroutine mixers_scf_print_block( )
  end subroutine mixers_scf_print_block
end module m_mixing_scf

module siesta_master
  implicit none
  private
  character(len=132), public :: input_file = ' '
end module siesta_master

module m_hartree_add
  implicit none
  private
  public :: read_hartree_add
contains
  subroutine read_hartree_add( )
  end subroutine read_hartree_add
end module m_hartree_add

module velocity_shift_m
  implicit none
  private
  public :: read_velocity_shift
contains
  subroutine read_velocity_shift()
  end subroutine read_velocity_shift
end module velocity_shift_m
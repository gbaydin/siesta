module mm_topology
  !! This module contains all of the data structures related to
  !! classical MM parameters in general.
  use precision, only: dp

  implicit none

  type :: ffbond
    character(len=5) :: type
    real(dp)         :: k
    real(dp)         :: r_eq
  end type ffbond

  type :: ffangle
    character(len=8) :: type
    real(dp)         :: k
    real(dp)         :: r_eq
  end type ffangle

  type :: ffdihedral
    character(len=11) :: type
    real(dp)          :: k
    real(dp)          :: r_eq
    real(dp)          :: per
    integer           :: multi
  end type ffdihedral

  type :: fftopology
    integer :: nbonds
    integer :: nangles
    integer :: ndihe
    integer :: nimp

    type(ffbond)    , allocatable :: bonds(:)
    type(ffangle)   , allocatable :: angles(:)
    type(ffdihedral), allocatable :: dihedrals(:)
    type(ffdihedral), allocatable :: impropers(:)
  end type fftopology
contains
end module mm_topology
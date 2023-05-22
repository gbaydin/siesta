module mm_topology
  !! This module contains all of the data structures related to
  !! classical MM parameters in general.
  use precision, only: dp

  !! TO-DO all types should end with _t
  implicit none

  type :: ffbond_t
    character(len=5) :: type
    real(dp)         :: k
    real(dp)         :: r_eq
  end type ffbond_t

  type :: ffangle_t
    character(len=8) :: type
    real(dp)         :: k
    real(dp)         :: r_eq
  end type ffangle_t

  type :: ffdihedral_t
    character(len=11) :: type
    real(dp)          :: k
    real(dp)          :: r_eq
    real(dp)          :: per
    integer           :: multi
  end type ffdihedral_t

  type :: fftopology
    integer :: nbonds
    integer :: nangles
    integer :: ndihe
    integer :: nimp

    type(ffbond_t)    , allocatable :: bonds(:)
    type(ffangle_t)   , allocatable :: angles(:)
    type(ffdihedral_t), allocatable :: dihedrals(:)
    type(ffdihedral_t), allocatable :: impropers(:)
  end type fftopology

  type :: atom_connect_t
    integer :: nbonds  = 0
    integer :: nangl_e = 0
    integer :: nangl_m = 0
    integer :: ndihe_e = 0
    integer :: ndihe_m = 0
    integer :: nimp    = 0

    integer :: bond_at(6) = 0
    integer, pointer :: angm_at(:,:)
    integer, pointer :: ange_at(:,:)
    integer, pointer :: dihm_at(:,:)
    integer, pointer :: dihe_at(:,:)
    integer, pointer :: imp_at(:,:)
  end type atom_connect_t
contains
end module mm_topology
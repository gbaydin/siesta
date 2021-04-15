! 
! Copyright (C) 1996-2021	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module contract_basis

    use precision, only: dp
    use atm_types, only: species_info
    use class_dSpData1D
    use class_dSpData2D
    implicit none
    private

    ! If we are using a contraction scheme...
    logical, public :: do_contraction = .false.

    ! The contraction coefficients are two-dimensional: (j_orbital, k_primitive)
    ! Should be careful on how this is parallelized.

    type :: atom_contraction_base
      real(dp), dimension(:,:), pointer :: coeffs
    end type atom_contraction_base

    ! A list of contractions for each atom.
    type(atom_contraction_base), dimension(:), pointer, public :: atom_contractions

    integer :: prim_maxnh
    !> Column indices in the CSR matrix (local to MPI Node)
    integer, public, pointer :: prim_listh(:) => null()
    !> Index pointer to `listh` for each row in the CSR matrix, 0-based (local to MPI Node)
    integer, public, pointer :: prim_listhptr(:) => null()
    !> Number of non-zero elements per row in the CSR matrix (local to MPI Node)
    integer, public, pointer :: prim_numh(:) => null()

    type(dSpData1D), public :: prim_S_1D
    type(dSpData2D), public :: prim_H_2D
contains

subroutine contract_orb_size(atom_type)
    implicit none
    type(species_info) :: atom_type

    atom_type%n_primitives = atom_type%n_orbs
    atom_type%n_orbs = num_orbs(atom_type%z)
end subroutine contract_orb_size

! Allocates the contractions array according to the
! atomic species present.
subroutine setup_contractions(atm_species, species) 
    implicit none
    integer           , intent(in) :: atm_species(:)
    type(species_info), intent(in) :: species(:)
    
    integer :: n_atoms
    integer :: iatom
    type(species_info) :: ispec

    n_atoms = size(atm_species,1)
    allocate(atom_contractions(n_atoms))

    do iatom = 1, n_atoms
      ispec = species(atm_species(iatom))
      allocate(atom_contractions(iatom)%coeffs(ispec%n_orbs, &
                                               ispec%n_primitives))
      atom_contractions(iatom) = 0.0_dp
    enddo
end subroutine setup_contractions

! Deallocates the contraction coefficients.
subroutine destroy_contractions()
    implicit none

    if (allocated(atom_contractions)) then
      do iatom = 1, n_atoms
        if (allocated(atom_contractions(iatom)%coeffs)) &
           deallocate(atom_contractions(iatom)%coeffs)
      enddo
      deallocate(atom_contractions)
    endif

    do_contraction = .false.
end subroutine destroy_contractions

! Indicates the number of (contracted) orbitals for a given atom.
! This value is somewhat arbitrary for now, chosen so that we have
! at least some excited state participation in the SCF.
function num_orbs(atom_z) result(n_cont_orbs)
    implicit none
    integer, intent(in)  :: atom_z
    integer, intent(out) :: n_cont_orbs

    select case(atom_z)
    case (1,2)
      ! H-He, valence (s) + 1
      n_cont_orbs = 2
    case (3:20, 31:38, 49:56, 81:88, 113:118)
      ! s and p blocks, valence (s+p) + 2
      n_cont_orbs = 6
    case (21:30, 39:48, 71:80, 103:112)
      ! transition metals, valence (s+d) + 2
      n_cont_orbs = 8
    case (57:70,89:102)
      ! f-block, valence (s+d+f)
      n_cont_orbs = 13
    end select

end function num_orbs

subroutine set_primitive_maxnh(nprim)
  implicit none
  integer, intent(in) :: nprim

  integer :: tmp_nlh, iprim

  tmp_nlh = 0 
  if (nuo > 0) then
    do iprim = 1, nuo
      tmp_nlh = tmp_nlh + prim_numh(iprim)
    enddo
  endif

  prim_maxnh = tmp_nlh

end subroutine set_primitive_maxnh

function doing_contractions() result(contout)
  implicit none
  logical :: contout
  contout = do_contraction
end function doing_contractions

end module contract_basis
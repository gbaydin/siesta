!
! Copyright (C) 1996-2021	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module contract_basis

  use precision, only: dp
  use class_dSpData1D
  use class_dSpData2D
  implicit none
  private
  ! This module's subs
  public :: contract_orb_size
  public :: setup_contractions
  public :: destroy_contractions
  public :: doing_contractions
  public :: phiatm_contracted
  public :: rcut_contracted
  public :: contract_all_phi
  public :: cont_coef
  !public :: update_contractions

  ! If we are using a contraction scheme...
  logical, public :: do_contraction = .false.

  ! The contraction coefficients are two-dimensional: (j_orbital, k_primitive)
  ! Should be careful on how this is parallelized.
  type :: contraction_coefficient
    real(dp) :: a     = 0.0_dp ! Value of the coefficient
    real(dp) :: dEda  = 0.0_dp ! Value of the energy derivative with respect to
                               ! that coefficient.
  end type contraction_coefficient

  type :: atom_contraction_base
    type(contraction_coefficient), dimension(:,:), pointer :: coeffs
  end type atom_contraction_base

  ! A list of contractions for each atom.
  type(atom_contraction_base), dimension(:), pointer, public :: atom_contractions

  ! Analogs of sparse matrices
  integer, public :: prim_maxnh
  !> Column indices in the CSR matrix (local to MPI Node)
  integer, public, pointer :: prim_listh(:) => null()
  !> Index pointer to `listh` for each row in the CSR matrix, 0-based (local to MPI Node)
  integer, public, pointer :: prim_listhptr(:) => null()
  !> Number of non-zero elements per row in the CSR matrix (local to MPI Node)
  integer, public, pointer :: prim_numh(:) => null()

  real(dp), public, pointer :: prim_S(:) => null()
  real(dp), public, pointer :: prim_H(:,:) => null()
  type(dSpData1D), public :: prim_S_1D
  type(dSpData2D), public :: prim_H_2D

contains

subroutine contract_orb_size(atom_type)
  use atm_types, only: species_info
  implicit none
  type(species_info) :: atom_type

  atom_type%n_cont_orbs = num_orbs(atom_type%z)
  atom_type%contracted = .true.
end subroutine contract_orb_size

! Allocates the contractions array according to the atomic species present.
subroutine setup_contractions(atm_species, species)
  use atm_types, only: species_info

  implicit none
  integer           , intent(in) :: atm_species(:)
  type(species_info), intent(in) :: species(:)

  integer            :: n_atoms
  integer            :: iatom
  type(species_info) :: ispec

  n_atoms = size(atm_species,1)
  allocate(atom_contractions(n_atoms))

  do iatom = 1, n_atoms
    ispec = species(atm_species(iatom))
    allocate(atom_contractions(iatom)%coeffs(ispec%n_cont_orbs, ispec%norbs))
  enddo
end subroutine setup_contractions

! Deallocates the contraction coefficients.
subroutine destroy_contractions()
  implicit none
  integer :: iatom

  if (associated(atom_contractions)) then
    do iatom = 1, size(atom_contractions,1)
      if (associated(atom_contractions(iatom)%coeffs)) &
        deallocate(atom_contractions(iatom)%coeffs)
    enddo
    deallocate(atom_contractions)
  endif

  do_contraction = .false.
end subroutine destroy_contractions

! Indicates the number of (contracted) orbitals for a given atom.
! This value is somewhat arbitrary for now, chosen so that we have at least
! some excited state participation in the SCF.
function num_orbs(atom_z) result(n_cont_orbs)
  implicit none
  integer, intent(in)  :: atom_z
  integer :: n_cont_orbs

  n_cont_orbs = 0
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

function doing_contractions() result(contout)
  implicit none
  logical :: contout
  contout = do_contraction
end function doing_contractions

!  This is basically a getter function. Move along.
function cont_coef(i_at, i_orb, i_pr) result(thecoef)
  implicit none
  integer, intent(in) :: i_at, i_orb, i_pr
  real(dp)            :: thecoef

  thecoef = atom_contractions(i_at)%coeffs(i_orb,i_pr)%a
end function cont_coef

! And this is a setter. Keep going.
subroutine set_coef(i_at, i_orb, i_pr, thecoef)
  implicit none
  integer,  intent(in) :: i_at, i_orb, i_pr
  real(dp), intent(in) :: thecoef

  atom_contractions(i_at)%coeffs(i_orb,i_pr)%a = thecoef
end subroutine set_coef

! Another getter... who would've thougt?
function cont_deriv(i_at, i_orb, i_pr) result(thederiv)
  implicit none
  integer, intent(in) :: i_at, i_orb, i_pr
  real(dp)            :: thederiv

  thederiv = atom_contractions(i_at)%coeffs(i_orb,i_pr)%dEda
end function cont_deriv

! And the corresponding setter...
subroutine set_deriv(i_at, i_orb, i_pr, thederiv)
  implicit none
  integer,  intent(in) :: i_at, i_orb, i_pr
  real(dp), intent(in) :: thederiv

  atom_contractions(i_at)%coeffs(i_orb,i_pr)%dEda = thederiv
end subroutine set_deriv

! Finally something new! Oh wait, nothing new...
subroutine add_deriv(i_at, i_orb, i_pr, thederiv)
  implicit none
  integer,  intent(in) :: i_at, i_orb, i_pr
  real(dp), intent(in) :: thederiv

  atom_contractions(i_at)%coeffs(i_orb,i_pr)%dEda = &
       atom_contractions(i_at)%coeffs(i_orb,i_pr)%dEda + thederiv
end subroutine add_deriv

subroutine contract_all_phi(iatom, ispec, nphi, phi, grphi)
! Applies the contraction to all basis sets of a given atom.
! This is done separately form allphi for two reasons:
!   1) you may want to get all primitives separately.
!   2) We do not need to modify all_phi calls in order
!      to include the atom index.
!   3) Modifying all_phi would imply mutual dependence between
!      this module and atmfuncs.
! This subroutine REPLACES the input phi/ phi gradients.
! Inputs: atom id, atom species id
! In-outs: number of functions, functions, gradients.
  use atmfuncs, only: nofis, noprims
  implicit none
  integer , intent(in)    :: iatom, ispec
  integer , intent(inout) :: nphi
  real(dp), intent(inout) :: phi(:)
  real(dp), intent(inout), optional :: grphi(:,:)

  integer  :: nphi_old, iphi, jprim
  real(dp) :: coef
  real(dp), allocatable :: phi_old(:)
  real(dp), allocatable :: grphi_old(:,:)

  if (.not. do_contraction) return

  nphi_old = nphi
  allocate(phi_old(nphi))
  phi_old = phi(1:nphi)
  phi(1:nphi) = 0._dp

  if (present(grphi)) then
    allocate(grphi_old(3,nphi))
    grphi_old = grphi(:,1:nphi)
    grphi(:,1:nphi) = 0._dp
  endif

  do iphi = 1, nofis(ispec)
  do jprim = 1, noprims(ispec)
    coef = cont_coef(iatom,iphi,jprim)

    if (abs(coef) > 1.D-20 ) then
      phi(iphi) = phi(iphi) + coef * phi_old(jprim)

      if (present(grphi)) &
            grphi(:,iphi) = grphi(:,iphi) + coef * grphi_old(:,jprim)
    endif

  enddo
  enddo

  nphi = nofis(ispec)
  deallocate(phi_old)
  if (present(grphi)) deallocate(grphi_old)
end subroutine contract_all_phi


! This stablishes the rcut value for a given orbital as the maximum rcut
! for one of its primitives.
! Inputs: atom index, species,
function rcut_contracted(i_spec, i_atom, i_orb) result(the_rcut)
  use atmfuncs, only: rcut, noprims
  implicit none
  integer, intent(in) :: i_spec, i_atom, i_orb

  integer  :: iprim
  real(dp) :: the_rcut


  the_rcut = 0._dp
  do iprim = 1, noprims(i_spec)
    if (abs(cont_coeff(i_atom,i_orb,iprim)) > 1D-20) then
      the_rcut = max(the_rcut,rcut(i_spec, iprim))
    endif
  enddo
end function rcut_contracted


! Calculates the contracted function phiatm.
subroutine phiatm_contracted(i_spec, i_orb, i_atom, r, phi, grphi)
  use atmfuncs, only: phiatm, noprims
  implicit none
  integer , intent(in)  :: i_spec, i_orb, i_atom
  real(dp), intent(in)  :: r(3)
  real(dp), intent(out) :: phi, grphi(3)

  real(dp) :: phi_t
  real(dp) :: grphi_t(3)
  integer  :: iprim

  phi   = 0._dp
  grphi = 0._dp

  do iprim = 1, noprims(i_spec)
    if (abs(cont_coeff(i_atom,i_orb,iprim)) > 1D-20) then
      call phiatm(i_spec, i_orb, r, phi_t, grphi_t)
      phi = phi + phi_t
      grphi(:) = grphi(:) + grphi_t(:)
    endif
  enddo
end subroutine phiatm_contracted

! Primitive versions of H and S are already in this module.
! subroutine update_contractions()
  ! implicit none
  ! intent(in)
!
!
! end subroutine update_contractions

! This function calculates the energy derivative with respect to contraction
! coefficients a_iq.
! This is done as:
!
! dE/da_iq = 2 * SUM_j ( Dij < prim_q | H | orb_j >  - Eij < prim_q | orb_j >)
!
! Where Dij is the density matrix in the contracted orbital basis, and Eij is
! the energy density matrix in that same basis.  We obtain the other terms
! from H in the primitive basis and S in the primitive basis, respectively.
! We also abuse the fact that Dij and Eij are symmetrical.

! subroutine calc_dEda(Dmat, Emat, iprim, iatm, dEda)
!   implicit none
!   intent(in)  :: Dmat(:) ! Density matrix elements
!   intent(in)  :: Emat(:) ! Energy density matrix elements
!   intent(out) :: dEda

!   integer :: io, iio

!   real(dp) :: Etmp, Dtmp

!   ! First we calculate
!   do is = spin%DM
!     do io = 1, lasto(iat-1)+1, lasto(iat)
!       call GlobalToLocalOrb(io, Node, Nodes, iio)
!       if (iio <= 0) cycle ! Valid orbital in this node.

!       do jo = 1, numh(iio)
!         matind = listhptr(iio) + jo
!         Dtmp = Dmat(matind,is)
!         Etmp = Emat(matind,is)

!         do ipr = 1, nprims


!       !    prim_numh(iio)

!           prim_S()
!           prim_H()
!         enddo
!       enddo





!     enddo
!   enddo

! end subroutine calc_dEda


end module contract_basis
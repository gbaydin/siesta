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
  use class_zSpData2D
  use class_Sparsity
  implicit none
  ! This module's subroutines and functions
  public :: contract_orb_size
  public :: setup_contractions
  public :: destroy_contractions
  public :: doing_contractions
  public :: phiatm_contracted
  public :: rcut_contracted
  public :: atmpopfio_contracted
  public :: contract_all_phi
  public :: cont_coef
  public :: cont_deriv
  public :: add_deriv
  public :: set_deriv
  public :: add_coef
  public :: set_coef
  public :: atom_rmax
  public :: get_total_coefs
  public :: bcast_derivs
  public :: normalize_contraction
  public :: rms_derivs
  public :: move_coefs
  public :: backup_derivs
  public :: backup_coefs
  public :: set_coef_array
  public :: get_coef_array
  public :: get_deriv_array
  public :: set_spec_overlap
  public :: spec_S

  private
  ! If we are using a contraction scheme...
  logical         :: do_contraction          = .false.
  logical, public :: adjust_contractions     = .false.
  integer, public :: cont_optimization_iter  = 0

  ! The contraction coefficients are two-dimensional: (j_orbital, k_primitive)
  ! Should be careful on how this is parallelized.
  type :: contraction_coefficient
    real(dp) :: a     = 0.0_dp ! Value of the coefficient
    real(dp) :: dEda  = 0.0_dp ! Value of the energy derivative with respect to
                               ! that coefficient.
  end type contraction_coefficient

  type :: atom_contraction_base
    type(contraction_coefficient), allocatable :: coeffs(:,:)
  end type atom_contraction_base

  ! Total orbital-primitives relations.
  integer :: total_coefficients = 0
  ! A list of contractions for each atom.
  type(atom_contraction_base), allocatable :: atom_contractions(:)
  type(atom_contraction_base), allocatable :: atom_cont_bk(:)


  ! Here are other things needed.
  type(Sparsity), public :: prim_sparse_pattern
  ! Analogs of sparse matrices
  integer, public :: maxnMp  = 0
  !> Column indices in the CSR matrix (local to MPI Node)
  integer, public, pointer :: listMp(:)    => null()
  !> Index pointer to `listh` for each row in the CSR matrix, 0-based (local to MPI Node)
  integer, public, pointer :: listMptrp(:) => null()
  !> Number of non-zero elements per row in the CSR matrix (local to MPI Node)
  integer, public, pointer :: numMp(:)     => null()

  real(dp)       , public, pointer :: prim_S(:)          => null()
  real(dp)       , public, pointer :: prim_Hvkb(:)       => null()
  real(dp)       , public, pointer :: prim_Hkin(:)       => null()
  real(dp)       , public, pointer :: prim_D(:)          => null()
  real(dp)       , public, pointer :: prim_H(:,:)        => null()
  complex(dp)    , public, pointer :: prim_H_so_off(:,:) => null()
  type(dSpData1D), public :: prim_S_1D
  type(dSpData1D), public :: prim_Dmat_1D
  type(dSpData1D), public :: prim_Hvkb_1D
  type(dSpData1D), public :: prim_Hkin_1D
  type(dSpData2D), public :: prim_H_2D
  type(zSpData2D), public :: prim_H_so_off_2D

  ! Atomic overlaps for a given species, i.e. between orbitals of
  ! the same atom.
  type spec_overlaps_base
    real(dp), allocatable :: S(:,:)
  end type spec_overlaps_base
  type(spec_overlaps_base), allocatable :: species_overlaps(:)

contains
!---------------------------------------------------------------!
! Getters and Setters                                           !
!                                                               !
!   These functions and subroutines just set or retrieve values !
!   from the module's variables.                                !
!---------------------------------------------------------------!
function doing_contractions() result(doWeDoIt)
  implicit none
  logical :: doWeDoIt
  doWeDoIt = do_contraction
end function doing_contractions

subroutine set_do_contraction(doWeDoIt)
  implicit none
  logical, intent(in) :: doWeDoIt
  do_contraction = doWeDoIt
end subroutine set_do_contraction

function cont_coef(i_at, i_orb, i_pr) result(thecoef)
  implicit none
  integer, intent(in) :: i_at, i_orb, i_pr
  real(dp)            :: thecoef

  thecoef = atom_contractions(i_at)%coeffs(i_orb,i_pr)%a
end function cont_coef

function cont_coef_bk(i_at, i_orb, i_pr) result(thecoef)
  implicit none
  integer, intent(in) :: i_at, i_orb, i_pr
  real(dp)            :: thecoef

  thecoef = atom_cont_bk(i_at)%coeffs(i_orb,i_pr)%a
end function cont_coef_bk

subroutine set_coef(i_at, i_orb, i_pr, thecoef)
  implicit none
  integer,  intent(in) :: i_at, i_orb, i_pr
  real(dp), intent(in) :: thecoef

  atom_contractions(i_at)%coeffs(i_orb,i_pr)%a = thecoef
end subroutine set_coef

subroutine add_coef(i_at, i_orb, i_pr, thecoef)
  implicit none
  integer,  intent(in) :: i_at, i_orb, i_pr
  real(dp), intent(in) :: thecoef

  atom_contractions(i_at)%coeffs(i_orb,i_pr)%a = &
      atom_contractions(i_at)%coeffs(i_orb,i_pr)%a + thecoef
end subroutine add_coef

function cont_deriv(i_at, i_orb, i_pr) result(thederiv)
  implicit none
  integer, intent(in) :: i_at, i_orb, i_pr
  real(dp)            :: thederiv

  thederiv = atom_contractions(i_at)%coeffs(i_orb,i_pr)%dEda
end function cont_deriv

function cont_deriv_bk(i_at, i_orb, i_pr) result(thederiv)
  implicit none
  integer, intent(in) :: i_at, i_orb, i_pr
  real(dp)            :: thederiv

  thederiv = atom_cont_bk(i_at)%coeffs(i_orb,i_pr)%dEda
end function cont_deriv_bk

subroutine set_deriv(i_at, i_orb, i_pr, thederiv)
  implicit none
  integer,  intent(in) :: i_at, i_orb, i_pr
  real(dp), intent(in) :: thederiv

  atom_contractions(i_at)%coeffs(i_orb,i_pr)%dEda = thederiv
end subroutine set_deriv

subroutine add_deriv(i_at, i_orb, i_pr, thederiv)
  implicit none
  integer,  intent(in) :: i_at, i_orb, i_pr
  real(dp), intent(in) :: thederiv

  atom_contractions(i_at)%coeffs(i_orb,i_pr)%dEda = &
       atom_contractions(i_at)%coeffs(i_orb,i_pr)%dEda + thederiv
end subroutine add_deriv

subroutine set_total_coefs(the_number)
  implicit none
  integer, intent(in) :: the_number
  total_coefficients = the_number
end subroutine set_total_coefs

function get_total_coefs() result(the_number)
  implicit none
  integer :: the_number
  the_number = total_coefficients
end function get_total_coefs

subroutine set_spec_overlap(ispec, ipr, jpr, Sij)
  implicit none
  integer , intent(in) :: ispec, ipr, jpr
  real(dp), intent(in) :: Sij

  species_overlaps(ispec)%S(ipr,jpr) = Sij
  species_overlaps(ispec)%S(jpr,ipr) = Sij

end subroutine set_spec_overlap

function spec_S(ispec, ipr, jpr) result(Sij)
  implicit none
  integer , intent(in) :: ispec, ipr, jpr
  real(dp) :: Sij

  Sij = species_overlaps(ispec)%S(ipr,jpr)
end function spec_S

!---------------------------------------------------------------!
! Bureaucracy subroutines                                       !
!                                                               !
!   These deal with variable setup, utility functions and the   !
!   like. Most of them require information from the atm_types   !
!   or atmfuncs modules.                                        !
!---------------------------------------------------------------!
subroutine contract_orb_size(atom_type)
  ! Recieves an atom species and sets internal variables
  ! when doing contractions. This is called when setting up
  ! basis set and atom information.
  use atm_types, only: species_info
  use fdf      , only: fdf_get
  implicit none
  type(species_info), intent(inout) :: atom_type

  call set_do_contraction( fdf_get('Basis.contraction',.false.) )
  if (.not. doing_contractions()) return

  atom_type%n_cont_orbs = num_orbs(atom_type%z)
  atom_type%contracted = .true.
end subroutine contract_orb_size

function num_orbs(atom_z) result(n_cont_orbs)
  ! Indicates the number of (contracted) orbitals for a given atom.
  ! This value is somewhat arbitrary for now, chosen so that we
  ! have at least some excited state participation in the SCF.
  implicit none
  integer, intent(in)  :: atom_z
  integer :: n_cont_orbs

  n_cont_orbs = 0
  select case(atom_z)
  case ( 1,2 )
    ! H-He, valence (s) + 1
    n_cont_orbs = 1
  case ( 3:20, 31:38, 49:56, 81:88, 113:118 )
    ! s and p blocks, valence (s+p) + 2
    n_cont_orbs = 5
  case ( 21:30, 39:48, 71:80, 103:112 )
    ! transition metals, valence (s+d) + 2
    n_cont_orbs = 8
  case ( 57:70,89:102 )
    ! f-block, valence (s+d+f)
    n_cont_orbs = 13
  end select
end function num_orbs

subroutine setup_contractions( atm_species, n_atoms, n_species )
  ! Allocates the contractions array according to the atomic species
  ! present. All nodes allocate this array in full for now, although
  ! that should be changed for better memory management.
  ! This is called when setting up atom lists.
  use atmfuncs, only: nofis, noprims, izofis
  use fdf     , only: fdf_get

  implicit none
  integer, intent(in) :: atm_species(:)
  integer, intent(in) :: n_atoms
  integer, intent(in) :: n_species

  integer :: iatom, ispec, tot_conts, iprim, iorb

  ! We repeat this here to avoid broadcasting.
  call set_do_contraction( fdf_get('Basis.contraction',.false.) )
  if (.not. doing_contractions()) return

  allocate(atom_contractions(n_atoms))
  allocate(atom_cont_bk(n_atoms))

  tot_conts = 0
  do iatom = 1, n_atoms
    ispec = atm_species(iatom)
    allocate( atom_contractions(iatom)%coeffs(nofis(ispec), noprims(ispec)) )
    allocate( atom_cont_bk(iatom)%coeffs(nofis(ispec), noprims(ispec)) )
    tot_conts = tot_conts + nofis(ispec) * noprims(ispec)
  enddo
  call set_total_coefs(tot_conts)

  do iatom = 1, n_atoms
    ispec = atm_species(iatom)

    select case( izofis( ispec ) )
    case ( 1, 2 )
      ! do iorb = 1, nofis(ispec)
      !   do iprim = 1, noprims(ispec)
      !     call set_coef(iatom, iorb, iprim,  1.0_dp)
      !   enddo
      ! enddo
      ! call set_coef( iatom, 1, 1, 0.2872053_dp )
      ! call set_coef( iatom, 1, 2, 0.2601428_dp )
      ! call set_coef( iatom, 1, 5, -0.0187997_dp )
      ! call set_coef( 2, 1, 5, 0.0187997_dp )
      call set_coef( iatom, 1, 1,  0.28720534_dp )
      call set_coef( iatom, 1, 2,  0.26014275_dp )
      call set_coef( iatom, 1, 5, -0.01879971_dp )
      call set_coef( 2, 1, 5, 0.01879971_dp )
    case ( 3:20, 31:38, 49:56, 81:88, 113:118 )
      if ( iatom == 1 ) then
        call set_coef( iatom,    1,    1,    -0.71693864_dp )
        call set_coef( iatom,    1,    2,     0.18788431_dp )
        call set_coef( iatom,    1,    3,    -0.00000000_dp )
        call set_coef( iatom,    1,    4,    -0.00000000_dp )
        call set_coef( iatom,    1,    5,    -0.45369754_dp )
        call set_coef( iatom,    1,    6,    -0.00000000_dp )
        call set_coef( iatom,    1,    7,    -0.00000000_dp )
        call set_coef( iatom,    1,    8,    -0.06683421_dp )
        call set_coef( iatom,    1,    9,     0.00000000_dp )
        call set_coef( iatom,    1,   10,     0.00000000_dp )
        call set_coef( iatom,    1,   11,    -0.01979383_dp )
        call set_coef( iatom,    1,   12,     0.00000000_dp )
        call set_coef( iatom,    1,   13,     0.03428391_dp )
        call set_coef( iatom,    2,    1,     0.33308196_dp )
        call set_coef( iatom,    2,    2,     0.18521551_dp )
        call set_coef( iatom,    2,    3,    -0.00000000_dp )
        call set_coef( iatom,    2,    4,    -0.00000000_dp )
        call set_coef( iatom,    2,    5,     0.55028838_dp )
        call set_coef( iatom,    2,    6,    -0.00000000_dp )
        call set_coef( iatom,    2,    7,    -0.00000000_dp )
        call set_coef( iatom,    2,    8,    -0.20146125_dp )
        call set_coef( iatom,    2,    9,     0.00000000_dp )
        call set_coef( iatom,    2,   10,     0.00000000_dp )
        call set_coef( iatom,    2,   11,     0.01382078_dp )
        call set_coef( iatom,    2,   12,     0.00000000_dp )
        call set_coef( iatom,    2,   13,    -0.02393828_dp )
        call set_coef( iatom,    3,    1,    -0.00000000_dp )
        call set_coef( iatom,    3,    2,    -0.00000000_dp )
        call set_coef( iatom,    3,    3,     0.24972051_dp )
        call set_coef( iatom,    3,    4,    -0.24972056_dp )
        call set_coef( iatom,    3,    5,     0.00000000_dp )
        call set_coef( iatom,    3,    6,     0.05529565_dp )
        call set_coef( iatom,    3,    7,    -0.05529566_dp )
        call set_coef( iatom,    3,    8,     0.00000000_dp )
        call set_coef( iatom,    3,    9,    -0.02257448_dp )
        call set_coef( iatom,    3,   10,     0.00000000_dp )
        call set_coef( iatom,    3,   11,     0.00000000_dp )
        call set_coef( iatom,    3,   12,     0.02257449_dp )
        call set_coef( iatom,    3,   13,    -0.00000000_dp )
        call set_coef( iatom,    4,    1,     0.00000000_dp )
        call set_coef( iatom,    4,    2,     0.00000000_dp )
        call set_coef( iatom,    4,    3,     0.24972056_dp )
        call set_coef( iatom,    4,    4,     0.24972051_dp )
        call set_coef( iatom,    4,    5,     0.00000000_dp )
        call set_coef( iatom,    4,    6,     0.05529566_dp )
        call set_coef( iatom,    4,    7,     0.05529565_dp )
        call set_coef( iatom,    4,    8,    -0.00000000_dp )
        call set_coef( iatom,    4,    9,    -0.02257449_dp )
        call set_coef( iatom,    4,   10,     0.00000000_dp )
        call set_coef( iatom,    4,   11,    -0.00000000_dp )
        call set_coef( iatom,    4,   12,    -0.02257448_dp )
        call set_coef( iatom,    4,   13,     0.00000000_dp )
        call set_coef( iatom,    5,    1,     0.18199788_dp )
        call set_coef( iatom,    5,    2,     0.17490619_dp )
        call set_coef( iatom,    5,    3,     0.00000000_dp )
        call set_coef( iatom,    5,    4,    -0.00000000_dp )
        call set_coef( iatom,    5,    5,    -0.17954240_dp )
        call set_coef( iatom,    5,    6,     0.00000000_dp )
        call set_coef( iatom,    5,    7,    -0.00000000_dp )
        call set_coef( iatom,    5,    8,    -0.21863855_dp )
        call set_coef( iatom,    5,    9,    -0.00000000_dp )
        call set_coef( iatom,    5,   10,     0.00000000_dp )
        call set_coef( iatom,    5,   11,    -0.01956050_dp )
        call set_coef( iatom,    5,   12,     0.00000000_dp )
        call set_coef( iatom,    5,   13,     0.03387977_dp )
      else
        call set_coef( iatom,    1,    1,    -0.71693864_dp )
        call set_coef( iatom,    1,    2,     0.18788431_dp )
        call set_coef( iatom,    1,    3,    -0.00000000_dp )
        call set_coef( iatom,    1,    4,    -0.00000000_dp )
        call set_coef( iatom,    1,    5,     0.45369754_dp )
        call set_coef( iatom,    1,    6,    -0.00000000_dp )
        call set_coef( iatom,    1,    7,    -0.00000000_dp )
        call set_coef( iatom,    1,    8,     0.06683420_dp )
        call set_coef( iatom,    1,    9,    -0.00000000_dp )
        call set_coef( iatom,    1,   10,     0.00000000_dp )
        call set_coef( iatom,    1,   11,    -0.01979383_dp )
        call set_coef( iatom,    1,   12,    -0.00000000_dp )
        call set_coef( iatom,    1,   13,     0.03428391_dp )
        call set_coef( iatom,    2,    1,    -0.33308196_dp )
        call set_coef( iatom,    2,    2,    -0.18521551_dp )
        call set_coef( iatom,    2,    3,    -0.00000000_dp )
        call set_coef( iatom,    2,    4,    -0.00000000_dp )
        call set_coef( iatom,    2,    5,     0.55028838_dp )
        call set_coef( iatom,    2,    6,    -0.00000000_dp )
        call set_coef( iatom,    2,    7,    -0.00000000_dp )
        call set_coef( iatom,    2,    8,    -0.20146124_dp )
        call set_coef( iatom,    2,    9,    -0.00000000_dp )
        call set_coef( iatom,    2,   10,     0.00000000_dp )
        call set_coef( iatom,    2,   11,    -0.01382078_dp )
        call set_coef( iatom,    2,   12,    -0.00000000_dp )
        call set_coef( iatom,    2,   13,     0.02393828_dp )
        call set_coef( iatom,    3,    1,    -0.00000000_dp )
        call set_coef( iatom,    3,    2,    -0.00000000_dp )
        call set_coef( iatom,    3,    3,     0.24972051_dp )
        call set_coef( iatom,    3,    4,    -0.24972056_dp )
        call set_coef( iatom,    3,    5,    -0.00000000_dp )
        call set_coef( iatom,    3,    6,     0.05529565_dp )
        call set_coef( iatom,    3,    7,    -0.05529566_dp )
        call set_coef( iatom,    3,    8,    -0.00000000_dp )
        call set_coef( iatom,    3,    9,     0.02257448_dp )
        call set_coef( iatom,    3,   10,     0.00000000_dp )
        call set_coef( iatom,    3,   11,     0.00000000_dp )
        call set_coef( iatom,    3,   12,    -0.02257449_dp )
        call set_coef( iatom,    3,   13,    -0.00000000_dp )
        call set_coef( iatom,    4,    1,    -0.00000000_dp )
        call set_coef( iatom,    4,    2,    -0.00000000_dp )
        call set_coef( iatom,    4,    3,     0.24972056_dp )
        call set_coef( iatom,    4,    4,     0.24972051_dp )
        call set_coef( iatom,    4,    5,     0.00000000_dp )
        call set_coef( iatom,    4,    6,     0.05529566_dp )
        call set_coef( iatom,    4,    7,     0.05529565_dp )
        call set_coef( iatom,    4,    8,     0.00000000_dp )
        call set_coef( iatom,    4,    9,     0.02257449_dp )
        call set_coef( iatom,    4,   10,     0.00000000_dp )
        call set_coef( iatom,    4,   11,    -0.00000000_dp )
        call set_coef( iatom,    4,   12,     0.02257448_dp )
        call set_coef( iatom,    4,   13,     0.00000000_dp )
        call set_coef( iatom,    5,    1,     0.18199789_dp )
        call set_coef( iatom,    5,    2,     0.17490619_dp )
        call set_coef( iatom,    5,    3,     0.00000000_dp )
        call set_coef( iatom,    5,    4,    -0.00000000_dp )
        call set_coef( iatom,    5,    5,     0.17954240_dp )
        call set_coef( iatom,    5,    6,     0.00000000_dp )
        call set_coef( iatom,    5,    7,    -0.00000000_dp )
        call set_coef( iatom,    5,    8,     0.21863855_dp )
        call set_coef( iatom,    5,    9,     0.00000000_dp )
        call set_coef( iatom,    5,   10,     0.00000000_dp )
        call set_coef( iatom,    5,   11,    -0.01956050_dp )
        call set_coef( iatom,    5,   12,    -0.00000000_dp )
        call set_coef( iatom,    5,   13,     0.03387977_dp )
      endif




      ! do iorb = 1, nofis(ispec)
      !   do iprim = 1, noprims(ispec)
      !     call set_coef(iatom, iorb, iprim,  1.0_dp)
      !   enddo
      ! enddo
      ! call set_coef(iatom, 1, 1, 10.0_dp)
      ! call set_coef(iatom, 1, 2, 10.0_dp)
      ! call set_coef(iatom, 2, 1, 10.0_dp)
      ! call set_coef(iatom, 3, 1, 10.0_dp)
      ! call set_coef(iatom, 4, 1, 10.0_dp)
      ! call set_coef(iatom, 2, 3, 10.0_dp)
      ! call set_coef(iatom, 3, 4, 10.0_dp)
      ! call set_coef(iatom, 4, 5, 10.0_dp)
      ! call set_coef(iatom, 2, 6, 10.0_dp)
      ! call set_coef(iatom, 3, 7, 10.0_dp)
      ! call set_coef(iatom, 4, 8, 10.0_dp)
      !call set_coef(iatom, 5,  9, 2.0_dp) ! dxy
      !call set_coef(iatom, 5, 10, 2.0_dp) ! dyz
      !call set_coef(iatom, 5, 11, 2.0_dp) ! dz2
      !call set_coef(iatom, 5, 12, 2.0_dp) ! dxz
      !call set_coef(iatom, 5, 13, 2.0_dp) ! dx2-y2

      ! call set_coef(iatom, 1, 1,  0.5_dp) ! s
      ! call set_coef(iatom, 2, 3,  0.8_dp) ! py
      ! call set_coef(iatom, 3, 4,  0.8_dp) ! pz
      ! call set_coef(iatom, 4, 5,  0.8_dp) ! px
      ! call set_coef(iatom, 1, 2,  0.5_dp) ! s
      ! call set_coef(iatom, 2, 6,  0.2_dp) ! py
      ! call set_coef(iatom, 3, 7,  0.2_dp) ! pz
      ! call set_coef(iatom, 4, 8,  0.2_dp) ! px
      ! call set_coef(iatom, 3,  9,  0.2_dp) ! dxy
      ! call set_coef(iatom, 4, 10,  0.2_dp) ! dyz
      ! call set_coef(iatom, 1, 11,  0.2_dp) ! dz2
      ! call set_coef(iatom, 2, 12,  0.2_dp) ! dxz
      ! call set_coef(iatom, 1, 13,  0.2_dp) ! dx2-y2
    case default
      print*, "WRONG IZ"
    end select
  enddo

  ! We set up the atomic overlaps.
  allocate( species_overlaps(n_species) )
  do ispec = 1, n_species
    allocate( species_overlaps(ispec)%S(noprims(ispec), noprims(ispec)) )
    species_overlaps(ispec)%S = 0.0_dp
  enddo
end subroutine setup_contractions

subroutine destroy_contractions()
  use alloc, only: de_alloc
  ! Deallocates the contraction coefficients and
  ! related structures.
  implicit none
  integer :: iatom

  if ( .not. do_contraction ) return
  do_contraction = .false.
  if (allocated(atom_contractions)) then
    do iatom = 1, size(atom_contractions,1)
      if (allocated(atom_contractions(iatom)%coeffs)) &
        deallocate(atom_contractions(iatom)%coeffs)
    enddo
    deallocate(atom_contractions)
  endif
  if (allocated(atom_cont_bk)) then
    do iatom = 1, size(atom_cont_bk,1)
      if (allocated(atom_cont_bk(iatom)%coeffs)) &
        deallocate(atom_cont_bk(iatom)%coeffs)
    enddo
    deallocate(atom_cont_bk)
  endif
  if (allocated(species_overlaps)) then
    do iatom = 1, size(species_overlaps,1)
      if (allocated(species_overlaps(iatom)%S)) &
        deallocate(species_overlaps(iatom)%S)
    enddo
    deallocate(species_overlaps)
  endif

  call delete( prim_S_1D )
  call delete( prim_Dmat_1D )
  call delete( prim_Hvkb_1D )
  call delete( prim_Hkin_1D )
  call delete( prim_H_2D )
  call delete( prim_H_so_off_2D )
  call delete( prim_sparse_pattern )

  nullify( prim_S, prim_D, prim_H, prim_Hvkb, prim_Hkin, prim_H_so_off )
end subroutine destroy_contractions

subroutine normalize_contraction(i_atom, i_spec, i_orb, n_term)
  ! Multiplies all of the contraction coefficients involved in
  ! a given orbital for a (presumably) normalization value.
  ! This is called when coefficients normalization is required.
  use atmfuncs, only: noprims
  implicit none
  integer , intent(in) :: i_spec, i_atom, i_orb
  real(dp), intent(in) :: n_term

  integer  :: iprim
  real(dp) :: coef

  do iprim = 1, noprims(i_spec)
    coef = cont_coef(i_atom, i_orb, iprim) * n_term
    call set_coef(i_atom, i_orb, iprim, coef)
  enddo
end subroutine normalize_contraction

subroutine bcast_derivs()
  ! Usually each node calculates only the derivatives associated with
  ! their local orbitals. Here we communicate all values between nodes
  ! so that each node gets the full information.
#ifdef MPI
  use alloc     , only : re_alloc, de_alloc
  use mpi_siesta, only : MPI_COMM_WORLD, MPI_ALLREDUCE, MPI_double_precision, &
                         MPI_sum
  use parallel  , only : nodes
  use precision , only : dp
#endif
  implicit none
#ifdef MPI
  integer           :: MPI_error, iatom, iorb, iprim, buf_size, ibuf
  real(dp), pointer :: buffer(:), rcvbuffer(:)

  if (nodes == 1) return

  buf_size = get_total_coefs()
  nullify(buffer, rcvbuffer)
  call re_alloc(buffer, 1, buf_size, 'buffer', 'bcast_derivs')
  ! We pack everything in the buffer.
  ibuf   = 1
  buffer = 0.0_dp
  do iatom = 1, size(atom_contractions,1)
  do iorb  = 1, size(atom_contractions(iatom)%coeffs,1)
  do iprim = 1, size(atom_contractions(iatom)%coeffs,2)
    buffer(ibuf) = cont_deriv(iatom, iorb, iprim)
    ibuf = ibuf +1
  enddo
  enddo
  enddo

  call re_alloc(rcvbuffer, 1, buf_size, 'rcvbuffer', 'bcast_derivs')
  call MPI_ALLREDUCE( buffer, rcvbuffer, buf_size, MPI_double_precision, &
                      MPI_sum, MPI_COMM_WORLD, MPI_error )
  call de_alloc(buffer, 'buffer', 'bcast_derivs')

  ! And now we unpack the buffer.
  ibuf = 1
  do iatom = 1, size(atom_contractions,1)
  do iorb  = 1, size(atom_contractions(iatom)%coeffs,1)
  do iprim = 1, size(atom_contractions(iatom)%coeffs,2)
    call set_deriv(iatom, iorb, iprim, rcvbuffer(ibuf))
    ibuf = ibuf +1
  enddo
  enddo
  enddo

  call de_alloc(rcvbuffer, 'rcvbuffer', 'bcast_derivs')
#endif
end subroutine bcast_derivs

subroutine rms_derivs( total_rms, max_der )
  ! Gets the total RMS of Energy derivatives with
  ! respect to coefficients. Useful for convergence checks.
  use precision, only: dp
  implicit none
  real(dp), intent(out) :: total_rms, max_der
  integer  :: iatom, iorb, iprim
  real(dp) :: dummy

  max_der   = 0.0_dp
  total_rms = 0.0_dp
  do iatom = 1, size(atom_contractions,1)
  do iorb  = 1, size(atom_contractions(iatom)%coeffs,1)
  do iprim = 1, size(atom_contractions(iatom)%coeffs,2)
    dummy = cont_deriv(iatom, iorb, iprim)
    max_der   = max(max_der, abs(dummy))
    total_rms = total_rms + dummy * dummy
  enddo
  enddo
  enddo

  total_rms = sqrt( total_rms / get_total_coefs() )
end subroutine rms_derivs

subroutine move_coefs( step )
  ! Displaces all contraction coefficients in the direction
  ! of -DE/Da derivative, by a magnitude modulated by
  ! the "step" input.
  implicit none
  real(dp), intent(in) :: step
  integer  :: iatom, iorb, iprim
  real(dp) :: coef

  do iatom = 1, size(atom_contractions,1)
  do iorb  = 1, size(atom_contractions(iatom)%coeffs,1)
  do iprim = 1, size(atom_contractions(iatom)%coeffs,2)
    coef = cont_coef(iatom, iorb, iprim) &
           - step * cont_deriv(iatom, iorb, iprim)
    call set_coef( iatom, iorb, iprim, coef )
  enddo
  enddo
  enddo
end subroutine move_coefs

subroutine backup_derivs( )
  implicit none
  integer :: iatom, iorb, iprim

  do iatom = 1, size(atom_contractions,1)
  do iorb  = 1, size(atom_contractions(iatom)%coeffs,1)
  do iprim = 1, size(atom_contractions(iatom)%coeffs,2)
    atom_cont_bk(iatom)%coeffs(iorb,iprim)%dEda = &
                        cont_deriv(iatom, iorb, iprim)
  enddo
  enddo
  enddo
end subroutine backup_derivs

subroutine backup_coefs( )
  implicit none
  integer  :: iatom, iorb, iprim

  do iatom = 1, size(atom_contractions,1)
  do iorb  = 1, size(atom_contractions(iatom)%coeffs,1)
  do iprim = 1, size(atom_contractions(iatom)%coeffs,2)
    atom_cont_bk(iatom)%coeffs(iorb,iprim)%a = &
                      cont_coef(iatom, iorb, iprim)
  enddo
  enddo
  enddo
end subroutine backup_coefs

subroutine get_coef_array( coef_array )
  implicit none
  real(dp), intent(out) :: coef_array(*)
  integer  :: iatom, iorb, iprim, iarr

  iarr = 0
  do iatom = 1, size(atom_contractions,1)
  do iorb  = 1, size(atom_contractions(iatom)%coeffs,1)
  do iprim = 1, size(atom_contractions(iatom)%coeffs,2)
    iarr = iarr +1
    coef_array(iarr) = cont_coef(iatom, iorb, iprim)
  enddo
  enddo
  enddo
end subroutine get_coef_array

subroutine get_deriv_array( coef_array )
  implicit none
  real(dp), intent(out) :: coef_array(*)
  integer  :: iatom, iorb, iprim, iarr

  iarr = 0
  do iatom = 1, size(atom_contractions,1)
  do iorb  = 1, size(atom_contractions(iatom)%coeffs,1)
  do iprim = 1, size(atom_contractions(iatom)%coeffs,2)
    iarr = iarr +1
    coef_array(iarr) = cont_deriv(iatom, iorb, iprim)
  enddo
  enddo
  enddo
end subroutine get_deriv_array

subroutine set_coef_array( coef_array )
  implicit none
  real(dp), intent(out) :: coef_array(*)
  integer  :: iatom, iorb, iprim, iarr

  iarr = 0
  do iatom = 1, size(atom_contractions,1)
  do iorb  = 1, size(atom_contractions(iatom)%coeffs,1)
  do iprim = 1, size(atom_contractions(iatom)%coeffs,2)
    iarr = iarr +1
    call set_coef(iatom, iorb, iprim, coef_array(iarr))
  enddo
  enddo
  enddo
end subroutine set_coef_array
!---------------------------------------------------------------!
! AtmFuncs wrappers                                             !
!                                                               !
!   These subroutines perform functions analogous to those found!
!   in atmFuncs module, calculating phi values, rcut, etc. All  !
!   of these require access to the atmFuncs module.             !
!---------------------------------------------------------------!
subroutine contract_all_phi(iatom, ispec, nphi, phi, grphi)
  ! Applies the contraction to all basis sets of a given atom.
  !
  ! This is done separately form allphi for two reasons:
  !   1) you may want to get all primitives separately.
  !   2) We do not need to modify all_phi calls in order
  !      to include the atom index.
  !   3) Modifying all_phi would imply mutual dependence between
  !      this module and atmfuncs.
  !
  ! This subroutine REPLACES the input phi/ phi gradients.
  ! It is assumed that the input arrays contain all of the
  ! primitive Phi values for a given atom, here we just apply
  ! the contraction over a SINGLE ATOM.
  !
  ! Input:
  !   iatom : the atom's index.
  !   ispec : the atom's species index (isa).
  ! Input / Output:
  !   nphi  : total number of functions (it essentialy changes
  !           from n_primitives to n_contracted_orbs)
  !   phi   : on input, the primitive phi values; on output, the
  !           contracted phi values.
  !   grphi : on input, the primitive gradient values; on output,
  !           the contracted gradient values.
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

    if (abs(coef) > 1.D-10 ) then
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

function rcut_contracted(i_spec, i_atom, i_orb) result(the_rcut)
  ! This establishes the rcut value for a given orbital
  ! as the maximum rcut of its primitives.
  ! Inputs: atom index, species, wanted orbital.
  ! Outputs: maximum rcut for a given orbital.
  use atmfuncs, only: rcut, noprims
  implicit none
  integer, intent(in) :: i_spec, i_atom, i_orb

  integer  :: iprim
  real(dp) :: the_rcut

  the_rcut = 0._dp
  do iprim = 1, noprims(i_spec)
    if (abs(cont_coef(i_atom,i_orb,iprim)) > 1.D-10) then
      the_rcut = max(the_rcut, rcut(i_spec, iprim))
    endif
  enddo
end function rcut_contracted

function atom_rmax( i_spec ) result(the_rcut)
  ! Given an atomic species, this returns the maximum
  ! value for rcut among its primitives.
  use atmfuncs, only: rcut, noprims
  implicit none
  integer, intent(in) :: i_spec
  integer  :: iprim
  real(dp) :: the_rcut

  the_rcut = 0._dp
  do iprim = 1, noprims(i_spec)
    the_rcut = max(the_rcut, rcut(i_spec, iprim))
  enddo
end function atom_rmax

function atmpopfio_contracted(i_spec, i_orb) result(thePop)
  ! This assigns the contracted atomic population needed
  ! for the atomic density matrix. Work in progress, we
  ! need to check we are doing this properly.
  use atmfuncs, only: atmpopfio, noprims, nofis
  implicit none

  integer, intent(in) :: i_spec, i_orb
  integer  :: iprim, intpot
  logical  :: fractional
  real(dp) :: thePop, totPop, currPop

  ! We first calculate the total population for a given atom.
  ! Then we assing that population to orbitals one by one.
  totPop  = 0._dp
  do iprim = 1, noprims(i_spec)
    totPop = totPop + atmpopfio( i_spec, iprim )
  enddo
  currPop = totPop - 2.0_dp * ( i_orb -1 )

  thePop = 0._dp
  if ( currPop < 1D-6 ) then
    thePop = 0._dp
  else if ( ( abs( currPop - 2.0_dp ) < 1D-6 ) .or. ( currPop > 2.0_dp) ) then
    thePop = 2.0_dp
  else if ( abs( currPop - 1.0_dp ) < 1D-6 ) then
    thePop = 1.0_dp
  else if ( currPop < 1.0_dp) then
    thePop = currPop
  endif

end function atmpopfio_contracted

! Calculates the contracted function phiatm.
subroutine phiatm_contracted(i_spec, i_orb, i_atom, r, phi, grphi)
  use atmfuncs, only: phiatm, noprims
  implicit none
  integer , intent(in)  :: i_spec, i_orb, i_atom
  real(dp), intent(in)  :: r(3)
  real(dp), intent(out) :: phi, grphi(3)

  real(dp) :: ccoef, phi_t
  real(dp) :: grphi_t(3)
  integer  :: iprim

  phi   = 0._dp
  grphi = 0._dp

  do iprim = 1, noprims(i_spec)
    ccoef = cont_coef(i_atom, i_orb, iprim)

    if ( abs( ccoef ) < 1.D-10 ) cycle

    call phiatm( i_spec, iprim, r, phi_t, grphi_t )
    phi = phi + phi_t * ccoef
    grphi(1:3) = grphi(1:3) + grphi_t(1:3) * ccoef
  enddo
end subroutine phiatm_contracted

end module contract_basis

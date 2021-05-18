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
  ! This module's subs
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
  type(atom_contraction_base), allocatable, public :: atom_contractions(:)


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

contains

! GETTERS/SETTERS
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

subroutine add_coef(i_at, i_orb, i_pr, thecoef)
  implicit none
  integer,  intent(in) :: i_at, i_orb, i_pr
  real(dp), intent(in) :: thecoef

  atom_contractions(i_at)%coeffs(i_orb,i_pr)%a = &
      atom_contractions(i_at)%coeffs(i_orb,i_pr)%a + thecoef
end subroutine add_coef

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

! Now the useful stuff.
subroutine contract_orb_size(atom_type)
  use atm_types, only: species_info
  use fdf      , only: fdf_get
  implicit none
  type(species_info), intent(inout) :: atom_type

  call set_do_contraction( fdf_get('Basis.contraction',.false.) )
  if (.not. doing_contractions()) return

  atom_type%n_cont_orbs = num_orbs(atom_type%z)
  atom_type%contracted = .true.
end subroutine contract_orb_size

! Allocates the contractions array according to the atomic species present.
subroutine setup_contractions(atm_species, n_atoms)
  use atmfuncs, only: nofis, noprims
  use fdf     , only: fdf_get

  implicit none
  integer, intent(in) :: atm_species(:)

  integer :: n_atoms, iatom, ispec, tot_conts

  ! We repeat this here to avoid broadcasting.
  call set_do_contraction( fdf_get('Basis.contraction',.false.) )
  if (.not. doing_contractions()) return

  n_atoms = size(atm_species,1)
  allocate(atom_contractions(n_atoms))

  tot_conts = 0
  do iatom = 1, n_atoms
    ispec = atm_species(iatom)
    allocate( atom_contractions(iatom)%coeffs(nofis(ispec), noprims(ispec)) )
    tot_conts = tot_conts + nofis(ispec) * noprims(ispec)
  enddo
  call set_total_coefs(tot_conts)

  do iatom = 1, n_atoms
    call set_coef(iatom, 1, 1,  0.999_dp)
    call set_coef(iatom, 1, 3,  0.1_dp)
    call set_coef(iatom, 2, 2,  0.999_dp)
    call set_coef(iatom, 2, 4,  0.1_dp)
    call set_coef(iatom, 3, 5,  1.0_dp)


    !  call set_coef(iatom, 1, 1,  0.99_dp)
    !  call set_coef(iatom, 1, 2,  0.0_dp)
    !  call set_coef(iatom, 1, 3,  0.01_dp)
    !  call set_coef(iatom, 1, 4,  0.01_dp)
    !  call set_coef(iatom, 1, 5,  0.0_dp)

    !  call set_coef(iatom, 2, 1, 0.0_dp)
    !  call set_coef(iatom, 2, 2, 0.99_dp)
    !  call set_coef(iatom, 2, 3, 0.0_dp)
    !  call set_coef(iatom, 2, 4, 0.0_dp)
    !  call set_coef(iatom, 2, 5, -0.15_dp)


    ! call set_coef(iatom, 1, 1,  1.0_dp/sqrt(5.0_dp))
    ! call set_coef(iatom, 1, 2,  1.0_dp/sqrt(5.0_dp))
    ! call set_coef(iatom, 1, 3,  1.0_dp/sqrt(5.0_dp))
    ! call set_coef(iatom, 1, 4,  1.0_dp/sqrt(5.0_dp))
    ! call set_coef(iatom, 1, 5,  1.0_dp/sqrt(5.0_dp))
    ! call set_coef(iatom, 2, 1,  1.0_dp/sqrt(5.0_dp))
    ! call set_coef(iatom, 2, 2,  1.0_dp/sqrt(5.0_dp))
    ! call set_coef(iatom, 2, 3, -1.0_dp/sqrt(5.0_dp))
    ! call set_coef(iatom, 2, 4, -1.0_dp/sqrt(5.0_dp))
    ! call set_coef(iatom, 2, 5, -1.0_dp/sqrt(5.0_dp))
  enddo
end subroutine setup_contractions

! Deallocates the contraction coefficients.
subroutine destroy_contractions()
  implicit none
  integer :: iatom

  if (allocated(atom_contractions)) then
    do iatom = 1, size(atom_contractions,1)
      if (allocated(atom_contractions(iatom)%coeffs)) &
        deallocate(atom_contractions(iatom)%coeffs)
    enddo
    deallocate(atom_contractions)
  endif

  do_contraction = .false.
end subroutine destroy_contractions

subroutine normalize_contraction(i_atom, i_spec, i_orb, n_term)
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

  return
end subroutine bcast_derivs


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
    n_cont_orbs = 3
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


! This establishes the rcut value for a given orbital as the maximum rcut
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
    if (abs(cont_coef(i_atom,i_orb,iprim)) > 1.D-10) then
      the_rcut = max(the_rcut, rcut(i_spec, iprim))
    endif
  enddo
end function rcut_contracted

function atom_rmax( i_spec ) result(the_rcut)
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
  use atmfuncs, only: atmpopfio, noprims, nofis
  implicit none

  integer, intent(in) :: i_spec, i_orb
  integer  :: iprim, intpot
  logical  :: fractional
  real(dp) :: thePop, totPop

  ! We first calculate the total population for a given atom.
  ! Then we assing that population to orbitals one by one.
  totPop  = 0._dp
  do iprim = 1, noprims(i_spec)
    totPop = totPop + atmpopfio( i_spec, iprim )
  enddo

  ! For now we assign one by one, but maybe this
  ! should be handled in a better way.
  thePop = 0._dp
  fractional = ( ceiling(totPop) - floor(totPop) /= 0 )
  if ( i_orb > floor(totPop) +1 ) return
  if ( i_orb > floor(totPop) .and. .not. fractional) return

  thePop = 1.0_dp
  ! Fractional occupation
  if ( i_orb == floor(totPop) +1 ) thePop = totPop - floor(totPop)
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
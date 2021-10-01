!
! Copyright (C) 1996-2021	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module contract_basis
  ! This module is basically a toolbox for most needs regarding
  ! contracted orbitals. Every contraction coefficient is accessed
  ! via three indexes:
  !   * atom index within supercell cell
  !   * contracted orbital index within the atom
  !   * primitive orbital index within the atom
  !
  !   All routines use indxua to convert atom index to the unit cell
  ! in order to properly access contract_basis_core subroutines.
  !   We can also find here sparse matrices, pointers and sparsity
  ! structures for the primitive space.
  !
  ! Input variables in this module:
  !  * Basis.Contraction.Tol (0.01) Sets the convergence threshold
  !                                 for contraction coefficients.
  use class_dSpData1D, only : dSpData1D, delete
  use class_dSpData2D, only : dSpData2D, delete
  use class_zSpData2D, only : zSpData2D, delete
  use class_Sparsity , only : Sparsity
  use precision      , only : dp

  implicit none
  public :: doing_contractions   ! Checks whether we are doing contractions.
  public :: set_coef_tolerance   ! Reads tolerance input option.
  public :: destroy_contractions ! Deallocates arrays.

  ! See contract_basis_core for further information on these.
  public :: cont_coef            ! Retrieves contraction coefficient.
  public :: cont_deriv           ! Retrieves dEda value.
  public :: set_coef             ! Sets a contraction coefficient.
  public :: set_deriv            ! Sets dEda value.
  public :: add_coef             ! Adds value to a contraction coefficient.
  public :: add_deriv            ! Adds value to dEda.
  public :: cont_linear_idx      ! Retrieves linear index for coefficients.

  public :: phiatm_contracted    ! Returns the value of an orbital
                                 ! wavefunction at a given coordinate.
  public :: rcut_contracted      ! Returns highest rcut for all contractions.
  public :: atmpopfio_contracted ! Sets atom orbital population
  public :: contract_all_phi     ! Given a set of primitive functions,
                                 ! returns their contractions.
  public :: rms_derivs           ! Gets the RMS and maximum absolute value
                                 ! between all of the dEda terms.

  ! The following three routines are wrappers for cont_optimization_iter,
  ! and basically control whether we are in a contraction optimization
  ! inner step or not.
  public :: set_contract_iter_count
  public :: in_contraction_loops
  public :: contraction_needs_this

  
  ! Global module variables.
  ! Convergence tolerance for coeffcients.
  real(dp), public :: coef_tol = 0.01_dp

  ! Analogs of sparse matrices
  integer, public :: maxnM_old = 0 ! Used in state_init.
  integer, public :: maxnMp    = 0
  ! Column indices in the CSR matrix (local to MPI Node)
  integer, public, pointer :: listMp(:)    => null()
  ! Index pointer to `listh` for each row in the CSR matrix, 0-based (local to MPI Node)
  integer, public, pointer :: listMptrp(:) => null()
  ! Number of non-zero elements per row in the CSR matrix (local to MPI Node)
  integer, public, pointer :: numMp(:)     => null()

  type(Sparsity) , public :: prim_sparse_pattern
  real(dp)       , public, pointer :: prim_S(:)          => null()
  real(dp)       , public, pointer :: prim_Hvkb(:)       => null()
  real(dp)       , public, pointer :: prim_Hkin(:)       => null()
  real(dp)       , public, pointer :: prim_H(:,:)        => null()
  complex(dp)    , public, pointer :: prim_H_so_off(:,:) => null()
  real(dp)       , public, pointer :: prim_H_so_on(:,:)  => null()
  type(dSpData1D), public :: prim_S_1D         ! Overlap
  type(dSpData1D), public :: prim_Hvkb_1D      ! KB Projector terms
  type(dSpData1D), public :: prim_Hkin_1D      ! Kinetic energy terms
  type(dSpData2D), public :: prim_H_2D         ! Full hamiltonian
  type(zSpData2D), public :: prim_H_so_off_2D  ! Spin-orbit offsite hamiltonian
  type(dSpData2D), public :: prim_H_so_on_2D   ! Spin-orbit on-site hamiltonian

  ! Indicates the current optimisation step.
  private
  integer :: cont_optimization_iter = 0
contains

! Just a wrapper to avoid replacing everywhere.
function doing_contractions( ) result( doWeDoIt )
  use contract_basis_c, only : doingc => doing_contractions
  implicit none
  logical :: doWeDoIt
  doWeDoIt = doingc()
end function doing_contractions

! The meat of this module is here.
function cont_coef( i_at, i_orb, i_pr ) result( thecoef )
  use atomlist        , only : indxua
  use contract_basis_c, only : cont_coef_c
  implicit none
  integer, intent(in) :: i_at, i_orb, i_pr
  real(dp)            :: thecoef
  integer :: iua

  iua = indxua( i_at )
  if ( iua == 0 ) iua = i_at
  thecoef = cont_coef_c( iua, i_orb, i_pr )
end function cont_coef

subroutine set_coef( i_at, i_orb, i_pr, thecoef )
  use atomlist        , only : indxua
  use contract_basis_c, only : set_coef_c
  implicit none
  integer,  intent(in) :: i_at, i_orb, i_pr
  real(dp), intent(in) :: thecoef
  integer :: iua

  iua = indxua( i_at )
  if ( iua == 0 ) iua = i_at
  call set_coef_c( iua, i_orb, i_pr, thecoef )
end subroutine set_coef

subroutine add_coef( i_at, i_orb, i_pr, thecoef )
  use atomlist        , only : indxua
  use contract_basis_c, only : add_coef_c
  implicit none
  integer,  intent(in) :: i_at, i_orb, i_pr
  real(dp), intent(in) :: thecoef
  integer :: iua

  iua = indxua( i_at )
  if ( iua == 0 ) iua = i_at
  call add_coef_c( iua, i_orb, i_pr, thecoef )
end subroutine add_coef

function cont_deriv( i_at, i_orb, i_pr ) result( thederiv )
  use atomlist        , only : indxua
  use contract_basis_c, only : cont_deriv_c
  implicit none
  integer, intent(in) :: i_at, i_orb, i_pr
  real(dp)            :: thederiv
  integer :: iua

  iua = indxua( i_at )
  if ( iua == 0 ) iua = i_at
  thederiv = cont_deriv_c( iua, i_orb, i_pr )
end function cont_deriv

subroutine set_deriv( i_at, i_orb, i_pr, thederiv )
  use atomlist        , only : indxua
  use contract_basis_c, only : set_deriv_c
  implicit none
  integer,  intent(in) :: i_at, i_orb, i_pr
  real(dp), intent(in) :: thederiv
  integer :: iua

  iua = indxua( i_at )
  if ( iua == 0 ) iua = i_at
  call set_deriv_c( iua, i_orb, i_pr, thederiv )
end subroutine set_deriv

subroutine add_deriv( i_at, i_orb, i_pr, thederiv )
  use atomlist        , only : indxua
  use contract_basis_c, only : add_deriv_c
  implicit none
  integer,  intent(in) :: i_at, i_orb, i_pr
  real(dp), intent(in) :: thederiv
  integer :: iua

  iua = indxua( i_at )
  if ( iua == 0 ) iua = i_at
  call add_deriv_c( iua, i_orb, i_pr, thederiv )
end subroutine add_deriv

subroutine rms_derivs( total_rms, max_der, max_atom_idx )
  ! Gets the total RMS of Energy derivatives with
  ! respect to coefficients. Useful for convergence checks.
  ! This wrapper is needed because of contract_fixed.
  use contract_basis_c, only : rms_derivs_c
  use contract_fixed  , only : is_atom_fixed
  use precision       , only : dp
  implicit none
  real(dp), intent(out) :: total_rms
  real(dp), intent(out) :: max_der
  integer , intent(out) :: max_atom_idx(3)
  integer  :: iatom, iorb, iprim
  real(dp) :: dummy

  call rms_derivs_c( total_rms, max_der, max_atom_idx, is_atom_fixed )
end subroutine rms_derivs

subroutine set_coef_tolerance()
  use fdf      , only : fdf_get
  use precision, only : dp
  implicit none
  coef_tol = fdf_get( 'Basis.Contraction.Tol', coef_tol )
end subroutine set_coef_tolerance

subroutine destroy_contractions()
  ! Deallocates primitive related arrays.
  implicit none

  call delete( prim_S_1D )
  call delete( prim_Hvkb_1D )
  call delete( prim_Hkin_1D )
  call delete( prim_H_2D )
  call delete( prim_H_so_off_2D )
  call delete( prim_sparse_pattern )

  nullify( prim_S, prim_H, prim_Hvkb, prim_Hkin, prim_H_so_off )
end subroutine destroy_contractions

function cont_linear_idx( i_at, i_orb, i_pr ) result( idx )
  use atomlist        , only : indxua
  use contract_basis_c, only : get_cont_linear_idx_c
  implicit none
  integer, intent(in) :: i_at, i_orb, i_pr
  integer :: iua, idx

  iua = indxua( i_at )
  if ( iua == 0 ) iua = i_at
  idx = get_cont_linear_idx_c( iua, i_orb, i_pr )
end function cont_linear_idx

subroutine set_contract_iter_count( iter_count )
  implicit none
  integer, intent(in) :: iter_count
  cont_optimization_iter = iter_count
end subroutine set_contract_iter_count

function in_contraction_loops( ) result( weAre )
  implicit none
  logical :: weAre

  weAre = .false.
  if ( cont_optimization_iter > 0 ) weAre = .true.
end function in_contraction_loops

function contraction_needs_this( ) result( weNeed )
  implicit none
  logical :: weNeed

  weNeed = .false.
  if ( cont_optimization_iter < 2 ) weNeed = .true.
end function contraction_needs_this

!---------------------------------------------------------------!
! AtmFuncs wrappers                                             !
!                                                               !
!   These subroutines perform functions analogous to those found!
!   in atmFuncs module, calculating phi values, rcut, etc. All  !
!   of these require access to the atmFuncs module.             !
!---------------------------------------------------------------!
subroutine contract_all_phi( iatom, ispec, nphi, phi, grphi )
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

  if ( .not. doing_contractions() ) return

  nphi_old = nphi
  allocate(phi_old(nphi))
  phi_old(:)  = phi(1:nphi)
  phi(1:nphi) = 0._dp

  if ( present(grphi) ) then
    allocate(grphi_old(3,nphi))
    grphi_old(:,:)  = grphi(:,1:nphi)
    grphi(:,1:nphi) = 0._dp
  endif

  do iphi = 1, nofis(ispec)
  do jprim = 1, noprims(ispec)
    coef = cont_coef(iatom,iphi,jprim)
    phi(iphi) = phi(iphi) + coef * phi_old(jprim)
    if ( present(grphi) ) &
          grphi(:,iphi) = grphi(:,iphi) + coef * grphi_old(:,jprim)
  enddo
  enddo

  nphi = nofis(ispec)
  deallocate(phi_old)
  if (present(grphi)) deallocate(grphi_old)
end subroutine contract_all_phi

function rcut_contracted( i_spec ) result( the_rcut )
  ! This establishes the rcut value for a given orbital
  ! as the maximum rcut of its primitives.
  ! Inputs: atom index, species, wanted orbital.
  ! Outputs: maximum rcut for a given orbital.
  use atmfuncs, only: rcut, noprims
  implicit none
  integer, intent(in) :: i_spec

  integer  :: iprim
  real(dp) :: the_rcut

  the_rcut = 0._dp
  do iprim = 1, noprims(i_spec)
    the_rcut = max(the_rcut, rcut(i_spec, iprim))
  enddo
end function rcut_contracted

function atmpopfio_contracted( i_spec, i_orb ) result( thePop )
  ! This assigns the contracted atomic population needed
  ! for the atomic density matrix. This does not matter much
  ! since it's only used in the first DM building.
  use atmfuncs, only: atmpopfio, noprims, nofis
  implicit none

  integer, intent(in) :: i_spec, i_orb
  integer  :: iprim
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
subroutine phiatm_contracted( i_spec, i_orb, i_atom, r, phi, grphi )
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

    call phiatm( i_spec, iprim, r, phi_t, grphi_t )
    phi = phi + phi_t * ccoef
    grphi(1:3) = grphi(1:3) + grphi_t(1:3) * ccoef
  enddo
end subroutine phiatm_contracted

end module contract_basis

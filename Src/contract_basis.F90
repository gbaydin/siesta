!
! Copyright (C) 1996-2021	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module contract_basis
  !! This module is basically a toolbox for most needs regarding
  !! contracted orbitals. Every contraction coefficient is accessed
  !! via three indexes:
  !!
  !!   * atom index within supercell cell
  !!   * contracted orbital index within the atom
  !!   * primitive orbital index within the atom
  !!
  !!   All routines use indxua to convert atom index to the unit cell
  !! in order to properly access contract_basis_core subroutines.
  !!   We can also find here sparse matrices, pointers and sparsity
  !! structures for the primitive space.
  !!
  !! Input variables in this module:
  !!
  !!  * Basis.Contraction.Tol (0.01) Sets the convergence threshold
  !!                                 for contraction coefficients.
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

  public :: set_contracted_supercell ! Reads option for bigger supercell.
  public :: do_increase_nsc      ! Asks for an increase in supercell size
                                 ! to avoid calculation problems.

  ! The following three routines are wrappers for cont_optimization_iter,
  ! and basically control whether we are in a contraction optimization
  ! inner step or not.
  public :: set_contract_iter_count
  public :: in_contraction_loops
  public :: contraction_needs_this


  ! Global module variables.
  real(dp), public :: coef_tol = 0.01_dp
    !! Convergence tolerance for coeffcients.

  ! Analogs of sparse matrices
  integer, public :: maxnMp    = 0
    !! Primitive analog for maxnh, the maximum number of non-zero values.
  integer, public :: maxnM_old = 0
    !! Same as above, used for a check in state_init.

  integer, public, pointer :: listMp(:)    => null()
    !! Column indices in the CSR matrix (local to MPI Node).
  integer, public, pointer :: listMptrp(:) => null()
    !! Index pointer to `listh` for each row in the CSR matrix, 0-based
    !! (local to MPI Node).
  integer, public, pointer :: numMp(:)     => null()
    !! Number of non-zero elements per row in the CSR matrix
    !! (local to MPI Node).

  type(Sparsity) , public :: prim_sparse_pattern
    !! Sparsity pattern for primitive basis.
  real(dp)       , public, pointer :: prim_S(:)          => null()
    !! Pointer to primitive overlap values.
  real(dp)       , public, pointer :: prim_Hvkb(:)       => null()
    !! Pointer to primitive KB-projector Hamiltonian values.
  real(dp)       , public, pointer :: prim_Hkin(:)       => null()
    !! Pointer to primitive kinetic Hamiltonian values.
  real(dp)       , public, pointer :: prim_H(:,:)        => null()
    !! Pointer to primitive Hamiltonian values.
  complex(dp)    , public, pointer :: prim_H_so_off(:,:) => null()
    !! Pointer to primitive off-site Hamiltonian values.
  real(dp)       , public, pointer :: prim_H_so_on(:,:)  => null()
    !! Pointer to primitive on-site Hamiltonian values.
  type(dSpData1D), public :: prim_S_1D
    !! Primitive overlap matrix.
  type(dSpData1D), public :: prim_Hvkb_1D
    !! Primitive KB-projector terms.
  type(dSpData1D), public :: prim_Hkin_1D
    !! Primitive kinetic energy terms.
  type(dSpData2D), public :: prim_H_2D
    !! Full Hamiltonian in the primitive space.
  type(zSpData2D), public :: prim_H_so_off_2D
    !! Spin-orbit off-site Hamiltonian in the primitive space.
  type(dSpData2D), public :: prim_H_so_on_2D
    !! Spin-orbit on-site Hamiltonian in the primitive space.

  private
  integer :: cont_optimization_iter = 0
    !! Indicates the current optimisation step.
  logical :: use_bigger_superc = .false.
    !! Indicates whether we should use a slightly bigger supercell.

contains
function doing_contractions( ) result( doWeDoIt )
  !! Wrapper, works as a interface for contract_basis_c.
  use contract_basis_c, only : doingc => doing_contractions
  implicit none
  logical :: doWeDoIt
  doWeDoIt = doingc()
end function doing_contractions

function do_increase_nsc() result( do_increase )
  !! Indicates whether we should increase supercell size. Basically
  !! an interface for use_bigger_superc.
  implicit none
  logical :: do_increase

  do_increase = use_bigger_superc
end function do_increase_nsc

! The meat of this module is here.
function cont_coef( i_at, i_orb, i_pr ) result( thecoef )
  !! Returns a contraction coefficient for a given supercell atom.
  use atomlist        , only : indxua
  use contract_basis_c, only : cont_coef_c
  implicit none
  integer, intent(in) :: i_at
    !! Atom index.
  integer, intent(in) :: i_orb
    !! Contracted orbital index.
  integer, intent(in) :: i_pr
    !! Primitive orbital index.
  real(dp)            :: thecoef
  integer :: iua

  iua = indxua( i_at )
  if ( iua == 0 ) iua = i_at
  thecoef = cont_coef_c( iua, i_orb, i_pr )
end function cont_coef

subroutine set_coef( i_at, i_orb, i_pr, thecoef )
  !! Sets the value of a contraction coefficient for a given supercell atom.
  use atomlist        , only : indxua
  use contract_basis_c, only : set_coef_c
  implicit none
  integer , intent(in) :: i_at
    !! Atom index.
  integer , intent(in) :: i_orb
    !! Contracted orbital index.
  integer , intent(in) :: i_pr
    !! Primitive orbital index.
  real(dp), intent(in) :: thecoef
    !! Value for the contraction coefficient.
  integer :: iua

  iua = indxua( i_at )
  if ( iua == 0 ) iua = i_at
  call set_coef_c( iua, i_orb, i_pr, thecoef )
end subroutine set_coef

subroutine add_coef( i_at, i_orb, i_pr, thecoef )
  !! Adds a value to a contraction coefficient for a given supercell atom.
  use atomlist        , only : indxua
  use contract_basis_c, only : add_coef_c
  implicit none
  integer , intent(in) :: i_at
    !! Atom index.
  integer , intent(in) :: i_orb
    !! Contracted orbital index.
  integer , intent(in) :: i_pr
    !! Primitive orbital index.
  real(dp), intent(in) :: thecoef
    !! Value to add to the contraction coefficient.
  integer :: iua

  iua = indxua( i_at )
  if ( iua == 0 ) iua = i_at
  call add_coef_c( iua, i_orb, i_pr, thecoef )
end subroutine add_coef

function cont_deriv( i_at, i_orb, i_pr ) result( thederiv )
  !! Returns a dEda term for a given supercell atom.
  use atomlist        , only : indxua
  use contract_basis_c, only : cont_deriv_c
  implicit none
  integer, intent(in) :: i_at
    !! Atom index.
  integer, intent(in) :: i_orb
    !! Contracted orbital index.
  integer, intent(in) :: i_pr
    !! Primitive orbital index.
  real(dp)            :: thederiv
  integer :: iua

  iua = indxua( i_at )
  if ( iua == 0 ) iua = i_at
  thederiv = cont_deriv_c( iua, i_orb, i_pr )
end function cont_deriv

subroutine set_deriv( i_at, i_orb, i_pr, thederiv )
  !! Sets the value of a dEda term for a given supercell atom.
  use atomlist        , only : indxua
  use contract_basis_c, only : set_deriv_c
  implicit none
  integer , intent(in) :: i_at
    !! Atom index.
  integer , intent(in) :: i_orb
    !! Contracted orbital index.
  integer , intent(in) :: i_pr
    !! Primitive orbital index.
  real(dp), intent(in) :: thederiv
    !! Value to set for the chosen dEda.
  integer :: iua

  iua = indxua( i_at )
  if ( iua == 0 ) iua = i_at
  call set_deriv_c( iua, i_orb, i_pr, thederiv )
end subroutine set_deriv

subroutine add_deriv( i_at, i_orb, i_pr, thederiv )
  !! Adds a value to a dEda term for a given supercell atom.
  use atomlist        , only : indxua
  use contract_basis_c, only : add_deriv_c
  implicit none
  integer , intent(in) :: i_at
    !! Atom index.
  integer , intent(in) :: i_orb
    !! Contracted orbital index.
  integer , intent(in) :: i_pr
    !! Primitive orbital index.
  real(dp), intent(in) :: thederiv
    !! Value to add to the chosen dEda.
  integer :: iua

  iua = indxua( i_at )
  if ( iua == 0 ) iua = i_at
  call add_deriv_c( iua, i_orb, i_pr, thederiv )
end subroutine add_deriv

subroutine rms_derivs( total_rms, max_der, max_atom_idx )
  !! Gets the total RMS of Energy derivatives with
  !! respect to coefficients. Useful for convergence checks.
  !! This wrapper is needed because of contract_fixed.
  use contract_basis_c, only : rms_derivs_c
  use contract_fixed  , only : is_atom_fixed, is_any_fixed
  use precision       , only : dp
  implicit none
  real(dp), intent(out) :: total_rms
    !! The dEda RMS value.
  real(dp), intent(out) :: max_der
    !! Maximum absolute value among all |dEda|.
  integer , intent(out) :: max_atom_idx(3)
    !! Atom, contracted orbital and primitive indices for the maximum
    !! dEda value.

  if ( is_any_fixed() ) then
    call rms_derivs_c( total_rms, max_der, max_atom_idx, is_atom_fixed )
  else
    call rms_derivs_c( total_rms, max_der, max_atom_idx )
  endif
end subroutine rms_derivs

subroutine set_contracted_supercell( )
  !! Sets up option for bigger supercell when using contracted basis.
  use fdf, only : fdf_get
  implicit none

  use_bigger_superc = fdf_get( 'Basis.Contraction.BigSuperCell', &
                               use_bigger_superc )

end subroutine set_contracted_supercell

subroutine set_coef_tolerance()
  !! Sets the convergence threshold for contraction coefficients.
  use fdf      , only : fdf_get
  use precision, only : dp
  implicit none
  coef_tol = fdf_get( 'Basis.Contraction.Tol', coef_tol )
end subroutine set_coef_tolerance

subroutine destroy_contractions()
  !! Deallocates primitive related arrays.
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
  !! Gets the "linear" index for a given contraction coefficient, i.e.
  !! if the contraction structure was a single array, gets the 1D index
  !! which corresponds to the tuple (atom, orbital, primitive).
  use atomlist        , only : indxua
  use contract_basis_c, only : get_cont_linear_idx_c
  implicit none
  integer , intent(in) :: i_at
    !! Atom index in supercell.
  integer , intent(in) :: i_orb
    !! Contracted orbital index.
  integer , intent(in) :: i_pr
    !! Primitive orbital index.
  integer :: iua, idx

  iua = indxua( i_at )
  if ( iua == 0 ) iua = i_at
  idx = get_cont_linear_idx_c( iua, i_orb, i_pr )
end function cont_linear_idx

subroutine set_contract_iter_count( iter_count )
  !! Stores the current coefficient contraction optimization step.
  implicit none
  integer, intent(in) :: iter_count
    !! Current step value.
  cont_optimization_iter = iter_count
end subroutine set_contract_iter_count

function in_contraction_loops( ) result( weAre )
  !! Returns true if we are within the contraction coefficient optimization
  !! loop.
  implicit none
  logical :: weAre

  weAre = .false.
  if ( cont_optimization_iter > 0 ) weAre = .true.
end function in_contraction_loops

function contraction_needs_this( ) result( weNeed )
  !! Indicates whether the contraction coefficient optimization
  !! needs something performed in the first step.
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
  !! Applies the contraction to all basis sets of a given atom.
  !!
  !! This is done separately form allphi for two reasons:
  !!   1) you may want to get all primitives separately.
  !!   2) We do not need to modify all_phi calls in order
  !!      to include the atom index.
  !!   3) Modifying all_phi would imply mutual dependence between
  !!      this module and atmfuncs.
  !!
  !! This subroutine REPLACES the input phi/ phi gradients.
  !! It is assumed that the input arrays contain all of the
  !! primitive Phi values for a given atom, here we just apply
  !! the contraction over a SINGLE ATOM.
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
  integer , intent(in)    :: iatom
    !! The atom's index.
  integer , intent(in)    :: ispec
    !! The atom's species index (isa).
  integer , intent(inout) :: nphi
    !! Total number of functions. Primitives on input, contracted
    !! orbitals on output.
  real(dp), intent(inout) :: phi(:)
    !! Function values. Primitives on input, contracted
    !! orbitals on output.
  real(dp), intent(inout), optional :: grphi(:,:)
    !! Gradient values. Primitives on input, contracted
    !! orbitals on output.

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
  !! This establishes the rcut value for a given orbital
  !! as the maximum rcut of its primitives.
  ! Inputs: atom species
  ! Outputs: maximum rcut for a given orbital.
  use atmfuncs, only: rcut, noprims
  implicit none
  integer, intent(in) :: i_spec
    !! Atom species index (isa).

  integer  :: iprim
  real(dp) :: the_rcut

  the_rcut = 0._dp
  do iprim = 1, noprims(i_spec)
    the_rcut = max(the_rcut, rcut(i_spec, iprim))
  enddo
end function rcut_contracted

function atmpopfio_contracted( i_spec, i_orb ) result( thePop )
  !! This assigns the contracted atomic population needed
  !! for the atomic density matrix. This does not matter much
  !! since it's only used in the first DM building.
  use atmfuncs, only: atmpopfio, noprims, nofis
  implicit none

  integer, intent(in) :: i_spec
    !! Atom species index (isa).
  integer, intent(in) :: i_orb
    !! Atom's contracted orbital index within the atom.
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

subroutine phiatm_contracted( i_spec, i_orb, i_atom, r, phi, grphi )
  !! Calculates the contracted function phiatm.
  use atmfuncs, only: phiatm, noprims
  implicit none
  integer , intent(in)  :: i_spec
    !! Atom's species index (isa).
  integer , intent(in)  :: i_orb
    !! Contracted orbital's index within the atom.
  integer , intent(in)  :: i_atom
    !! Atom's unitcell index.
  real(dp), intent(in)  :: r(3)
    !! Current position.
  real(dp), intent(out) :: phi
    !! Function value on point.
  real(dp), intent(out) :: grphi(3)
    !! Gradient value on point.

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

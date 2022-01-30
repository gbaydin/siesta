!
! Copyright (C) 1996-2021	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module contract_basis_c
  !!   This module contains only the core part of the contraction
  !! scheme, mainly the contraction coefficient structures and the
  !! routines and functions needed to interect with it. For more
  !! details go to the contract_basis module.
  !!
  !!   The structure itself is accessed via the following indexes:
  !!
  !!     * the index of the atom in the unit cell.
  !!     * the index of the contracted orbital within the atom (1:n)
  !!     * the index of the primitive within the atom (1:m)
  !!
  !!   Those three indices define a single contraction coefficient
  !! a_miq, with m an atom, i a contracted orbital and q a primitive.
  !!
  !! The only input variable included in this module is:
  !!  * Basis.Contraction (F): When set to true, starts using the
  !!                           adaptative contraction scheme.
  use precision, only : dp

  implicit none
  ! This module's subroutines and functions
  public :: contract_atoms          ! For a given atom, sets the
                                    ! number of contracted orbitals.
  public :: setup_contractions      ! Sets up arrays.
  public :: destroy_contractions_c  ! Destroys the contraction structures.
  public :: doing_contractions      ! Checks if we are using contractions.
  public :: get_total_coefs         ! Returns the total number of
                                    ! contraction coefficients.
  public :: contractions_on         ! Turns on contractions.
  public :: contractions_off        ! Turns off contractions.
  public :: num_cont_orbs           ! Returns the number of contracted
                                    ! orbitals for a given species.
  public :: cont_coef_c             ! Returns a contraction coefficient.
  public :: cont_deriv_c            ! Returns a single dEda value.
  public :: set_coef_c              ! Sets a contraction coefficient.
  public :: set_deriv_c             ! Sets a single dEda value.
  public :: add_coef_c              ! Adds a value to a contraction coefficient
  public :: add_deriv_c             ! Adds a value to a single dEda value.
  public :: get_cont_linear_idx_c   ! Gets the "linear index" of a contraction
                                    ! coefficient, i.e. the index it would had
                                    ! if the contraction coefficient structure
                                    ! were a linear array.
  public :: cpy_coefs_to_array      ! Copies all coefficients to an array.
  public :: cpy_deriv_to_array      ! Copies all dEda values to an array.
  public :: set_coefs_by_array      ! Copies data from an array to the
                                    ! contraction coefficients.
  public :: bcast_derivs            ! Broadcasts all dEda values between nodes.
  public :: normalize_contraction   ! Normalizes the contractions of a given
                                    ! contracted orbital.
  public :: rms_derivs_c            ! Gets the RMS and maximum absolute value
                                    ! between all of the dEda terms.
  public :: set_primitives_coefficients ! Sets to 1 the (i,i) coefficients for
                                        ! non-contracted atom species.

  private

  logical :: do_contraction   = .false.
    !! Indicates whether we are using a contraction scheme.
  logical :: arrays_allocated = .false.
    !! Set to true if arrays are already allocated.
  logical, pointer :: is_primitive(:)
    !! Stores which species are kept in the primitive form.
  integer, pointer :: ncont_spec(:)
    !! Number of contracted orbitals for a given species.

  type :: contraction_coefficient
    !! Custom "contraction coefficient" structure.
    real(dp) :: a     = 0.0_dp
      !! Value of the coefficient
    real(dp) :: dEda  = 0.0_dp
      !! Value of the energy derivative with respect to that coefficient.
  end type contraction_coefficient

  type :: atom_contraction_base
    !! The contraction coefficients are two-dimensional: (j_orbital, k_primitive)
    type(contraction_coefficient), allocatable :: coeffs(:,:)
      !! Coefficient and dEda values.
  end type atom_contraction_base


  integer :: total_coefficients = 0
    !! Total orbital-primitives relations.
  type(atom_contraction_base), allocatable :: atom_contractions(:)
    !! A list of contractions for each atom.


contains
!---------------------------------------------------------------!
! Getters and Setters                                           !
!                                                               !
!   These functions and subroutines just set or retrieve values !
!   from the module's variables.                                !
!---------------------------------------------------------------!
function doing_contractions() result( doWeDoIt )
  !! Returns whether we are using an orbital contraction scheme.
  implicit none
  logical :: doWeDoIt
  doWeDoIt = do_contraction
end function doing_contractions

subroutine set_do_contraction( doWeDoIt )
  !! Sets a variable to indicate whether we are using an orbital
  !! contraction scheme.
  implicit none
  logical, intent(in) :: doWeDoIt
    !! Indicates if we are doing it (true) or not (false).
  do_contraction = doWeDoIt
end subroutine set_do_contraction

function cont_coef_c( i_at, i_orb, i_pr ) result( thecoef )
  !! Returns a contraction coefficient for a given unit cell atom.
  implicit none
  integer, intent(in) :: i_at
    !! Atom index.
  integer, intent(in) :: i_orb
    !! Contracted orbital index.
  integer, intent(in) :: i_pr
    !! Primitive orbital index.
  real(dp)            :: thecoef

  thecoef = atom_contractions(i_at)%coeffs(i_orb,i_pr)%a
end function cont_coef_c

subroutine set_coef_c( i_at, i_orb, i_pr, thecoef )
  !! Sets the value of a contraction coefficient for a given unit cell atom.
  implicit none
  integer , intent(in) :: i_at
    !! Atom index.
  integer , intent(in) :: i_orb
    !! Contracted orbital index.
  integer , intent(in) :: i_pr
    !! Primitive orbital index.
  real(dp), intent(in) :: thecoef
    !! Value for the contraction coefficient.

  atom_contractions(i_at)%coeffs(i_orb,i_pr)%a = thecoef
end subroutine set_coef_c

subroutine add_coef_c( i_at, i_orb, i_pr, thecoef )
  !! Adds a value to a contraction coefficient for a given unit cell atom.
  implicit none
  integer , intent(in) :: i_at
    !! Atom index.
  integer , intent(in) :: i_orb
    !! Contracted orbital index.
  integer , intent(in) :: i_pr
    !! Primitive orbital index.
  real(dp), intent(in) :: thecoef
    !! Value to add to the contraction coefficient.

  atom_contractions(i_at)%coeffs(i_orb,i_pr)%a = &
      atom_contractions(i_at)%coeffs(i_orb,i_pr)%a + thecoef
end subroutine add_coef_c

function cont_deriv_c( i_at, i_orb, i_pr ) result( thederiv )
  !! Returns a dEda term for a given unit cell atom.
  implicit none
  integer, intent(in) :: i_at
    !! Atom index.
  integer, intent(in) :: i_orb
    !! Contracted orbital index.
  integer, intent(in) :: i_pr
    !! Primitive orbital index.
  real(dp)            :: thederiv

  thederiv = atom_contractions(i_at)%coeffs(i_orb,i_pr)%dEda
end function cont_deriv_c

subroutine set_deriv_c( i_at, i_orb, i_pr, thederiv )
  !! Sets the value of a dEda term for a given unit cell atom.
  implicit none
  integer , intent(in) :: i_at
    !! Atom index.
  integer , intent(in) :: i_orb
    !! Contracted orbital index.
  integer , intent(in) :: i_pr
    !! Primitive orbital index.
  real(dp), intent(in) :: thederiv
    !! Value to set for the chosen dEda.

  atom_contractions(i_at)%coeffs(i_orb,i_pr)%dEda = thederiv
end subroutine set_deriv_c

subroutine add_deriv_c( i_at, i_orb, i_pr, thederiv )
  !! Adds a value to a dEda term for a given unit cell atom.
  implicit none
  integer , intent(in) :: i_at
    !! Atom index.
  integer , intent(in) :: i_orb
    !! Contracted orbital index.
  integer , intent(in) :: i_pr
    !! Primitive orbital index.
  real(dp), intent(in) :: thederiv
    !! Value to add to the chosen dEda.

  atom_contractions(i_at)%coeffs(i_orb,i_pr)%dEda = &
       atom_contractions(i_at)%coeffs(i_orb,i_pr)%dEda + thederiv
end subroutine add_deriv_c

subroutine set_total_coefs( the_number )
  !! Set the total number of contraction coefficients.
  implicit none
  integer, intent(in) :: the_number
    !! Total number of contraction coefficients.
  total_coefficients = the_number
end subroutine set_total_coefs

function get_total_coefs( ) result( the_number )
  !! Get the total number of contraction coefficients.
  implicit none
  integer :: the_number
  the_number = total_coefficients
end function get_total_coefs

subroutine contractions_on( )
  !! Enables the contraction scheme.
  use atm_types, only: species, nspecies
  implicit none
  integer :: ispec

  do_contraction = .true.
  do ispec = 1, nspecies
    species(ispec)%contracted = .true.
  enddo
end subroutine contractions_on

subroutine contractions_off( )
  !! Disables the contraction scheme.
  use atm_types, only: species, nspecies
  implicit none
  integer :: ispec

  do_contraction = .false.
  do ispec = 1, nspecies
    species(ispec)%contracted = .false.
  enddo
end subroutine contractions_off

!---------------------------------------------------------------!
! Bureaucracy subroutines                                       !
!                                                               !
!   These deal with variable setup, utility functions and the   !
!   like. Most of them require information from the atm_types   !
!   or atmfuncs modules.                                        !
!---------------------------------------------------------------!
subroutine contract_atoms( )
  !! Contracts atoms
  use alloc    , only: re_alloc, de_alloc
  use atm_types, only: species, nspecies
  use fdf      , only: fdf_get, fdf_islist, fdf_list, fdf_block, fdf_bline, &
                       fdf_bmatch, fdf_bintegers, block_fdf, parsed_line
  implicit none

  integer          :: nlist, ispec
  integer, pointer :: primlist(:)

  type(block_fdf)            :: bfdf
  type(parsed_line), pointer :: pline

  if ( arrays_allocated ) return

  call set_do_contraction( fdf_get('Basis.Contraction',.false.) )
  if (.not. doing_contractions()) return

  nullify( is_primitive )
  call re_alloc( is_primitive, 1, nspecies, 'is_primitive', &
                  'contract_atoms' )
  is_primitive(:) = .false.

  if ( fdf_islist('Basis.Contraction.KeepPrimitive') ) then
    nlist = -1
    call fdf_list( 'Basis.Contraction.KeepPrimitive', nlist, primlist )

    if ( nlist > 0 ) then
      nullify( primlist )
      call re_alloc( primlist, 1, nlist, 'primlist', 'contract_atoms' )
      call fdf_list( 'Basis.Contraction.KeepPrimitive', nlist, primlist )

      do ispec = 1, nlist
        if ( primlist(ispec) > nspecies ) &
          call die("ERROR: Basis.Contraction.KeepPrimitive has a species "&
                  &"index number higher than the total number of species.")
        is_primitive( primlist(ispec) ) = .true.
      enddo

      call de_alloc( primlist, 'primlist', 'contract_atoms' )
    endif
  endif

  nullify( ncont_spec )
  call re_alloc( ncont_spec, 1, nspecies, 'ncont_spec', &
                 'contract_atoms' )
  do ispec = 1, nspecies
    ncont_spec(ispec) = num_orbs(species(ispec)%z)
  enddo

  ! Finds block for custom number of contracted orbital for each species.
  if ( fdf_block('Basis.Contraction.TotalOrbs', bfdf) ) then
    do while( fdf_bline(bfdf,pline) )
      if ( .not. fdf_bmatch(pline,'ii') ) cycle

      ispec = fdf_bintegers(pline,1)

      if ( ispec > nspecies ) &
        call die("ERROR: contract_atoms. Species index larger than number"//&
                 " of species in block Basis.Contraction.TotalOrbs.")
      ncont_spec(ispec) = fdf_bintegers(pline,2)
    enddo
  endif

  do ispec = 1, nspecies
    ! Here we avoid having more contractions than primitives, which
    ! wouldn't make any sense.
    if ( ncont_spec(ispec) > species(ispec)%norbs ) &
      ncont_spec(ispec) = species(ispec)%norbs

    if ( species(ispec)%norbs == ncont_spec(ispec) ) &
      is_primitive(ispec) = .true.

    if ( is_primitive(ispec) ) then
      ncont_spec(ispec)          = species(ispec)%norbs
      species(ispec)%contracted  = .false.
    else
      species(ispec)%contracted  = .true.
    endif
    species(ispec)%n_cont_orbs = ncont_spec(ispec)
  enddo
end subroutine contract_atoms

function num_orbs( atom_z ) result( n_cont_orbs )
  !! Indicates the number of (contracted) orbitals for a given atom.
  !! This value is somewhat arbitrary for now, chosen so that we
  !! have at least some excited state participation in the SCF.
  implicit none
  integer, intent(in)  :: atom_z
    !! Atomic number.
  integer :: n_cont_orbs

  n_cont_orbs = 0
  select case(atom_z)
  case ( 1, 2 )
    ! H-He, valence (s) + 1
    n_cont_orbs = 1
  case ( 3, 4, 11, 12, 19, 20, 37, 38, 55, 56, 87, 88 )
    ! s block metals, valence (s)
    n_cont_orbs = 1
  case ( 5:10, 13:18, 31:36, 49:54, 81:86, 113:118 )
    ! p block, valence (s+p) with polarization (d).
    n_cont_orbs = 9
  case ( 21:30, 39:48, 71:80, 103:112 )
    ! transition metals, valence (s+d) with polarization (p).
    n_cont_orbs = 9
  case ( 57:70, 89:102 )
    ! f-block, valence (s+d+f)
    n_cont_orbs = 13
  end select
end function num_orbs

function num_cont_orbs( ispec ) result( n_cont_orbs )
  implicit none
  integer, intent(in)  :: ispec
    !! Atomic number.
  integer :: n_cont_orbs

  n_cont_orbs = ncont_spec(ispec)
end function num_cont_orbs

subroutine setup_contractions( atm_species, n_atoms )
  !! Allocates the contractions array according to the atomic species
  !! present. All nodes allocate this array in full for now, although
  !! that should be changed for better memory management.
  !! This is called when setting up atom lists.
  use atmfuncs, only: nofis, noprims, izofis
  use fdf     , only: fdf_get

  implicit none
  integer, intent(in) :: atm_species(:)
    !! Array containing all atom species present.
  integer, intent(in) :: n_atoms
    !! Total number of atoms in unit cell.

  integer :: iatom, ispec, tot_conts


  if ( arrays_allocated ) return
  if (.not. doing_contractions()) return

  allocate(atom_contractions(n_atoms))

  tot_conts = 0
  do iatom = 1, n_atoms
    ispec = atm_species(iatom)
    allocate( atom_contractions(iatom)%coeffs(nofis(ispec), noprims(ispec)) )
    tot_conts = tot_conts + nofis(ispec) * noprims(ispec)
  enddo
  call set_total_coefs(tot_conts)

  arrays_allocated = .true.
end subroutine setup_contractions

subroutine set_primitives_coefficients( isa )
  !! If we have ANY atom species that is kept as primitive
  !! this sets all of the coefficients (i,i) to unity and the
  !! rest to zero.
  implicit none
  integer, intent(in) :: isa(*)
    !! Atom species index.
  integer :: iatom, iprim, iorb

  if ( .not. do_contraction ) return

  do iatom = 1, size(atom_contractions,1)
    if ( is_primitive( isa(iatom) ) ) then
      do iorb  = 1, size(atom_contractions(iatom)%coeffs,1)
        do iprim = 1, size(atom_contractions(iatom)%coeffs,2)
          call set_coef_c(iatom, iorb, iprim, 0.0_dp)
        enddo

        call set_coef_c(iatom, iorb, iorb, 1.0_dp)
      enddo
    endif
  enddo
end subroutine set_primitives_coefficients

subroutine destroy_contractions_c( )
  use alloc, only: de_alloc
  !! Deallocates the contraction coefficients and related structures.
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
  arrays_allocated = .false.

  if ( associated(is_primitive) ) &
    call de_alloc( is_primitive, 'is_primitive', 'destroy_contractions_c' )
  if ( associated(ncont_spec) ) &
    call de_alloc( ncont_spec  , 'ncont_spec'  , 'destroy_contractions_c' )
end subroutine destroy_contractions_c

subroutine normalize_contraction( i_atom, i_spec, i_orb, n_term )
  !! Multiplies all of the contraction coefficients involved in a given orbital
  !! using a (presumably) normalization value. This is called when coefficient
  !! normalization is required.
  use atmfuncs, only: noprims
  implicit none
  integer , intent(in)  :: i_spec
    !! Atom's species index (isa).
  integer , intent(in)  :: i_orb
    !! Contracted orbital's index within the atom.
  integer , intent(in)  :: i_atom
    !! Atom's unitcell index.
  real(dp), intent(in) :: n_term
    !! Normalization value.

  integer  :: iprim
  real(dp) :: coef

  do iprim = 1, noprims(i_spec)
    coef = cont_coef_c(i_atom, i_orb, iprim) * n_term
    call set_coef_c(i_atom, i_orb, iprim, coef)
  enddo
end subroutine normalize_contraction

subroutine cpy_coefs_to_array( c_array )
  !! Copies contraction coefficients to a linear array.
  use precision, only: dp
  implicit none
  real(dp), intent(out) :: c_array(*)
    !! 1D array to store the contraction coefficients.

  integer :: iatom, iorb, iprim, iarray

  iarray = 1
  do iatom = 1, size(atom_contractions,1)
  do iorb  = 1, size(atom_contractions(iatom)%coeffs,1)
  do iprim = 1, size(atom_contractions(iatom)%coeffs,2)
    c_array(iarray) = cont_coef_c(iatom, iorb, iprim)
    iarray = iarray +1
  enddo
  enddo
  enddo
end subroutine cpy_coefs_to_array

subroutine cpy_deriv_to_array( c_array )
  !! Copies dEda terms to a linear array.
  use precision, only: dp
  implicit none
  real(dp), intent(out) :: c_array(*)
    !! 1D array to store the dEda terms.

  integer :: iatom, iorb, iprim, iarray

  iarray = 1
  do iatom = 1, size(atom_contractions,1)
  do iorb  = 1, size(atom_contractions(iatom)%coeffs,1)
  do iprim = 1, size(atom_contractions(iatom)%coeffs,2)
    c_array(iarray) = cont_deriv_c(iatom, iorb, iprim)
    iarray = iarray +1
  enddo
  enddo
  enddo
end subroutine cpy_deriv_to_array

subroutine set_coefs_by_array( c_array )
  use precision, only: dp
  implicit none
  real(dp), intent(in) :: c_array(*)
    !! 1D array containing the contraction coefficients.

  integer :: iatom, iorb, iprim, iarray

  iarray = 1
  do iatom = 1, size(atom_contractions,1)
  do iorb  = 1, size(atom_contractions(iatom)%coeffs,1)
  do iprim = 1, size(atom_contractions(iatom)%coeffs,2)
    call set_coef_c( iatom, iorb, iprim, c_array(iarray) )
    iarray = iarray +1
  enddo
  enddo
  enddo
end subroutine set_coefs_by_array

function get_cont_linear_idx_c( i_at, i_orb, i_pr ) result( idx )
  !! Gets the "linear" index for a given contraction coefficient, i.e.
  !! if the contraction structure was a single array, gets the 1D index
  !! which corresponds to the tuple (atom, orbital, primitive).
  implicit none
  integer , intent(in) :: i_at
    !! Atom index in unit cell.
  integer , intent(in) :: i_orb
    !! Contracted orbital index.
  integer , intent(in) :: i_pr
    !! Primitive orbital index.
  integer :: iatom, idx

  idx = 0
  if ( i_at == 1 ) then
    idx = ( i_orb - 1 ) * size(atom_contractions(1)%coeffs,2) + i_pr
  else
    do iatom = 1, i_at -1
      idx = idx + size(atom_contractions(iatom)%coeffs,1) * &
                  size(atom_contractions(iatom)%coeffs,2)
    enddo
    idx = idx + ( i_orb - 1 ) * size(atom_contractions(iatom)%coeffs,2) + i_pr
  endif
end function get_cont_linear_idx_c

subroutine bcast_derivs( )
  !! Usually each node calculates only the derivatives associated with
  !! their local orbitals. Here we communicate all values between nodes
  !! so that each node gets the full information.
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
    buffer(ibuf) = cont_deriv_c(iatom, iorb, iprim)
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
    call set_deriv_c(iatom, iorb, iprim, rcvbuffer(ibuf))
    ibuf = ibuf +1
  enddo
  enddo
  enddo

  call de_alloc(rcvbuffer, 'rcvbuffer', 'bcast_derivs')
#endif
end subroutine bcast_derivs

subroutine rms_derivs_c( total_rms, max_der, max_atom_idx, skip_atom )
  !! Gets the total RMS of Energy derivatives with
  !! respect to coefficients. Useful for convergence checks.
  !! We do not take into account atoms which have their contraction
  !! coefficients fixed.
  use precision, only: dp
  implicit none
  real(dp), intent(out) :: total_rms
    !! The dEda RMS value.
  real(dp), intent(out) :: max_der
    !! Maximum absolute value among all |dEda|.
  integer , intent(out) :: max_atom_idx(3)
    !! Atom, contracted orbital and primitive indices for the maximum
    !! dEda value.
  logical , intent(in), optional :: skip_atom(*)
    !! Array containing atoms with fixed contraction coefficients.
  integer  :: iatom, iorb, iprim
  real(dp) :: dummy

  max_der           = 0.0_dp
  total_rms         = 0.0_dp
  max_atom_idx(1:3) = 0

  if ( present(skip_atom) ) then
    do iatom = 1, size(atom_contractions,1)
      if ( skip_atom(iatom) ) cycle

      do iorb  = 1, size(atom_contractions(iatom)%coeffs,1)
      do iprim = 1, size(atom_contractions(iatom)%coeffs,2)
        dummy     = cont_deriv_c(iatom, iorb, iprim)
        total_rms = total_rms + dummy * dummy

        if ( abs(dummy) > max_der ) then
          max_der         = abs(dummy)
          max_atom_idx(1) = iatom
          max_atom_idx(2) = iorb
          max_atom_idx(3) = iprim
        endif
      enddo
      enddo
    enddo
  else
    do iatom = 1, size(atom_contractions,1)
    do iorb  = 1, size(atom_contractions(iatom)%coeffs,1)
    do iprim = 1, size(atom_contractions(iatom)%coeffs,2)
      dummy     = cont_deriv_c(iatom, iorb, iprim)
      total_rms = total_rms + dummy * dummy

      if ( abs(dummy) > max_der ) then
        max_der         = abs(dummy)
        max_atom_idx(1) = iatom
        max_atom_idx(2) = iorb
        max_atom_idx(3) = iprim
      endif
    enddo
    enddo
    enddo
  endif

  total_rms = sqrt( total_rms / get_total_coefs() )
end subroutine rms_derivs_c
end module contract_basis_c

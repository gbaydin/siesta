module atm_types
  use precision, only : dp

  ! Species_info: Consolidate all the pieces of information in one place
  type, public :: species_info
    character(len=2)                ::  symbol
    character(len=20)               ::  label
    integer                         ::  z          ! Atomic number
    real(dp)                        ::  mass
    real(dp)                        ::  zval       ! Valence charge
             integer                         ::  norbs=0
         real(dp), dimension(100)    ::  orb_pop
  endtype species_info

  integer, public             :: nspecies
  integer, public             :: npairs

  type(species_info), allocatable, public   ::  species(:)
end module atm_types

module atmfuncs
  implicit none
  private
  public :: floating, izofis, labelfis, massfis

contains
  function floating(is)
    logical floating
    integer, intent(in) :: is

    floating = izofis(is) < 0
  end function floating

  function izofis( is )
    use atm_types, only : species
    integer :: izofis         ! Atomic number
    integer, intent(in) :: is ! Species index

    izofis = species(is)%z
  end function izofis

  function massfis( is )
    use atm_types, only : species
    use precision, only : dp
    real(dp) :: massfis       ! Mass
    integer, intent(in) :: is ! Species index

    massfis=species(is)%mass
  end function massfis

  function labelfis ( is )
    use atm_types, only : species
    character(len=20)   :: labelfis ! Atomic label
    integer, intent(in) :: is       ! Species index

    labelfis= species(is)%label
  end function labelfis
end module atmfuncs



module atomlist
  !! This module is intended as a simplification of SIESTA's atomlist module.
  !! This reduces the amount of dependencies needed for the driver.
  use precision, only : dp

  implicit none

  real(dp), public :: zvaltot = 0.0_dp
    !! Total number of pseudoprotons (excluding those of ghost atoms).
  real(dp), public :: qtot    = 0.0_dp
    !! Total number of electrons.

  integer         , pointer, public :: iza(:)   => null()
    !! Atomic number of each atom.
  real(dp)        , pointer, public :: amass(:) => null()
    !! Atomic masses.
  character(len=2), pointer, public :: elem(:)  => null()
    !! Contains element names.

  integer, pointer, public :: iaorb

contains

  subroutine initatomlists()
    use alloc      , only : re_alloc, de_alloc
    use atm_types  , only : species
    use siesta_geom, only : na_u, na_s, isa, xa_last

    implicit none
    integer :: ia, is, io

    na_s = na_u ! We do not use a supercell within the QMMM driver.

    nullify( iza, amass, elem, xa_last )
    call re_alloc( iza    , 1, na_u, 'iza'  , 'atomlist' )
    call re_alloc( amass  , 1, na_u, 'amass', 'atomlist' )
    call re_alloc( elem   , 1, na_u, 'elem' , 'atomlist' )
    call re_alloc( xa_last, 1, 3, 1, na_u, 'xa_last' , 'atomlist' )

    zvaltot = 0.0_dp
    qtot    = 0.0_dp
    do ia = 1, na_u
      is = isa(ia)

      amass(ia) = species(is)%mass
      iza(ia)   = species(is)%z
      elem(ia)  = species(is)%symbol

      zvaltot = zvaltot + species(is)%zval
      do io = 1, species(is)%norbs
        qtot = qtot + species(is)%orb_pop(io)
      enddo
    enddo


  end subroutine initatomlists

  subroutine superx( ucell, nsc, na, maxna, xa, scell )
    implicit none
    real(dp), intent(in) :: ucell(3,3)
    integer , intent(in) :: nsc(3)
    integer , intent(in) :: na
    integer , intent(in) :: maxna

    real(dp), intent(inout) :: scell(3,3)
    real(dp), intent(inout) :: xa(3,na)
  end subroutine superx

end module atomlist

module m_ts_options
  ! Needed by writesubs
  logical, public :: calc_forces = .false.

  integer, public :: N_Elec = 0

  type :: electrode_t
    integer :: DM_update = 0
    integer :: idx_a     = 0
  contains
    procedure, pass :: device_atoms
  end type electrode_t

  type(electrode_t), allocatable, public :: Elecs(:)

contains

  elemental function device_atoms(this) result(na)
    class(electrode_t), intent(in) :: this
    integer :: na
    na = 0
  end function device_atoms

end module m_ts_options

module m_ts_method
  ! Needed by writesubs
  use m_region, only : tRgn
  type(tRgn), public :: r_aBuf
end module m_ts_method

module spin_subs_m
contains
  subroutine print_spin_options()
    !! DUMMY
  end subroutine print_spin_options
end module spin_subs_m

module m_mixing_scf
  implicit none

contains
  subroutine mixers_scf_init( dummy_nspin )
    integer, intent(in) :: dummy_nspin
  end subroutine mixers_scf_init

  subroutine mixers_scf_print( dummy_nspin )
    integer, intent(in) :: dummy_nspin
  end subroutine mixers_scf_print

  subroutine mixers_scf_print_block( )
    return
  end subroutine mixers_scf_print_block
end module m_mixing_scf

module siesta_master
  character(len=132), public :: input_file = ' '
end module siesta_master

module m_hartree_add
contains
  subroutine read_hartree_add( )
    return
  end subroutine read_hartree_add
end module m_hartree_add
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
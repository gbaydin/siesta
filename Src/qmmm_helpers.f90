module qmmm_helper
  public :: vec_norm
  public :: scalar_vec
  public :: get_lattice_type
  public :: get_pbc_vectors
  public :: ewald_coeff

contains

  function vec_norm( v1, vsize ) result( vnorm )
    !! Calculates the cartesian norm of a vector.
    use precision, only : dp
    implicit none
    integer , intent(in) :: vsize
      !! Vector sizes of v1 and v2.
    real(dp), intent(in) :: v1(vsize)
      !! The vector.

    real(dp) :: vnorm

    vnorm = sqrt( scalar_vec( v1, v1, vsize ) )
  end function vec_norm

  function scalar_vec( v1, v2, vsize ) result( scalar_t )
    !! Calculates the scalar product between two vectors of any dimension.
    use precision, only : dp
    implicit none
    integer , intent(in) :: vsize
      !! Vector sizes of v1 and v2.
    real(dp), intent(in) :: v1(vsize)
      !! The first vector.
    real(dp), intent(in) :: v2(vsize)
      !! The second vector.

    integer  :: iCrd
    real(dp) :: scalar_t

    scalar_t = 0.0_dp
    do iCrd = 1, vsize
      scalar_t = scalar_t + v1(iCrd) * v2(iCrd)
    enddo
  end function scalar_vec

  function get_lattice_type( cell ) result ( cell_t )
    !! Returns "D" if the lattice vectors lie along the X, Y and Z axis
    !! respectively, i.e. if the cell matrix is diagonal. Returns "G"
    !! otherwise
    use precision, only: dp

    implicit none
    real(dp), intent(in) :: cell(3,3)
      !! Cell vectors.
    character            :: cell_t
    integer              :: iCrd, jCrd

    cell_t = 'D'
    do iCrd = 1, 3
    do jCrd = 1, 3
      if ( iCrd /= jCrd ) then
        if ( abs(cell(iCrd,jCrd)) > 1e-14_dp ) cell_t = 'G'
      endif
    enddo
    enddo
  end function get_lattice_type

  subroutine get_pbc_vectors( cell, kcell, drij, nr )
    !! Gets the number of reciprocal cells scanned in
    !! each direction by a given drij vector.
    use precision, only: dp

    implicit none
    real(dp), intent(in)  :: cell(3,3)
      !! The direct cell vectors.
    real(dp), intent(in)  :: kcell(3,3)
      !! The reciprocal cell vectors.
    real(dp), intent(in)  :: drij(3)
      !! The input vector used for scanning.
    integer , intent(out) :: nr(3)
      !! The number of cells scanned by the input vector.

    character :: lattice_type

    lattice_type = get_lattice_type( cell )
    if ( lattice_type == 'D' ) then
      nr(1) = - ANINT( drij(1) / cell(1,1) )
      nr(2) = - ANINT( drij(2) / cell(2,2) )
      nr(3) = - ANINT( drij(3) / cell(3,3) )
    else
      ! Here it is assumed that kcell is matrix of the
      ! reciprocal vectors without 2*pi factor.
      nr(1) = - ANINT( drij(1) * kcell(1,1) + drij(2) * kcell(1,2) + &
                       drij(3) * kcell(1,3) )
      nr(2) = - ANINT( drij(1) * kcell(2,1) + drij(2) * kcell(2,2) + &
                       drij(3) * kcell(2,3) )
      nr(3) = - ANINT( drij(1) * kcell(3,1) + drij(2) * kcell(3,2) + &
                       drij(3) * kcell(3,3) )
    endif
  end subroutine get_pbc_vectors

  subroutine ewald_coeff( rcut_ew, ewald_alpha, kewald_cutoff )
    !! Computes Ewald's summation coefficients based on the cut-off radius
    !! passed in the fdf at the begining of the run.
    use precision, only: dp

    implicit none
    real(dp), intent(in)  :: rcut_ew
      !! Cut off radius for Ewald summations.
    real(dp), intent(out) :: ewald_alpha
      !! Ewald coefficient in the real space.
    real(dp), intent(out) :: kewald_cutoff
      !! Ewald coefficient in the reciprocal space.

    real(dp) :: pi, sfactor

    sfactor = 2.6_dp

    ewald_alpha = ( sfactor / rcut_ew ) **2

    pi = ACOS(-1.0_dp)
    kewald_cutoff = 2.0_dp * sfactor * sqrt( ewald_alpha )
  end subroutine ewald_coeff
end module qmmm_helper
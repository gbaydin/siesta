module functions
  !! This module contains several common geometry-related functions
  !! used by the program, namely distances, angles and dihedrals.
  use precision, only : dp

  implicit none
  public :: dist2_v2
  public :: angle_v2
  public :: scalar_v2
  public :: norm_v2
  public :: scalar_vec
  public :: vec_norm
  public :: vec_norm2
  public :: dihedral_v
  public :: dihedro_v2
  public :: dihedro2_v2
  public :: diheforce_v2
  public :: diheforce2_v2

  private
  real(dp), parameter :: TINY_VAL = 1.0e-14_dp
    !! Used when comparing a result to zero.

contains

  function dist2_v2( r1, r2 ) result( dv2 )
    !! Calculates the squared norm of a distance between two points.
    use precision, only : dp

    implicit none
    real(dp) :: r1(3)
      !! Point 1.
    real(dp) :: r2(3)
      !! Point 2.
    real(dp) :: dv2
    real(dp) :: dr(3)

    dr  = r1 - r2
    dv2 = scalar_v2( dr, dr )
  end function dist2_v2

  function angle_v2( dr12, dr32 ) result( angle_t )
    !! Calculates the angle between two vectors sharing a point.
    use precision, only : dp
    implicit none

    real(dp) :: dr12(3)
      !! Vector 1.
    real(dp) :: dr32(3)
      !! Vector 2.
    real(dp) :: angle_t, scalarp

    scalarp = dr12(1) * dr32(1) + dr12(2) * dr32(2) + dr12(3) * dr32(3)
    angle_t = norm_v2( dr12 ) * norm_v2( dr32 )

    angle_t = scalarp / angle_t
    if ( angle_t >  1.0_dp ) angle_t =  1.0_dp
    if ( angle_t < -1.0_dp ) angle_t = -1.0_dp

    angle_t = ACOS( angle_t ) * 180.0_dp / ACOS( -1.0_dp )
  end function angle_v2

  function scalar_v2( r1, r2 ) result( scalar_t )
    !! Calculates the scalar product between two vectors.
    use precision, only : dp
    implicit none

    real(dp), intent(in) :: r1(3)
      !! First vector.
    real(dp), intent(in) :: r2(3)
      !! Second vector.

    real(dp) :: scalar_t
    scalar_t = r1(1) * r2(1) + r1(2) * r2(2) + r1(3) * r2(3)
  end function scalar_v2

  function norm_v2( r1 ) result( scalar_t )
    !! Calculates the norm of a vector.
    use precision, only : dp
    implicit none

    real(dp), intent(in) :: r1(3)
      !! Vector to calculate the norm.

    real(dp) :: scalar_t
    scalar_t = sqrt( scalar_v2(r1, r1) )
  end function norm_v2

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

  function vec_norm2( v1, vsize ) result( vnorm )
    !! Calculates the squared cartesian norm of a vector.
    use precision, only : dp
    implicit none
    integer , intent(in) :: vsize
      !! Vector sizes of v1 and v2.
    real(dp), intent(in) :: v1(vsize)
      !! The vector.

    real(dp) :: vnorm

    vnorm = scalar_vec( v1, v1, vsize )
  end function vec_norm2

  function dihedral_v( r12, r32, r43, mvec_o, nvec_o, mxn_o, mnorm_o, &
                       nnorm_o ) result( dihe_t )
    !! Calculates the dihedral angle taking the three vectors between
    !! four points. Optionally, it may also return the rotors, their
    !! norms, and their absolute values.
    use precision, only : dp
    use sys      , only : die

    implicit none
    real(dp), intent(in)  :: r12(3)
      !! Distance vector between atoms 1 and 2.
    real(dp), intent(in)  :: r32(3)
      !! Distance vector between atoms 3 and 2.
    real(dp), intent(in)  :: r43(3)
      !! Distance vector between atoms 4 and 3.
    real(dp), optional, intent(out) :: mvec_o(3)
      !! M, rotor r12 x r32.
    real(dp), optional, intent(out) :: nvec_o(3)
      !! N, rotor r43 x r32.
    real(dp), optional, intent(out) :: mxn_o
      !! Scalar product between M and N.
    real(dp), optional, intent(out) :: mnorm_o
      !! Norm of M.
    real(dp), optional, intent(out) :: nnorm_o
      !! Norm of N.
    real(dp) :: dihe_t
    real(dp) :: cos_dihe, mvec(3), nvec(3), mxn, mnorm, nnorm

    mvec(1) = r12(2) * r32(3) - r12(3) * r32(2)
    mvec(2) = r12(3) * r32(1) - r12(1) * r32(3)
    mvec(3) = r12(1) * r32(2) - r12(2) * r32(1)

    nvec(1) = r32(3) * r43(2) - r32(2) * r43(3)
    nvec(2) = r32(1) * r43(3) - r32(3) * r43(1)
    nvec(3) = r32(2) * r43(1) - r32(1) * r43(2)

    mxn   = scalar_v2( mvec, nvec )
    mnorm = norm_v2( mvec )
    nnorm = norm_v2( nvec )

    cos_dihe = mxn / ( mnorm * nnorm )
    if ( abs( cos_dihe ) > 1.00001_dp ) &
      call die( 'dihedral_energy: abs(cos_dihe) > 1.00001' )

    if ( cos_dihe >  1.0_dp ) cos_dihe =  1.0_dp
    if ( cos_dihe < -1.0_dp ) cos_dihe = -1.0_dp

    dihe_t = acos( cos_dihe ) * 180.0_dp / acos( -1.0_dp )

    if ( present( mvec_o  ) ) mvec_o  = mvec
    if ( present( nvec_o  ) ) nvec_o  = nvec
    if ( present( mxn_o   ) ) mxn_o   = mxn
    if ( present( mnorm_o ) ) mnorm_o = mnorm
    if ( present( nnorm_o ) ) nnorm_o = nnorm
  end function dihedral_v

  function dihedro_v2( r1, r2, r3, r4, cell, kcell, latt_type ) result( dihe_t )
    !! Calculates the dihedral angle given by four points, taking into
    !! account periodic boundary conditions.
    use precision, only : dp

    implicit none
    real(dp)        , intent(in) :: r1(3)
      !! XYZ coordinates for the first point.
    real(dp)        , intent(in) :: r2(3)
      !! XYZ coordinates for the second point.
    real(dp)        , intent(in) :: r3(3)
      !! XYZ coordinates for the third point.
    real(dp)        , intent(in) :: r4(3)
      !! XYZ coordinates for the fourth point.
    real(dp)        , intent(in) :: cell(3,3)
      !! Periodic cell vectors.
    real(dp)        , intent(in) :: kcell(3,3)
      !! Periodic cell vectors in the reciprocal space, without 2PI.
    character(len=1), intent(in) :: latt_type
      !! Type of lattice used.

    real(dp) :: dihe_t
    real(dp) :: rm, rn, nx, ny, nz, mx, my, mz

    dihe_t = 0.0_dp

    ! The following routine returns the dihedral among other variables.
    ! The results of n*, and m* are not relevant here.
    call dihevars_v2( r1, r2, r3, r4, mx, my, mz, rm, nx, ny, nz, &
                      rn, dihe_t, cell, kcell, latt_type )

  end function dihedro_v2

  function dihedro2_v2( r1, r2, r3, r4, cell, kcell, latt_type ) &
           result( dihe_t )
    !! Calculates the dihedral angle given by four points, taking into
    !! account periodic boundary conditions and additional corrections.
    use precision, only : dp
    use qmmm_pbc , only : pbc_displ_vector

    implicit none
    real(dp)        , intent(in) :: r1(3)
      !! XYZ coordinates for the first point.
    real(dp)        , intent(in) :: r2(3)
      !! XYZ coordinates for the second point.
    real(dp)        , intent(in) :: r3(3)
      !! XYZ coordinates for the third point.
    real(dp)        , intent(in) :: r4(3)
      !! XYZ coordinates for the fourth point.
    real(dp)        , intent(in) :: cell(3,3)
      !! Periodic cell vectors.
    real(dp)        , intent(in) :: kcell(3,3)
      !! Periodic cell vectors in the reciprocal space, without 2PI.
    character(len=1), intent(in) :: latt_type
      !! Type of lattice used.

    real(dp) :: dihe_t
    real(dp) :: rm, rn, nx, ny, nz, mx, my, mz, l1, l2, &
                r12(3), r31(3), plane(3)

    dihe_t = 0.0_dp

    ! The following routine returns the dihedral among other variables.
    ! The results of n*, and m* are not relevant here.
    call dihevars_v2( r1, r2, r3, r4, mx, my, mz, rm, nx, ny, nz, &
                      rn, dihe_t, cell, kcell, latt_type )

    ! Which cuadrant are we in?
    r12(:) = r1(:) - r2(:)
    call pbc_displ_vector( latt_type, cell, kcell, r12 )

    r31(:) = r3(:) - r1(:)
    call pbc_displ_vector( latt_type, cell, kcell, r31 )

    plane(1) = r12(3) * r31(2) - r12(2) * r31(3)
    plane(2) = r12(1) * r31(3) - r12(3) * r31(1)
    plane(3) = r12(2) * r31(1) - r12(1) * r31(2)

    ! Distance(l) from atom4 to the ABCD = 0 plane
    l1 = plane(1) * r4(1) + plane(2) * r4(2) + plane(3) * r4(3) &
       - plane(1) * r1(1) - plane(2) * r1(2) - plane(3) * r1(3)
    l2 = sqrt( plane(1) * plane(1) + plane(2) * plane(2) &
             + plane(3) * plane(3) )

    if ( ( l1 / l2 ) < 0.0_dp ) dihe_t = 360.0_dp - dihe_t
  end function dihedro2_v2

  subroutine diheforce_v2( nac, ramber, i1, i2, i3, i4, atom, kd, eqd, per, &
                           mult, fce, cell, kcell, lattice_type )
    !! Calculates the force over a dihedral angle using the AMBER force field.
    use precision, only : dp
    use qmmm_pbc , only : pbc_displ_vector

    implicit none
    integer         , intent(in)  :: nac
      !! Number of atoms.
    real(dp)        , intent(in)  :: ramber(3,nac)
      !! Atomic positions.
    integer         , intent(in)  :: i1
      !! Index of atom n°1 conforming the dihedral.
    integer         , intent(in)  :: i2
      !! Index of atom n°2 conforming the dihedral.
    integer         , intent(in)  :: i3
      !! Index of atom n°3 conforming the dihedral.
    integer         , intent(in)  :: i4
      !! Index of atom n°4 conforming the dihedral.
    integer         , intent(in)  :: atom
      !! Atom of the dihedral we are interested in for the derivative.
      !! Goes from 1 to 4.
    real(dp)        , intent(in)  :: kd
      !! Equilibrium constant of current dihedral.
    real(dp)        , intent(in)  :: eqd
      !! Equilibrium value (d0) of the dihedral.
    real(dp)        , intent(in)  :: per
      !! Periodicity of the dihedral.
    integer         , intent(in)  :: mult
      !! Multiplicity (i.e. number of periods in 360°) of current dihedral.
    real(dp)        , intent(in)  :: cell(3,3)
      !! Cell vectors.
    real(dp)        , intent(in) :: kcell(3,3)
      !! Periodic cell vectors in the reciprocal space, without 2PI.
    character(len=1), intent(in) :: lattice_type
      !! Type of lattice used.
    real(dp)        , intent(out) :: fce(12)
      !! Forces for all atoms in the dihedral in the following order:
      !! at1x, at1y, at1z, at2x, ..., at4z.

    integer  :: iFrc, iCrd
    real(dp) :: dtot, rm, rn, mx, my, mz, nx, ny, nz, scal, dscalar, &
                dm, dn, dmr(3), dnr(3), dmn, prue, dih

    call dihevars_v2( ramber(:,i1), ramber(:,i2), ramber(:,i3),  &
                      ramber(:,i4), mx, my, mz, rm, nx, ny, nz,  &
                      rn, dih, cell, kcell, lattice_type )
    fce(:) = 0.0_dp
    scal = mx * nx + my * ny + mz * nz

    prue = scal / ( rn * rm )
    prue = ( 1.0_dp - prue * prue )
    if ( abs(prue) < TINY_VAL ) return

    dtot = SIN( ( ACOS(-1.0_dp) / 180.0_dp ) * ( per * dih - eqd ) )
    dtot = ( kd / mult ) * dtot * per / sqrt(prue)

    do iCrd = 1, 3
      iFrc = ( atom -1 ) * 3 + iCrd
      dmr = 0.0_dp
      dnr = 0.0_dp

      !! Here we go jumping in threes due to similitudes between
      !! calculations, i.e. we go 1-4-7-10, then 2-5-8-11, and
      !! finally 3-6-9-12, which would be X for all atoms, then Y
      !! for all atoms, then Z.
      select case( iFrc )
      case ( 1 )
        dmr(2) = ramber(3,i2) - ramber(3,i3)
        dmr(3) = ramber(2,i3) - ramber(2,i2)
      case ( 4 )
        dmr(2) = ramber(3,i3) - ramber(3,i1)
        dmr(3) = ramber(2,i1) - ramber(2,i3)
        dnr(2) = ramber(3,i3) - ramber(3,i4)
        dnr(3) = ramber(2,i4) - ramber(2,i3)
      case ( 7 )
        dmr(2) = ramber(3,i1) - ramber(3,i2)
        dmr(3) = ramber(2,i2) - ramber(2,i1)
        dnr(2) = ramber(3,i4) - ramber(3,i2)
        dnr(3) = ramber(2,i2) - ramber(2,i4)
      case ( 10 )
        dnr(2) = ramber(3,i2) - ramber(3,i3)
        dnr(3) = ramber(2,i3) - ramber(2,i2)
      case ( 2 )
        dmr(1) = ramber(3,i3) - ramber(3,i2)
        dmr(3) = ramber(1,i2) - ramber(1,i3)
      case ( 5 )
        dmr(1) = ramber(3,i1) - ramber(3,i3)
        dmr(3) = ramber(1,i3) - ramber(1,i1)
        dnr(1) = ramber(3,i4) - ramber(3,i3)
        dnr(3) = ramber(1,i3) - ramber(1,i4)
      case ( 8 )
        dmr(1) = ramber(3,i2) - ramber(3,i1)
        dmr(3) = ramber(1,i1) - ramber(1,i2)
        dnr(1) = ramber(3,i2) - ramber(3,i4)
        dnr(3) = ramber(1,i4) - ramber(1,i2)
      case ( 11 )
        dnr(1) = ramber(3,i3) - ramber(3,i2)
        dnr(3) = ramber(1,i2) - ramber(1,i3)
      case ( 3 )
        dmr(1) = ramber(2,i2) - ramber(2,i3)
        dmr(2) = ramber(1,i3) - ramber(1,i2)
      case ( 6 )
        dmr(1) = ramber(2,i3) - ramber(2,i1)
        dmr(2) = ramber(1,i1) - ramber(1,i3)
        dnr(1) = ramber(2,i3) - ramber(2,i4)
        dnr(2) = ramber(1,i4) - ramber(1,i3)
      case ( 9 )
        dmr(1) = ramber(2,i1) - ramber(2,i2)
        dmr(2) = ramber(1,i2) - ramber(1,i1)
        dnr(1) = ramber(2,i4) - ramber(2,i2)
        dnr(2) = ramber(1,i2) - ramber(1,i4)
      case ( 12 )
        dnr(1) = ramber(2,i2) - ramber(2,i3)
        dnr(2) = ramber(1,i3) - ramber(1,i2)
      end select

      call pbc_displ_vector( lattice_type, cell, kcell, dmr )
      call pbc_displ_vector( lattice_type, cell, kcell, dnr )

      dm  = (mx * dmr(1) + my * dmr(2) + mz * dmr(3)) / rm
      dn  = (nx * dnr(1) + ny * dnr(2) + nz * dnr(3)) / rn
      dmn = rm * dn + rn * dm

      dscalar = nx * dmr(1) + mx * dnr(1) + ny * dmr(2) + my * dnr(2) &
              + nz * dmr(3) + mz * dnr(3)
      fce(iFrc)  = dtot * ( dscalar * rm * rn - dmn * scal ) &
                        / ( rn * rn * rm * rm )
    enddo
  end subroutine diheforce_v2

  subroutine diheforce2_v2( nac, ramber, i1, i2, i3, i4, atom, kd, fce, &
                            cell, kcell, lattice_type )
    !! Calculates the force over a dihedral angle in a more general case.
    use precision, only : dp
    use qmmm_pbc , only : pbc_displ_vector

    implicit none
    integer         , intent(in)  :: nac
      !! Number of atoms.
    real(dp)        , intent(in)  :: ramber(3,nac)
      !! Atomic positions.
    integer         , intent(in)  :: i1
      !! Index of atom n°1 conforming the dihedral.
    integer         , intent(in)  :: i2
      !! Index of atom n°2 conforming the dihedral.
    integer         , intent(in)  :: i3
      !! Index of atom n°3 conforming the dihedral.
    integer         , intent(in)  :: i4
      !! Index of atom n°4 conforming the dihedral.
    integer         , intent(in)  :: atom
      !! Atom of the dihedral we are interested in for the derivative.
      !! Goes from 1 to 4.
    real(dp)        , intent(in)  :: kd
      !! Equilibrium constant of current dihedral.
    real(dp)        , intent(in)  :: cell(3,3)
      !! Cell vectors.
    real(dp)        , intent(in)  :: kcell(3,3)
      !! Periodic cell vectors in the reciprocal space, without 2PI.
    character(len=1), intent(in)  :: lattice_type
      !! Type of lattice used.
    real(dp)        , intent(out) :: fce(12)
      !! Forces for all atoms in the dihedral in the following order:
      !! at1x, at1y, at1z, at2x, ..., at4z.

    integer  :: iFrc, iCrd
    real(dp) :: dtot, rm, rn, mx, my, mz, nx, ny, nz, scal, dscalar, &
                dm, dn, dmr(3), dnr(3), dmn, prue, dih

    call dihevars_v2( ramber(:,i1), ramber(:,i2), ramber(:,i3),  &
                      ramber(:,i4), mx, my, mz, rm, nx, ny, nz,  &
                      rn, dih, cell, kcell, lattice_type )
    fce(:) = 0.0_dp
    scal = mx * nx + my * ny + mz * nz

    prue = scal / ( rn * rm )
    prue = ( 1.0_dp - prue * prue )
    if ( abs(prue) < TINY_VAL ) return

    dtot = - kd / sqrt(prue)

    do iCrd = 1, 3
      iFrc = ( atom -1 ) * 3 + iCrd

      dmr = 0.0_dp
      dnr = 0.0_dp

      !! Here we go jumping in threes due to similitudes between
      !! calculations, i.e. we go 1-4-7-10, then 2-5-8-11, and
      !! finally 3-6-9-12, which would be X for all atoms, then Y
      !! for all atoms, then Z.
      select case( iFrc )
      case ( 1 )
        dmr(2) = ramber(3,i2) - ramber(3,i3)
        dmr(3) = ramber(2,i3) - ramber(2,i2)
      case ( 4 )
        dmr(2) = ramber(3,i3) - ramber(3,i1)
        dmr(3) = ramber(2,i1) - ramber(2,i3)
        dnr(2) = ramber(3,i3) - ramber(3,i4)
        dnr(3) = ramber(2,i4) - ramber(2,i3)
      case ( 7 )
        dmr(2) = ramber(3,i1) - ramber(3,i2)
        dmr(3) = ramber(2,i2) - ramber(2,i1)
        dnr(2) = ramber(3,i4) - ramber(3,i2)
        dnr(3) = ramber(2,i2) - ramber(2,i4)
      case ( 10 )
        dnr(2) = ramber(3,i2) - ramber(3,i3)
        dnr(3) = ramber(2,i3) - ramber(2,i2)
      case ( 2 )
        dmr(1) = ramber(3,i3) - ramber(3,i2)
        dmr(3) = ramber(1,i2) - ramber(1,i3)
      case ( 5 )
        dmr(1) = ramber(3,i1) - ramber(3,i3)
        dmr(3) = ramber(1,i3) - ramber(1,i1)
        dnr(1) = ramber(3,i4) - ramber(3,i3)
        dnr(3) = ramber(1,i3) - ramber(1,i4)
      case ( 8 )
        dmr(1) = ramber(3,i2) - ramber(3,i1)
        dmr(3) = ramber(1,i1) - ramber(1,i2)
        dnr(1) = ramber(3,i2) - ramber(3,i4)
        dnr(3) = ramber(1,i4) - ramber(1,i2)
      case ( 11 )
        dnr(1) = ramber(3,i3) - ramber(3,i2)
        dnr(3) = ramber(1,i2) - ramber(1,i3)
      case ( 3 )
        dmr(1) = ramber(2,i2) - ramber(2,i3)
        dmr(2) = ramber(1,i3) - ramber(1,i2)
      case ( 6 )
        dmr(1) = ramber(2,i3) - ramber(2,i1)
        dmr(2) = ramber(1,i1) - ramber(1,i3)
        dnr(1) = ramber(2,i3) - ramber(2,i4)
        dnr(2) = ramber(1,i4) - ramber(1,i3)
      case ( 9 )
        dmr(1) = ramber(2,i1) - ramber(2,i2)
        dmr(2) = ramber(1,i2) - ramber(1,i1)
        dnr(1) = ramber(2,i4) - ramber(2,i2)
        dnr(2) = ramber(1,i2) - ramber(1,i4)
      case ( 12 )
        dnr(1) = ramber(2,i2) - ramber(2,i3)
        dnr(2) = ramber(1,i3) - ramber(1,i2)
      end select

      call pbc_displ_vector( lattice_type, cell, kcell, dmr )
      call pbc_displ_vector( lattice_type, cell, kcell, dnr )

      dm  = (mx * dmr(1) + my * dmr(2) + mz * dmr(3)) / rm
      dn  = (nx * dnr(1) + ny * dnr(2) + nz * dnr(3)) / rn
      dmn = rm * dn + rn * dm

      dscalar = nx * dmr(1) + mx * dnr(1) + ny * dmr(2) + my * dnr(2) &
              + nz * dmr(3) + mz * dnr(3)
      fce(iFrc)  = dtot * ( dscalar * rm * rn - dmn * scal ) &
                        / ( rn * rn * rm * rm )
    enddo
  end subroutine diheforce2_v2

  subroutine dihevars_v2( r1, r2, r3, r4, mx, my, mz, rm, nx, ny, nz, &
                          rn, dihe_t, cell, kcell, lattice_type )
    !! Calculates the variables related to a dihedral angle.
    use precision, only : dp
    use qmmm_pbc , only : pbc_displ_vector
    use sys      , only : die

    implicit none
    real(dp)        , intent(in) :: r1(3)
      !! XYZ coordinates for the first point.
    real(dp)        , intent(in) :: r2(3)
      !! XYZ coordinates for the second point.
    real(dp)        , intent(in) :: r3(3)
      !! XYZ coordinates for the third point.
    real(dp)        , intent(in) :: r4(3)
      !! XYZ coordinates for the fourth point.
    real(dp)        , intent(in) :: cell(3,3)
      !! Periodic cell vectors.
    real(dp)        , intent(in) :: kcell(3,3)
      !! Periodic cell vectors in the reciprocal space, without 2PI.
    character(len=1), intent(in) :: lattice_type
      !! Type of lattice used.
    real(dp), intent(out) :: mx
      !! X coordinate for output vector M.
    real(dp), intent(out) :: my
      !! Y coordinate for output vector M.
    real(dp), intent(out) :: mz
      !! Z coordinate for output vector M.
    real(dp), intent(out) :: rm
      !! Cartesian norm of output vector M.
    real(dp), intent(out) :: nx
      !! X coordinate for output vector N.
    real(dp), intent(out) :: ny
      !! Y coordinate for output vector N.
    real(dp), intent(out) :: nz
      !! Z coordinate for output vector N.
    real(dp), intent(out) :: rn
      !! Cartesian norm of output vector N.
    real(dp), intent(out) :: dihe_t
      !! Value of the dihedral angle.

    real(dp) :: r12(3), r32(3), r43(3), scalarp, cos_alpha

    dihe_t = 0.0_dp

    r12 = r1(:) - r2(:)
    r32 = r3(:) - r2(:)
    r43 = r4(:) - r3(:)
    call pbc_displ_vector( lattice_type, cell, kcell, r12 )
    call pbc_displ_vector( lattice_type, cell, kcell, r32 )
    call pbc_displ_vector( lattice_type, cell, kcell, r43 )

    mx = r12(2) * r32(3) - r12(3) * r32(2)
    my = r12(3) * r32(1) - r12(1) * r32(3)
    mz = r12(1) * r32(2) - r12(2) * r32(1)

    nx = r32(3) * r43(2) - r32(2) * r43(3)
    ny = r32(1) * r43(3) - r32(3) * r43(1)
    nz = r32(2) * r43(1) - r32(1) * r43(2)

    ! Scalar product of n * m and their norms.
    scalarp = mx * nx + my * ny + mz * nz
    rm  = sqrt( mx * mx + my * my + mz * mz )
    rn  = sqrt( nx * nx + ny * ny + nz * nz )

    cos_alpha = scalarp / ( rm * rn )
    if ( abs( cos_alpha ) > 1.00001_dp ) &
      call die( 'qmmm dihevars_v2: abs(cos_alpha) > 1.00001' )

    if ( cos_alpha >  1.0_dp ) cos_alpha =  1.0_dp
    if ( cos_alpha < -1.0_dp ) cos_alpha = -1.0_dp

    dihe_t = ACOS( cos_alpha ) * 180.0_dp / ACOS(-1.0_dp)
  end subroutine dihevars_v2
end module functions

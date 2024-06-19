module restr_subs
  !! This module contains r0utines that deal with harmonic restraints.
  !! There are eight types of restraints available:
  !!   1) r1 - r2 coupled  2) Distance         3) Angle
  !!   4) Dihedral         5) r1 + r2 coupled  6) (r1+r2) - (r3+r4) coupled
  !!   7) average distance from atom to 2-4 atoms
  !!   8) c1*r1 + c2*r2 + c3*r3 + ....
  !!
  !! The way this works, it involves a double loop in the main driver.
  !! We first select the amount of "steps" that we need for the restraints
  !! optimization, i.e. the different values of the restraints that we will be
  !! exploring. For example, take a distance restraint that goes from 2.0 Ang to
  !! 4.0 Ang. If the number of steps we choose is 10, then we will go from 2.0
  !! Ang to 4.0 Ang every 0.2 Ang.
  !!
  !! Then within each "restraint step", we run the regular MD. So if we set
  !! MD.FinalTimeStep 300, then, for the example above, we will be running a
  !! total of 300 * 10 = 3000 MD steps.
  !!
  !! There's a maximum of 20 restraints possible at the same time.

  use precision, only : dp
  implicit none
  public :: restr_read
  public :: restr_calc
  public :: restr_update
  public :: restr_deinit

  private
  logical, public :: hasRestraints = .false.
    !! Whether we have harmonic restraints.
  integer, public :: restr_steps   = 0
    !! Amount of restraint steps.
  integer, public :: nrestr
    !! Number of restraints.

  type :: restraint_t
    integer  :: type = 1
      !! Type of restraint (distance, angle, etc).
    real(dp) :: r0   = 0.0_dp
      !! Initial position for the restraint. It later stores the current
      !! equilibrium distance for the restraint.
    real(dp) :: rfin = 0.0_dp
      !! Final value for the restraint.
    real(dp) :: dr   = 0.0_dp
      !! R increment for each restrained step.

    real(dp) :: kf   = 0.0_dp
      !! Force constant for the restraint in kcal/mol.
    integer  :: natoms
      !! Number of atoms for restraint.
    integer, allocatable :: atmidx(:)
      !! Indexes of the atoms involved in the restraint.

    integer  :: ndists
      !! Number of distances involved for restraint type 8.
    real(dp), allocatable :: weights(:)
      !! Weights for each of the components of the restraint. Used only in
      !! coupled distances.
  end type restraint_t
  type(restraint_t), allocatable :: harmrestr(:)

contains

  subroutine restr_read( )
    !! This subroutine reads the system harmonic restraints.
    use fdf         , only : block_fdf, parsed_line
    use fdf         , only : fdf_block, fdf_bline, fdf_bintegers,&
                             fdf_bvalues, fdf_bclose, fdf_get, fdf_defined
    use precision   , only : dp
    use qmmm_files_m, only : qmmm_files
    use sys         , only : die

    implicit none
    integer            :: irs, junit, irestr, ios, iline
    logical            :: found
    real(dp)           :: dummyr

    ! Externals
    external           :: io_assign, io_close

    type(block_fdf)            :: bfdf
    type(parsed_line), pointer :: pline

    if ( fdf_block('ConstrainedOpt',bfdf) ) &
      call die('restr_read: ConstrainedOpt is no longer compatible.'//&
               'use the %block HarmonicRestraints instead.')

    hasRestraints = fdf_defined( 'HarmonicRestraints' )

    ! Read input variables
    if ( .not. fdf_block('HarmonicRestraints',bfdf) ) &
      call die('restr_read: You must specify the ConstraindeOpt block')

    if ( .not. fdf_bline(bfdf,pline) ) then
      write( 6, * ) "WARNING: HarmonicRestraints block found, but no restraints."
      hasRestraints = .false.
      restr_steps   = 0
      call fdf_bclose( bfdf )
      return
    endif

    nrestr      = fdf_bintegers(pline, 1)
    restr_steps = fdf_bintegers(pline, 2)

    if ( restr_steps == 0 ) then
      call die('restr_read: restr_steps must be larger than 0')
    elseif( restr_steps > 100 ) then
      call die('restr_read: restr_steps must be lower than 100')
    endif

    allocate( harmrestr(nrestr) )

    do irestr = 1, nrestr
      if ( .not. fdf_bline(bfdf,pline) ) &
        write( 6, * ) "restr_read: Problem while reading HarmonicRestraints block."
      harmrestr(irestr)%type = fdf_bintegers(pline, 1)
      harmrestr(irestr)%kf   = fdf_bvalues(pline, 2)
      harmrestr(irestr)%r0   = fdf_bvalues(pline, 3)
      harmrestr(irestr)%rfin = fdf_bvalues(pline, 4)

      irs = 0
      if ( .not. fdf_bline(bfdf,pline) ) &
        write( 6, * ) "restr_read: Problem while reading HarmonicRestraints block."
      select case( harmrestr(irestr)%type )
      case (1,4,5)
        harmrestr(irestr)%natoms = 4
        allocate( harmrestr(irestr)%atmidx(4) )
        harmrestr(irestr)%atmidx(1) = fdf_bintegers(pline, 1)
        harmrestr(irestr)%atmidx(2) = fdf_bintegers(pline, 2)
        harmrestr(irestr)%atmidx(3) = fdf_bintegers(pline, 3)
        harmrestr(irestr)%atmidx(4) = fdf_bintegers(pline, 4)

      case (2)
        harmrestr(irestr)%natoms = 2
        allocate( harmrestr(irestr)%atmidx(2) )
        harmrestr(irestr)%atmidx(1) = fdf_bintegers(pline, 1)
        harmrestr(irestr)%atmidx(2) = fdf_bintegers(pline, 2)

      case (3)
        harmrestr(irestr)%natoms = 3
        allocate( harmrestr(irestr)%atmidx(3) )
        harmrestr(irestr)%atmidx(1) = fdf_bintegers(pline, 1)
        harmrestr(irestr)%atmidx(2) = fdf_bintegers(pline, 2)
        harmrestr(irestr)%atmidx(3) = fdf_bintegers(pline, 3)

      case (6)
        harmrestr(irestr)%natoms = 8
        allocate( harmrestr(irestr)%atmidx(8) )
        harmrestr(irestr)%atmidx(1) = fdf_bintegers(pline, 1)
        harmrestr(irestr)%atmidx(2) = fdf_bintegers(pline, 2)
        harmrestr(irestr)%atmidx(3) = fdf_bintegers(pline, 3)
        harmrestr(irestr)%atmidx(4) = fdf_bintegers(pline, 4)
        harmrestr(irestr)%atmidx(5) = fdf_bintegers(pline, 5)
        harmrestr(irestr)%atmidx(6) = fdf_bintegers(pline, 6)
        harmrestr(irestr)%atmidx(7) = fdf_bintegers(pline, 7)
        harmrestr(irestr)%atmidx(8) = fdf_bintegers(pline, 8)

      case (7)
        harmrestr(irestr)%natoms = 5
        allocate( harmrestr(irestr)%atmidx(5) )
        harmrestr(irestr)%atmidx(1) = fdf_bintegers(pline, 1)
        harmrestr(irestr)%atmidx(2) = fdf_bintegers(pline, 2)
        harmrestr(irestr)%atmidx(3) = fdf_bintegers(pline, 3)
        harmrestr(irestr)%atmidx(4) = fdf_bintegers(pline, 4)
        harmrestr(irestr)%atmidx(5) = fdf_bintegers(pline, 5)

      case (8)
        harmrestr(irestr)%ndists = fdf_bintegers(pline, 1)
        allocate( harmrestr(irestr)%weights( harmrestr(irestr)%ndists ) )

        if ( .not. fdf_bline(bfdf,pline) ) &
          write( 6, * ) "restr_read: Problem while reading Contrained weights."
        do irs = 1, harmrestr(irestr)%ndists
          harmrestr(irestr)%weights(irs) = fdf_bvalues(pline, irs)
        enddo

        if ( .not. fdf_bline(bfdf,pline) ) &
          write( 6, * ) "restr_read: Problem while reading Contrained atoms."

        harmrestr(irestr)%natoms = 2*harmrestr(irestr)%ndists
        allocate( harmrestr(irestr)%atmidx( harmrestr(irestr)%natoms ) )
        do irs = 1, harmrestr(irestr)%natoms
          harmrestr(irestr)%atmidx(irs) = fdf_bintegers(pline, irs)
        enddo

      case default
        call die( 'restr_read: Wrong restraint type.' )
      end select

      if ( irs > 20 ) &
        call die('restr_read: Number of atoms within must be lower than 20.')
    enddo
    call fdf_bclose( bfdf )

    write(6,'(/,a)') 'restr_read: Doing a restrained optimization run.'

    ! Calculates the initial equilibrium r0 for all types of restraints.
    harmrestr(:)%dr = ( harmrestr(:)%rfin - harmrestr(:)%r0 ) / restr_steps

    if ( restr_steps == 1 ) restr_steps = 0
    if ( all( abs(harmrestr(:)%dr) < 1.0e-14_dp ) ) restr_steps = 0


    ! Reads from .rce of a former run.
    found = .false.
    inquire( file = qmmm_files%wrt, exist = found )
    if ( found ) then
      call io_assign( junit )
      open( junit, file = qmmm_files%wrt )

      iline = 0
      ios   = 0
      do while ( ios == 0 )
        iline = iline +1
        read( junit, *, iostat = ios ) dummyr
        if ( ios < 0 ) exit
        if ( ios > 0 ) &
          call die('restr_read: Problem while reading form rce file.')
      enddo
      call io_close( junit )

      iline = iline -1

      if ( restr_steps > iline ) then
        restr_steps = restr_steps - iline
        harmrestr(:)%r0 = harmrestr(:)%r0 + harmrestr(:)%dr * iline

        write(6,'(/,a)') &
          'restr_read: Re-starting a Constrained optimization run.'
      endif
    endif !found
  end subroutine restr_read

  subroutine restr_calc( rt, natot, r_inp, fdummy, istep, &
                         istepconstr, ucell, lattice_type )
    !! Calculates restrained energies and forces contributions.
    use alloc    , only : re_alloc, de_alloc
    use functions, only : norm_v2, scalar_v2, angle_v2, dihedral_rescaled, &
                          dihedral_gradient
    use mm_units , only : rads
    use precision, only : dp
    use qmmm_pbc , only : pbc_displ_vector, reccel
    use sys      , only : die
    use units    , only : Ang

    implicit none
    integer  , intent(in)    :: natot
      !! Total number of atoms.
    integer  , intent(in)    :: istep
      !! Current MD step.
    integer  , intent(in)    :: istepconstr
      !! Current constrained optimization step.
    real(dp) , intent(in)    :: r_inp(3,natot)
      !! Atomic cartesian coordinates.
    real(dp) , intent(in)    :: ucell(3,3)
      !! Unit cell vectors (in a.u.)
    character, intent(in)    :: lattice_type
      !! Type of periodic lattice used.
    real(dp) , intent(out)   :: rt(20)
      !! Total R of a given coordinate restraint.
    real(dp) , intent(inout) :: fdummy(3,natot)
      !! Dummy forces array over which we add restrained forces.


    integer  :: npi, irestr, iat, ratom(8), idst
    real(dp) :: fce, fnew(3,10), rp(3), r12, r34, r32, r56, r78, rdst(3),    &
                rdst12(3), rdst32(3), rdst34(3), rdst56(3), rdst78(3),       &
                ang_conv, fdihe(3), Fterm, rtot, req, kf, scal, dscalar(3), &
                dr12r32(3), amber_cell(3,3), amber_kcell(3,3), rdst31(3),    &
                rdst41(3), rdst42(3)

    real(dp), pointer :: rclas(:,:)

    ang_conv = 2.0_dp / rads

    ! Convert units from atomic to angstrom.
    nullify( rclas )
    call re_alloc( rclas, 1, 3, 1, natot, 'rclas', 'restr_calc' )

    rclas(1:3,1:natot)  = r_inp(1:3,1:natot) / Ang
    amber_cell(1:3,1:3) = ucell(1:3,1:3)     / Ang
    call reccel( 3, amber_cell, amber_kcell, 0 )

    ! Loop over all restraints.
    do irestr = 1, nrestr
      fnew = 0.0_dp

      select case( harmrestr(irestr)%type )
      case (1) ! Distance subtraction.
        ratom(1:4) = harmrestr(irestr)%atmidx(1:4)
        rdst(1:3)  = rclas(1:3,ratom(1)) - rclas(1:3,ratom(2))

        call pbc_displ_vector( lattice_type, amber_cell, amber_kcell, rdst )
        r12 = norm_v2( rdst )

        rdst(1:3) = rclas(1:3,ratom(3)) - rclas(1:3,ratom(4))
        call pbc_displ_vector( lattice_type, amber_cell, amber_kcell, rdst )
        r34  = norm_v2( rdst )
        rtot = r34 - r12

        rt(irestr) = rtot
        req        = harmrestr(irestr)%r0
        kf         = harmrestr(irestr)%kf

        ! Forces over atoms 1 and 2: dr12
        rdst(1:3) = rclas(1:3,ratom(1)) - rclas(1:3,ratom(2))
        call pbc_displ_vector( lattice_type, amber_cell, amber_kcell, rdst )

        rdst(1:3) =   rdst(1:3) * 2.0_dp * kf * (rtot - req) / r12
        fnew(:,1) =   rdst(1:3)
        fnew(:,2) = - rdst(1:3)

        ! Forces over atoms 3 and 4: dr34
        rdst(1:3) = rclas(1:3,ratom(3)) - rclas(1:3,ratom(4))
        call pbc_displ_vector( lattice_type, amber_cell, amber_kcell, rdst )

        rdst(1:3) =   rdst(1:3) * 2.0_dp * kf * (rtot - req) / r34
        fnew(:,3) = - rdst(1:3)
        fnew(:,4) =   rdst(1:3)

        ! Adding fnew to fdummy.
        do iat = 1, 4
          fdummy(1:3,ratom(iat))= fdummy(1:3,ratom(iat)) + fnew(1:3,iat)
        enddo

      case (2) ! Simple distance restraint.
        ratom(1:2) = harmrestr(irestr)%atmidx(1:2)
        rdst(1:3)  = rclas(1:3,ratom(1)) - rclas(1:3,ratom(2))

        call pbc_displ_vector( lattice_type, amber_cell, amber_kcell, rdst )
        rtot       = norm_v2( rdst )
        rt(irestr) = rtot
        req        = harmrestr(irestr)%r0
        kf         = harmrestr(irestr)%kf

        rdst(1:3) =  rdst(1:3) * 2.0_dp * kf * (rtot - req) / rtot
        fnew(:,1) = -rdst(1:3)
        fnew(:,2) =  rdst(1:3)

        ! Adding fnew to fdummy.
        fdummy(1:3,ratom(1)) = fdummy(1:3,ratom(1)) + fnew(1:3,1)
        fdummy(1:3,ratom(2)) = fdummy(1:3,ratom(2)) + fnew(1:3,2)

      case (3) ! Angle restraint.
        ratom(1:3)  = harmrestr(irestr)%atmidx(1:3)
        rdst12(1:3) = rclas(1:3,ratom(1)) - rclas(1:3,ratom(2))

        call pbc_displ_vector( lattice_type, amber_cell, amber_kcell, rdst12 )

        rdst32(1:3) = rclas(1:3,ratom(3)) - rclas(1:3,ratom(2))
        call pbc_displ_vector( lattice_type, amber_cell, amber_kcell, rdst32 )

        rtot       = angle_v2( rdst12, rdst32 )
        rt(irestr) = rtot
        req        = harmrestr(irestr)%r0
        kf         = harmrestr(irestr)%kf

        scal = scalar_v2( rdst12, rdst32 )
        r12  = norm_v2( rdst12 )
        r32  = norm_v2( rdst32 )
        fce  = kf * (rtot - req) * ang_conv

        scal = scal / ( r12 * r12 * r32 * r32 )

        ! Forces over atom 1:
        dr12r32(1:3) = r32 * rdst32(1:3) / r12
        rdst(1:3) = rdst(1:3) * ( 1.0_dp / ( r12 * r32 ) - scal * dr12r32(1:3) )
        rdst(1:3) = rdst(1:3) * fce / sqrt( 1.0_dp - scal )

        fnew(1:3,1) = rdst(1:3)

        ! Forces over atom 2:
        dscalar(1:3) = - ( rdst12(1:3) + rdst32(1:3) )
        dr12r32(1:3) = - ( r32 * rdst12(1:3) / r12 + r12 * rdst32(1:3) / r32 )

        rdst(1:3) = dscalar(1:3) / ( r12 * r32 ) - scal * dr12r32(1:3)
        rdst(1:3) = rdst(1:3) * fce / sqrt( 1.0_dp - scal )

        fnew(1:3,2) = rdst(1:3)

        ! Forces over atom 3:
        fnew(1:3,3) = -fnew(1:3,1)

        ! Adding fnew to fdummy.
        do iat = 1, 3
          fdummy(1:3,ratom(iat))= fdummy(1:3,ratom(iat)) + fnew(1:3,iat)
        enddo

      case (4) ! Dihedral restraint.
        ratom(1:4) = harmrestr(irestr)%atmidx(1:4)
        rdst12(1:3) = rclas(1:3,ratom(1)) - rclas(1:3,ratom(2))
        rdst31(1:3) = rclas(1:3,ratom(3)) - rclas(1:3,ratom(1))
        rdst32(1:3) = rclas(1:3,ratom(3)) - rclas(1:3,ratom(2))
        rdst41(1:3) = rclas(1:3,ratom(4)) - rclas(1:3,ratom(1))
        rdst42(1:3) = rclas(1:3,ratom(4)) - rclas(1:3,ratom(2))
        rdst34(1:3) = rclas(1:3,ratom(4)) - rclas(1:3,ratom(3))

        call pbc_displ_vector( lattice_type, amber_cell, amber_kcell, rdst12 )
        call pbc_displ_vector( lattice_type, amber_cell, amber_kcell, rdst32 )
        call pbc_displ_vector( lattice_type, amber_cell, amber_kcell, rdst34 )
        call pbc_displ_vector( lattice_type, amber_cell, amber_kcell, rdst31 )
        call pbc_displ_vector( lattice_type, amber_cell, amber_kcell, rdst41 )
        call pbc_displ_vector( lattice_type, amber_cell, amber_kcell, rdst42 )

        rtot = dihedral_rescaled( rdst12, rdst32, rdst34, rdst31, rdst41 )

        req = harmrestr(irestr)%r0
        kf  = harmrestr(irestr)%kf
        if ( (req < 90.0_dp ) .and. (rtot > 180.0_dp) ) rtot = rtot - 360.0_dp
        if ( (req > 270.0_dp) .and. (rtot < 180.0_dp) ) rtot = rtot + 360.0_dp

        Fterm = kf * (rtot - req) * ang_conv

        do iat = 1, 4
          call dihedral_gradient( rdst12, rdst32, rdst34, rdst31, rdst41, &
                                  IAT, Fterm, fdihe )
          fnew(:,iat) = fdihe(:)
        enddo

        ! Adding fnew to fdummy.
        if ( (.not. ((rtot < 0.0_dp) .or. (rtot > 180.0_dp))) .or. &
             (rtot > 360_dp) ) then
          fnew(1:3,1:4) = (-1.0_dp) * fnew(1:3,1:4)
        elseif ( ((rtot > 180.0_dp) .and. (rtot < 360.0_dp)) .or. &
                 (rtot < 0.0_dp) ) then
          fnew(1:3,1:4) = fnew(1:3,1:4)
        else
          call die('restr_calc: Wrong dihedral angle value.')
        endif
        do iat = 1, 4
          fdummy(1:3,ratom(iat))= fdummy(1:3,ratom(iat)) + fnew(1:3,iat)
        enddo
        rt(irestr) = rtot

      case (5) ! Distance addition.
        ratom(1:4)  = harmrestr(irestr)%atmidx(1:4)
        rdst12(1:3) = rclas(1:3,ratom(1)) - rclas(1:3,ratom(2))
        rdst34(1:3) = rclas(1:3,ratom(3)) - rclas(1:3,ratom(4))

        call pbc_displ_vector( lattice_type, amber_cell, amber_kcell, rdst12 )
        call pbc_displ_vector( lattice_type, amber_cell, amber_kcell, rdst34 )
        r12 = norm_v2( rdst12 )
        r34 = norm_v2( rdst34 )

        rtot = r34 + r12

        rt(irestr) = rtot
        req        = harmrestr(irestr)%r0
        kf         = harmrestr(irestr)%kf

        ! Atoms 1 and 2: dr12.
        rdst(1:3)   =  rdst12(1:3) * 2.0_dp * kf * (rtot - req) / r12
        fnew(1:3,1) = -rdst(1:3)
        fnew(1:3,2) =  rdst(1:3)

        ! Atoms 3 and 4: dr34.
        rdst(1:3)   =  rdst34(1:3) * 2.0_dp * kf * (rtot - req) / r34
        fnew(1:3,3) = -rdst(1:3)
        fnew(1:3,4) =  rdst(1:3)

        ! Adding fnew to fdummy
        do iat = 1, 4
          fdummy(1:3,ratom(iat))= fdummy(1:3,ratom(iat)) + fnew(1:3,iat)
        enddo

      case (6) ! Subtraction of two distances additions.
        ratom(1:8)  = harmrestr(irestr)%atmidx(1:8)
        rdst12(1:3) = rclas(1:3,ratom(1)) - rclas(1:3,ratom(2))
        rdst34(1:3) = rclas(1:3,ratom(3)) - rclas(1:3,ratom(4))
        rdst56(1:3) = rclas(1:3,ratom(5)) - rclas(1:3,ratom(6))
        rdst78(1:3) = rclas(1:3,ratom(7)) - rclas(1:3,ratom(8))

        call pbc_displ_vector( lattice_type, amber_cell, amber_kcell, rdst12 )
        call pbc_displ_vector( lattice_type, amber_cell, amber_kcell, rdst34 )
        call pbc_displ_vector( lattice_type, amber_cell, amber_kcell, rdst56 )
        call pbc_displ_vector( lattice_type, amber_cell, amber_kcell, rdst78 )

        r12  = norm_v2( rdst12 )
        r34  = norm_v2( rdst34 )
        r56  = norm_v2( rdst56 )
        r78  = norm_v2( rdst78 )
        rtot = ( r34 + r12 ) - ( r56 + r78 )

        rt(irestr) = rtot
        req        = harmrestr(irestr)%r0
        kf         = harmrestr(irestr)%kf

        ! Atoms 1 and 2. dr12.
        rdst(1:3)   =  rdst12(1:3) * 2.0_dp * kf * (rtot - req) / r12
        fnew(1:3,1) = -rdst(1:3)
        fnew(1:3,2) =  rdst(1:3)

        ! Atoms 3 and 4. dr34.
        rdst(1:3)   =  rdst34(1:3) * 2.0_dp * kf * (rtot - req) / r34
        fnew(1:3,3) = -rdst(1:3)
        fnew(1:3,4) =  rdst(1:3)

        ! Atoms 5 and 6. dr56.
        rdst(1:3)   =  rdst56(1:3) * 2.0_dp * kf * (rtot - req) / r56
        fnew(1:3,5) =  rdst(1:3)
        fnew(1:3,6) = -rdst(1:3)

        ! Atoms 7 and 8. dr56.
        rdst(1:3)   =  rdst78(1:3) * 2.0_dp * kf * (rtot - req) / r78
        fnew(1:3,7) =  rdst(1:3)
        fnew(1:3,8) = -rdst(1:3)

        do iat = 1, 8
          fdummy(1:3,ratom(iat))= fdummy(1:3,ratom(iat)) + fnew(1:3,iat)
        enddo

      case (7) ! Average distance to 2-4 atoms.
        npi = 0
        do iat = 2, 5
          if ( harmrestr(irestr)%atmidx(iat) /= 0 ) npi = npi +1
        enddo
        if ( npi == 0 ) &
          call die( 'restr_calc: atoms in average can not be zero.' )

        ratom(1:5)=harmrestr(irestr)%atmidx(1:5)
        rp(1:3) = ( rclas(1:3,ratom(2)) + rclas(1:3,ratom(3)) + &
                    rclas(1:3,ratom(4)) + rclas(1:3,ratom(5)) ) / npi

        rdst12(1:3) = rclas(1:3,ratom(1)) - rp(1:3)
        call pbc_displ_vector( lattice_type, amber_cell, amber_kcell, rdst12 )
        rtot = norm_v2( rdst12 )

        rt(irestr) = rtot
        req        = harmrestr(irestr)%r0
        kf         = harmrestr(irestr)%kf

        ! Force is calculated only over atom n°1.
        ! Is this physically correct though???
        fnew(1:3,1) = -rdst12(1:3) * 2.0_dp * kf * (rtot - req) / rtot

        fdummy(1:3,ratom(1)) = fdummy(1:3,ratom(1)) + fnew(1:3,1)

      case (8) ! Coefficients * positions.

        rtot = 0.0_dp
        do idst = 1, harmrestr(irestr)%ndists
          ratom(1) = harmrestr(irestr)%atmidx(2*(idst-1)+1)
          ratom(2) = harmrestr(irestr)%atmidx(2*(idst-1)+2)

          rdst12(1:3) = rclas(1:3,ratom(1)) - rclas(1:3,ratom(2))
          call pbc_displ_vector( lattice_type, amber_cell, amber_kcell, rdst12 )
          r12 = norm_v2( rdst12 )

          rtot = rtot + harmrestr(irestr)%weights(idst) * r12
        enddo

        rt(irestr) = rtot
        req        = harmrestr(irestr)%r0
        kf         = harmrestr(irestr)%kf

        ! We calculate forces by pairs.
        do idst = 1, harmrestr(irestr)%ndists
          ratom(1) = harmrestr(irestr)%atmidx(2*(idst-1)+1)
          ratom(2) = harmrestr(irestr)%atmidx(2*(idst-1)+2)

          rdst12(1:3) = rclas(1:3,ratom(1)) - rclas(1:3,ratom(2))
          call pbc_displ_vector( lattice_type, amber_cell, amber_kcell, rdst12 )
          r12 = norm_v2( rdst12 )

          rdst(1:3)   =  rdst12(1:3) * 2.0_dp * kf * (rtot - req) / r12
          fnew(1:3,1) = -rdst(1:3) * harmrestr(irestr)%weights(idst)
          fnew(1:3,2) =  rdst(1:3) * harmrestr(irestr)%weights(idst)

          ! Adding fnew to fdummy
          fdummy(1:3,ratom(1))= fdummy(1:3,ratom(1)) + fnew(1:3,1)
          fdummy(1:3,ratom(2))= fdummy(1:3,ratom(2)) + fnew(1:3,2)
        enddo
      case default

      end select ! Restraint type.
    enddo ! Loop ver restraints.
    call de_alloc( rclas, 'rclas', 'restr_calc' )

    ! Write outputs only in the first step of each restr_step.
    if ( istep > 1 ) return

    write(*,'(/,A)') 'restr_calc: harmonic restraints'
    write(*,'(/,A)') '-------------------------------'
    write(*,'(/,A)') ' '

    if ( istepconstr == 1 ) write(*,'(A,i4)')    'steps    :', restr_steps

    do irestr = 1, nrestr
      write(*,'(/,A)')     '--------------------'
      write(*,'(A,i4)')    'irestr   :', irestr
      write(*,'(A,F8.3)')  'targeted :', harmrestr(irestr)%r0
      write(*,'(A,F8.3)')  'current  :', rt(irestr)

      if ( istepconstr == 1 ) then
        write(*,'(A,F8.3)')  'final    :', harmrestr(irestr)%rfin
        write(*,'(A,F8.3)')  'constant :', harmrestr(irestr)%kf
        write(*,'(A,i4)')    'type     :', harmrestr(irestr)%type

        select case( harmrestr(irestr)%type )
        case (1,4,5)
          write(*,'(A,4i4)')   'atoms    :', &
            harmrestr(irestr)%atmidx(1), harmrestr(irestr)%atmidx(2), &
            harmrestr(irestr)%atmidx(3), harmrestr(irestr)%atmidx(4)

        case (2)
          write(*,'(A,2i4)')   'atoms    :', &
            harmrestr(irestr)%atmidx(1), harmrestr(irestr)%atmidx(2)

        case (3)
          write(*,'(A,3i4)')   'atoms    :', &
            harmrestr(irestr)%atmidx(1), harmrestr(irestr)%atmidx(2), &
            harmrestr(irestr)%atmidx(3)

        case (6)
          write(*,'(A,8i4)')   'atoms    :', &
            harmrestr(irestr)%atmidx(1), harmrestr(irestr)%atmidx(2), &
            harmrestr(irestr)%atmidx(3), harmrestr(irestr)%atmidx(4), &
            harmrestr(irestr)%atmidx(5), harmrestr(irestr)%atmidx(6), &
            harmrestr(irestr)%atmidx(7), harmrestr(irestr)%atmidx(8)

        case (7)
          write(*,'(A,5i4)')   'atoms    :', &
            harmrestr(irestr)%atmidx(1), harmrestr(irestr)%atmidx(2), &
            harmrestr(irestr)%atmidx(3), harmrestr(irestr)%atmidx(4), &
            harmrestr(irestr)%atmidx(5)

        case (8)
          write(*,'(A,i4)')    'ndists   :', harmrestr(irestr)%ndists
          do idst = 1, harmrestr(irestr)%ndists
            write(*,'(A,F5.2)')  'weights  :', harmrestr(irestr)%weights(idst)
          enddo
          do idst = 1, 2*harmrestr(irestr)%ndists
            write(*,'(A,i4)')    'atoms    :', harmrestr(irestr)%atmidx(idst)
          enddo

        case default

        end select
      endif
    enddo ! Loop ver restraints.

    write(*,'(/,A)') ' '

  end subroutine restr_calc

  subroutine restr_update( rt, Etot )
    !! Updates r0 if necessary and prints energy.
    use precision, only: dp

    implicit none
    real(dp), intent(in) :: rt
      !! Total reaction coordinate.
    real(dp), intent(in) :: Etot
      !! Total energy.
    harmrestr(:)%r0 = harmrestr(:)%r0 + harmrestr(:)%dr

    write(6,*)
    write(6,'(a)') 'restr_calc: Optimized Reaction Coordinate'
    write(6,'(a,F10.5)') 'Reaction Coordinate (Ang) : ', rt
    write(6,'(a,F12.5)') 'Total Energy (eV) : ', Etot * 13.60580_dp
  end subroutine restr_update

  subroutine restr_deinit( )
    !! Destroys the restraint data structure and resets variables.
    implicit none
    integer :: irestr

    if ( allocated(harmrestr) ) then
      do irestr = 1, nrestr
        if ( allocated( harmrestr(irestr)%atmidx ) ) &
          deallocate( harmrestr(irestr)%atmidx )
        if ( allocated( harmrestr(irestr)%weights ) ) &
          deallocate( harmrestr(irestr)%weights )
      enddo

      deallocate( harmrestr )
    endif

    nrestr        = 0
    restr_steps   = 0
    hasRestraints = .false.
  end subroutine restr_deinit

end module restr_subs
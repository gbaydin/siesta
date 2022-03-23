module contract_coefio_m
  !! This module contains subroutines for contraction coefficents I/O.

  implicit none
  public :: print_coeffs
  public :: read_coef_rst
  public :: write_coef_rst
  public :: write_coef_traj
  public :: close_coef_traj

  private
  logical :: print_deriv     = .false.
    !! Prints derivatives in stdout.
  logical :: print_coef      = .false.
    !! Prints contraction coefficients at the beginning and the end
    !! of the contraction optimization.
  logical :: print_all_steps = .false.
    !! Prints contraction coefficients in all of the steps, not just in the
    !! converged ones.
  logical :: print_coef_traj = .false.
    !! Saves contraction coefficients for each MD step.
  integer :: traj_uid = 0
    !! File unit for coefficients printed in MD.

  logical :: options_read = .false.
    !! Whether we already read input options.
contains

  subroutine setup_coef_io()
    !! Sets up contraction coefficient IO options.
    !! This is called by all routines in this module, just in case, but
    !! options are read only once.
    use fdf, only: fdf_get

    implicit none
    if ( options_read ) return

    print_deriv  = fdf_get( 'Basis.Contraction.PrintDerivs', print_deriv  )
    print_coef   = fdf_get( 'Basis.Contraction.PrintCoefs' , print_coef   )
    if ( print_deriv ) print_all_steps = .true.
    print_all_steps = fdf_get( 'Basis.Contraction.PrintAllSteps', &
                            print_all_steps )

    print_coef_traj = fdf_get( 'Basis.Contraction.PrintCoefTrajectory', &
                               print_coef_traj )

    options_read = .true.
  end subroutine setup_coef_io

  subroutine print_coeffs( header, isa, na_u )
    !! Prints coefficients to output.
    use atmfuncs      , only : nofis, noprims
    use contract_basis, only : cont_deriv, cont_coef
    use fdf           , only : leqi
    use parallel      , only : IOnode

    implicit none
    character(len=*), intent(in) :: header
      !! Indicates the type of header we should print.
    integer         , intent(in) :: isa(*)
      !! Array containing each atom's species index.
    integer         , intent(in) :: na_u
      !! Total number of atoms in unit cell.

    integer :: ia, is, io, ipr, ihead
    character(len=30) :: wfmt

    if ( .not. print_coef ) return
    if ( .not. IOnode ) return
    call setup_coef_io( )

    ihead = 0
    if ( leqi( trim(header), 'start' ) ) then
      ihead = 1
    elseif ( leqi( trim(header), 'end' ) ) then
      ihead = 2
    else
      if ( .not. print_all_steps ) return
    endif

    write(*,*) ""
    select case ( ihead )
    case ( 1 )
      write(*,'(A)') " Starting Contraction Coefficients"
    case ( 2 )
      write(*,'(A)') " Final Contraction Coefficients"
    case default
      write(*,'(A)') " Current Contraction Coefficients"
    end select

    write(*,'(A)') " Atom   Orb.   Primit.   Coefficient "
    wfmt = '(i5,4x,i2,5x,i3,2x,F14.7)'
    do ia = 1, na_u
      is = isa(ia)
      do io = 1, nofis(is)
        do ipr = 1, noprims(is)
          write(*,wfmt) ia, io, ipr, cont_coef( ia, io, ipr )
        enddo
      enddo
    enddo

    ! We never print derivatives before the first step.
    if ( ( .not. print_deriv ) .or. ( ihead /= 0 ) ) return
    write(*,*) ""
    write(*,'(A)') "Current dEda Gradient"
    write(*,'(A)') " Atom   Orb.   Primit.   Derivative "
    wfmt = '(i5,4x,i2,5x,i3,2x,F14.7)'
    do ia = 1, na_u
      is = isa(ia)
      do io = 1, nofis(is)
        do ipr = 1, noprims(is)
          write(*,wfmt) ia, io, ipr, cont_deriv( ia, io, ipr )
        enddo
      enddo
    enddo
  end subroutine print_coeffs

  subroutine write_coef_rst( isa, na_u )
    !! Writes contraction coefficient restart.
    use atmfuncs      , only : nofis, noprims
    use contract_basis, only : cont_coef
    use files         , only : slabel
    use m_io          , only : io_assign, io_close
    use parallel      , only : IOnode

    implicit none
    integer, intent(in) :: isa(*)
      !! Array containing each atom's species index.
    integer, intent(in) :: na_u
      !! Total number of atoms in unit cell.

    integer :: ia, is, io, ipr, funit
    character(len=30) :: wfmt

    call setup_coef_io( )
    if ( .not. IOnode ) return
    call io_assign( funit )
    open( unit = funit, file = trim(slabel)//'.coef.rst' )

    wfmt = '(F14.7)'
    do ia = 1, na_u
      is = isa(ia)
      do io = 1, nofis(is)
        do ipr = 1, noprims(is)
          write( funit, wfmt ) cont_coef( ia, io, ipr )
        enddo
      enddo
    enddo
    call io_close( funit )
  end subroutine write_coef_rst

  subroutine read_coef_rst( isa, na_u )
    !! Reads a contraction coefficient restart.
    use alloc         , only : re_alloc, de_alloc
    use atmfuncs      , only : nofis, noprims
    use contract_basis, only : set_coef
    use files         , only : slabel
    use m_io          , only : io_assign, io_close
    use parallel      , only : IOnode, node
    use precision     , only : dp
    use sys           , only : die
#ifdef MPI
    use contract_basis_c, only : cpy_coefs_to_array, set_coefs_by_array, &
                                 get_total_coefs
    use mpi_siesta      , only : MPI_COMM_WORLD, MPI_BCAST, &
                                 MPI_double_precision
#endif

    implicit none
    integer, intent(in) :: isa(*)
      !! Array containing each atom's species index.
    integer, intent(in) :: na_u
      !! Total number of atoms in unit cell.

    integer  :: ia, is, io, ipr, funit, ios
    logical  :: file_exists
    real(dp) :: coef
    character(len=100) :: errmsg

#ifdef MPI
    integer :: MPIerror, src_node
    real(dp), pointer :: coef_arr(:)
#endif

    call setup_coef_io( )
    if ( IOnode ) then
      file_exists = .true.
      inquire( file = trim(slabel)//'.coef.rst', exist = file_exists )
      if ( .not. file_exists ) &
        call die( 'Contraction coefficient restart file does not exist.' )

      call io_assign( funit )
      open( unit = funit, file = trim(slabel)//'.coef.rst' )
      ios = 0

      do ia = 1, na_u
        is = isa(ia)
        do io = 1, nofis(is)
          do ipr = 1, noprims(is)
            read( funit, *, iostat = ios ) coef
            if ( ios /= 0 ) then
              write(errmsg, '(I5)') ios
              errmsg = 'Error while reading coefficient restart. IOSTAT = '//&
                      trim(errmsg)
              call die( errmsg )
            endif
            call set_coef( ia, io, ipr, coef )
          enddo
        enddo
      enddo
      call io_close( funit )
    endif

#ifdef MPI
    ipr = get_total_coefs()
    call re_alloc( coef_arr, 1, ipr, 'coef_arr', 'read_coef_rst' )

    if ( IOnode ) then
      src_node = node
      call cpy_coefs_to_array( coef_arr )
    endif

    call MPI_BCAST( coef_arr, ipr, MPI_double_precision, src_node, &
                    MPI_Comm_World, MPIerror )

    call set_coefs_by_array( coef_arr )
    call de_alloc( coef_arr, 'coef_arr', 'read_coef_rst' )
#endif

  end subroutine read_coef_rst

  subroutine write_coef_traj( isa, na_u, mdstep )
    !! Writes contraction coefficient trajectory along an MD.
    use atmfuncs      , only : nofis, noprims
    use contract_basis, only : cont_coef
    use files         , only : slabel
    use m_io          , only : io_assign
    use parallel      , only : IOnode
    use precision     , only : dp

    implicit none
    integer, intent(in) :: isa(*)
      !! Array containing each atom's species index.
    integer, intent(in) :: na_u
      !! Total number of atoms in unit cell.
    integer, intent(in) :: mdstep
      !! Current MD step.

    integer  :: ia, is, io, ipr, max_pr, nspec
    logical  :: traj_open

    character(len=255)    :: wfmt
    integer , allocatable :: nindex(:)
    real(dp), allocatable :: contracts(:)

    call setup_coef_io( )
    if ( .not. print_coef_traj ) return
    if ( .not. IOnode ) return

    nspec = maxval( isa(1:na_u), 1 )

    inquire( file = trim(slabel)//'.coef.TRAJ', opened = traj_open )
    if ( .not. traj_open ) then
      call io_assign( traj_uid )
      open( unit = traj_uid, file = trim(slabel)//'.coef.TRAJ' )
      write( traj_uid, '(A)' ) "Coefficient Trajectory"

      allocate( nindex(nspec) )
      wfmt = '('
      do is = 1, nspec
        wfmt = trim(wfmt)//'I5,'
        nindex(is) = noprims(is)
      enddo
      wfmt = trim(wfmt)//'1x)'

      write( traj_uid, '(A)' ) "Primitives per species:"
      write( traj_uid, wfmt ) nindex(:)

      wfmt = '('
      do is = 1, nspec
        wfmt = trim(wfmt)//'I5,'
        nindex(is) = nofis(is)
      enddo
      wfmt = trim(wfmt)//'1x)'

      write( traj_uid, '(A)' ) "Contracted orbitals per species:"
      write( traj_uid, wfmt ) nindex(:)

      deallocate( nindex )

      wfmt = '(15I5)'
      write( traj_uid, '(A)' ) "Atom species:"
      write( traj_uid, wfmt ) isa(1:na_u)
    endif

    write( traj_uid, '(A)' ) "  "
    write( traj_uid, '(A24,I10)' ) "Coefficients at MD step ", mdstep
    max_pr = 0
    do is = 1, nspec
      max_pr = max( max_pr, noprims(is) )
    enddo

    allocate( contracts(max_pr) )
    contracts(:) = 0.0_dp

    do ia = 1, na_u
      is = isa(ia)

      do io = 1, nofis(is)
        wfmt = '('
        do ipr = 1, noprims(is)
          contracts(ipr) = cont_coef( ia, io, ipr )
          wfmt = trim(wfmt)//'F9.5,'
        enddo
        wfmt = trim(wfmt)//'1x)'
        write( traj_uid, wfmt ) contracts( 1:noprims(is) )

      enddo
    enddo

    deallocate( contracts )
  end subroutine write_coef_traj

  subroutine close_coef_traj( )
    !! Finishes the coefficient trajectory file.
    use m_io    , only : io_close
    use parallel, only : IOnode

    implicit none

    if ( .not. print_coef_traj ) return
    if ( .not. IOnode ) return

    write( traj_uid, '(A)' ) "End of coefficient trajectory"
    call io_close( traj_uid )
  end subroutine close_coef_traj
end module contract_coefio_m
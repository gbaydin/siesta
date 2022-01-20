module qmmm_structure
  !! This module contains the data structure for MM atoms, or, more
  !! correctly, point charges, including also the forces acting over
  !! said charges.
  use precision, only : dp

  implicit none

  type(mm_struct_t), public :: mm_charges
    !! The main structure containing all partial charges information.

  private
  type mm_struct_t
    integer :: n = 0
      !! Total number of classical point charges.
    real(dp), pointer :: r(:,:) => null()
      !! XYZ positions of said charges.
    real(dp), pointer :: pc(:)  => null()
      !! The value of the partial charge in e-.
    real(dp), pointer :: f(:,:) => null()
      !! The forces acting over said charges.
  contains
    procedure :: receive_rpc => read_rpc
    procedure :: send_forces => write_forces
  end type mm_struct_t

contains

  subroutine read_rpc( this )
    !! Reads the total number of partial charges, their positions
    !! and their charge values from the fdf file. Also allocates
    !! arrays.
    !!
    !! Input coordinates must be in Bohr and charges in e-.
    use alloc    , only : de_alloc, re_alloc
    use fdf      , only : block_fdf, parsed_line, fdf_bline , fdf_block, &
                          fdf_block_linecount   , fdf_bmatch, fdf_breals
    use m_io     , only : io_getout
    use parallel , only : IOnode
    use precision, only : dp

    implicit none
    type(mm_struct_t), intent(out) :: this
      !! The structure containing MM information.

    integer                    :: iCrg, stdOut
    type(block_fdf)            :: bfdf
    type(parsed_line), pointer :: pline

    if ( associated(this%r)  ) call de_alloc( this%r, 'r' , 'read_rpc' )
    if ( associated(this%f)  ) call de_alloc( this%f, 'f' , 'read_rpc' )
    if ( associated(this%pc) ) call de_alloc( this%r, 'pc', 'read_rpc' )
    nullify( this%r, this%f, this%pc )

    ! Counts the number of partial charges found.
    this%n = 0
    if ( fdf_block( 'PartialCharges', bfdf ) ) then
      this%n = fdf_block_linecount( 'PartialCharges', 'rrrr' )
    endif

    call io_getout( stdOut )
    if ( this%n < 1 ) then
      if ( IOnode ) &
        write( stdOut,'(A)' ) 'WARNING: QM/MM calculation requested '//&
                              'but no partial charges found.'
      return
    endif
    if ( IOnode ) &
      write( stdOut,'(A31,I7,A16)' ) 'Running QM/MM calculation with ',&
                                     this%n, 'partial charges.'

    ! Allocates and initalises arrays to zero.
    call re_alloc( this%r , 1, 3, 1, this%n, 'r' , 'read_rpc' )
    call re_alloc( this%f , 1, 3, 1, this%n, 'f' , 'read_rpc' )
    call re_alloc( this%pc,       1, this%n, 'pc', 'read_rpc' )

    this%r(:,:) = 0.0_dp
    this%f(:,:) = 0.0_dp
    this%pc(:)  = 0.0_dp

    iCrg = 0
    do while( fdf_bline( bfdf, pline ) )
      if ( .not. fdf_bmatch( pline, 'rrrr' ) ) cycle

      iCrg = iCrg +1
      if ( iCrg > this%n ) &
        call die( 'Error while reading PartialCharges block.' )

      this%r(1,iCrg) = fdf_breals( pline, 1 )
      this%r(2,iCrg) = fdf_breals( pline, 2 )
      this%r(3,iCrg) = fdf_breals( pline, 3 )
      this%pc(iCrg)  = fdf_breals( pline, 4 )
    enddo
  end subroutine read_rpc

  subroutine write_forces( this )
    !! Writes forces acting over partial charges to an output file.
    use m_io, only : io_assign, io_close

    implicit none
    type(mm_struct_t), intent(in) :: this
      !! The structure containing MM information.

    integer :: funit, iCrg

    if ( this%n < 1 ) return

    call io_assign( funit )
    call open( unit = funit, name = 'siesta.pcforces')

    do iCrg = 1, this%n
      write( funit, '(F14.7,F14.7,F14.7)') &
        this%f(1,iCrg), this%f(2,iCrg), this%f(3,iCrg)
    enddo

    call io_close( funit )
  end subroutine write_forces

end module qmmm_structure
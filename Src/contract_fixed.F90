! 
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module contract_fixed
  !! This module contains everything related to "freezing" contraction
  !! coefficients for a given atom.
  implicit none
  public :: is_contraction_fixed
  public :: is_any_fixed
  public :: contract_fixed_init
  public :: contract_fixed_fin

  private
  logical, pointer, public :: is_atom_fixed(:)
    !! Array indicating whether a given atom has its contraction coefficients
    !! frozen.
  logical                  :: have_fixed_coefficients = .false.
    !! Indicates if the current simulation has any coefficient fixed.

contains

  function is_contraction_fixed( ia ) result( isIt )
    !! Returns true if we have contraction coefficients fixed for atom ia.
    implicit none
    integer, intent(in) :: ia
      !! Current atom to check.
    logical             :: isIt 

    isIt = .false.
    if ( have_fixed_coefficients ) isIt = is_atom_fixed(ia)
  end function is_contraction_fixed

  function is_any_fixed( ) result( isIt )
    !! Returns true if we have any atoms' contraction coefficients fixed.
    implicit none
    logical :: isIt
    isIt = have_fixed_coefficients
  end function is_any_fixed

  subroutine contract_fixed_init( na , isa , iza )
    !! Allocates arrays and reads input options.
    use alloc    , only : re_alloc, de_alloc
    use atmfuncs , only : iscontracted
    use fdf      , only : fdf_block, fdf_bline, fdf_bnames, fdf_bnnames, &
                          block_fdf, leqi, parsed_line
    use m_region , only : tRgn, rgn_delete
    use parallel , only : IONode

    implicit none
    integer, intent(in) :: na
      !! Number of atoms in unit cell.
    integer, intent(in) :: isa(na)
      !! Atom species index.
    integer, intent(in) :: iza(na)
      !! Atomic number for a given atom.

    ! Internal variables
    character(len=20)          :: namec
    integer                    :: iat
    logical                    :: none_fixed
    type(block_fdf)            :: bfdf
    type(parsed_line), pointer :: pline
    type(tRgn)                 :: current_selection

    ! We allocate the array that will indicate if the atom's contraction
    ! coefficients are locked or not.
    nullify( is_atom_fixed )
    call re_alloc( is_atom_fixed, 1, na, 'is_atom_fixed', 'contract_fixed_init' )

    ! If any of the atom species are NOT contracted, those are considered fixed.
    do iat = 1, na
      if ( .not. iscontracted( isa(iat) ) ) is_atom_fixed = .true.
    enddo

    ! Look for constraints data block, we also allow another 
    ! constraint block
    if ( fdf_block( 'Basis.Contraction.Fix', bfdf ) ) then
      ! First read in number of fixed atom lists.
      do while ( fdf_bline(bfdf, pline) )

        ! If no names exists, we have no line
        if ( fdf_bnnames( pline ) == 0 ) cycle
        namec = fdf_bnames( pline, 1 )
        
        if ( leqi(namec, 'atom') ) then

          ! Create a list of atoms from this line
          call fix_brange( pline, current_selection, na )

          do iat = 1, current_selection%n
            is_atom_fixed( current_selection%r(iat) ) = .true.
          enddo

        else if ( leqi(namec, 'species-i' ) .or. leqi( namec, 'Z' ) ) then
          ! Create a list of atoms from this line.
          ! Note that fix_brange also removes duplicates
          call fix_brange( pline, current_selection, 10000 )

          ! Loop through and allocate the correct atoms
          if ( leqi( namec,'species-i' ) ) then
            do iat = 1, na
              if ( any( isa(iat) == current_selection%r ) ) &
                  is_atom_fixed( iat ) = .true. 
            enddo

          elseif ( leqi(namec,'Z') ) then
            do iat = 1, na
              if ( any( iza(iat) == current_selection%r ) ) &
                  is_atom_fixed( iat ) = .true. 
            enddo

          endif
        elseif ( IONode ) then          
          write(*,'(2A)') &
            'WARNING: Skipping unrecognized fixed atom list ', trim(namec)
        endif

        call rgn_delete( current_selection )
      enddo
    endif

    none_fixed = .true.
    do iat = 1, na
      if ( is_atom_fixed(iat) ) then
        none_fixed = .false.
        exit
      endif
    enddo

    if ( none_fixed ) then
      call de_alloc( is_atom_fixed, 'is_atom_fixed', 'contract_fixed_init' )
      return
    endif

    have_fixed_coefficients = .true.
  end subroutine contract_fixed_init

  subroutine contract_fixed_fin( )
    !! Deallocates the module array.
    use alloc, only : de_alloc
    implicit none

    call de_alloc( is_atom_fixed, 'is_atom_fixed', 'contract_fixed_fin' )
  end subroutine contract_fixed_fin

  subroutine fix_brange( pline, region, na )
    !! Parses an input line to get which atoms are frozen.
    use fdf      , only : fdf_bnames, fdf_bnnames, leqi, parsed_line
    use fdf_extra, only : fdf_brange
    use m_region , only : tRgn, rgn_range, rgn_uniq, rgn_sort, &
                          rgn_pop, rgn_pivot

    implicit none
    integer                   , intent(in)    :: na
      !! Maximum number of atoms in current range.
    type(parsed_line), pointer, intent(inout) :: pline
      !! Input line.
    type(tRgn)                , intent(inout) :: region
      !! Region data contaiing the selected atoms.
    
    integer           :: indx
    character(len=20) :: opt

    ! If the number of names in this region is more than 1
    ! it could be an "all" designation
    opt = 'none'
    if ( fdf_bnnames(pline) >= 2 ) opt = fdf_bnames(pline,2)
      
    if ( leqi( opt, 'all' ) ) then
      call rgn_range( region, 1, na )
      return
    endif

    ! Get entire range ( from -na to 2 * na )
    ! we allow both negative and positive wrap-arounds
    ! (limit of one wrap-around)
    call fdf_brange( pline, region, 1, na )

    ! This removes duplicates, then sorts it
    call rgn_uniq( region )
    call rgn_sort( region )

    ! Remove zero
    indx = rgn_pivot( region, 0 )
    if ( indx > 0 ) indx = rgn_pop( region, idx = indx )
  end subroutine fix_brange

end module contract_fixed

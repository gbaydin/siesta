module reinsert_atoms_m
  !! Subroutines used to deal with the PBC
  implicit none
  public :: reinserting_atoms_in_box

contains

  subroutine reinserting_atoms_in_box( lattice_type, natot, na_qm, nac, &
                                       mm_atoms, rclas, is_atom_blocked, cell )
    use mm_topology, only : mm_atom_t
    use qmmm_pbc   , only : reccel
    use precision  , only : dp

    implicit none
    character, intent(in)    :: lattice_type
    integer  , intent(in)    :: natot
    integer  , intent(in)    :: na_qm
    integer  , intent(in)    :: nac
    integer  , intent(in)    :: is_atom_blocked(natot)
    real(dp) , intent(inout) :: rclas(3,natot)
    real(dp) , intent(in)    :: cell(3,3)

    type(mm_atom_t) :: mm_atoms(nac)
    integer  :: iCrd, iat, jWat, kCrd, nk, shift
    real(dp) :: rnk, kcell(3,3)


    iat = 0
    shift = 0

    if ( lattice_type == 'D' ) then
      do
        iat = iat + shift +1
        shift = 0

        if ( iat > natot ) exit
        if ( is_atom_blocked(iat) == 1) cycle

        if ( iat > na_qm ) then
          if ( mm_atoms(iat-na_qm)%aaname == 'HOH' ) shift = 2
        endif

         do iCrd = 1, 3
           if ( rclas(iCrd,iat) < 0.0_dp ) then
             do jWat = 0, shift
               rclas(iCrd,iat+jWat) = rclas(iCrd,iat+jWat) + cell(iCrd,iCrd)
             enddo
           elseif ( rclas(iCrd,iat) > cell(iCrd,iCrd) ) then
             do jWat = 0, shift
               rclas(iCrd,iat+jWat) = rclas(iCrd,iat+jWat) - cell(iCrd,iCrd)
             enddo
           endif
         enddo
      enddo

    else
      call reccel( 3, cell, kcell, 0 )

      do
        iat = iat + shift +1
        if ( iat > natot ) exit
        shift = 0

        if ( iat > na_qm ) then
          if ( mm_atoms(iat-na_qm)%aaname == 'HOH' ) shift = 2
        endif

        do kCrd = 1, 3
          rnk = 0.0_dp

          ! Here it is assumed that kcell is the matrix, whose rows are
          ! the reciprocal vectors without 2*pi factor.
          do iCrd = 1, 3
            rnk = rnk + rclas(kCrd,iat) * kcell(iCrd,kCrd)
          enddo

          if ( rnk >= 0.0_dp ) then
            nk = INT(rnk)
          else
            nk = NINT(rnk-0.5_dp)
          endif

          if ( nk /= 0 ) then
            do jWat = 0, shift
            do iCrd = 1, 3
              rclas(kCrd,iat+jWat) = rclas(kCrd,iat+jWat) - cell(iCrd,kCrd) * nk
            enddo
            enddo
          endif
        enddo
      enddo
    endif
  end subroutine reinserting_atoms_in_box

end module reinsert_atoms_m
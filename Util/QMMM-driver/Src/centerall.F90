module center_all
  !! This module contains routines to center the QM system in the cell.
  implicit none
  public :: centermol
  public :: centerdyn
contains

  subroutine centermol( na_qm, rclas, ucell, natot )
    !! Centers quantum subsystem inside the cell.
    use precision, only: dp

    implicit none
    integer , intent(in)    :: na_qm
      !! Number of QM atoms.
    integer , intent(in)    :: natot
      !! Total QM+MM atoms.
    real(dp), intent(in)    :: ucell(3,3)
      !! Cell vectors.
    real(dp), intent(inout) :: rclas(3,natot)
      !! Postions of atoms.

    integer  :: iAtom, iCrd
    real(dp) :: d0(3), min_r(3), max_r(3), delta(3)

    d0(:)      = 0.0_dp
    min_r(1:3) = rclas(1:3,1)
    max_r(1:3) = rclas(1:3,1)

    do iAtom = 1, na_qm
    do iCrd  = 1, 3
      if ( rclas(iCrd,iAtom) > max_r(iCrd) ) max_r(iCrd) = rclas(iCrd,iAtom)
      if ( rclas(iCrd,iAtom) < min_r(iCrd) ) min_r(iCrd) = rclas(iCrd,iAtom)
    enddo
    enddo

    do iCrd = 1, 3
      delta(iCrd) = max_r(iCrd) - min_r(iCrd)
      d0(iCrd)    = ( ucell(iCrd,iCrd) - delta(iCrd) ) * 0.5_dp
    enddo

    do iAtom = 1, natot
      rclas(1:3,iAtom) = rclas(1:3,iAtom) - min_r(1:3) + d0(1:3)
    enddo

    write(6,'(/a)') 'qmmm centermol: System centered in cell.'

  end subroutine centermol

  subroutine centerdyn( na_qm, rclas, ucell, natot)
    !! Subroutine called in each dynamic step to recenter the quantum subsystem
    !! inside the cell when the dynamics drives it near a border.
    use precision, only: dp

    implicit none
    integer , intent(in)    :: na_qm
      !! Number of QM atoms.
    integer , intent(in)    :: natot
      !! Total QM+MM atoms.
    real(dp), intent(in)    :: ucell(3,3)
      !! Cell vectors.
    real(dp), intent(inout) :: rclas(3,natot)
      !! Postions of atoms.

    integer  :: iAtom, iCrd
    real(dp) :: d0(3), min_r(3), max_r(3), delta(3), lbord, dbord(3)
    logical  :: ctr

    d0(:)    = 0.0_dp
    dbord(:) = 0.0_dp
    lbord    = 2.0_dp
    ctr      = .false.

    min_r(1:3) = rclas(1:3,1)
    max_r(1:3) = rclas(1:3,1)

    do iAtom = 1, na_qm
    do iCrd  = 1, 3
      if ( rclas(iCrd,iAtom) > max_r(iCrd) ) max_r(iCrd) = rclas(iCrd,iAtom)
      if ( rclas(iCrd,iAtom) < min_r(iCrd) ) min_r(iCrd) = rclas(iCrd,iAtom)
    enddo
    enddo

    do iCrd = 1, 3
      dbord(iCrd) = ucell(iCrd,iCrd) - max_r(iCrd)
      if ( (min_r(iCrd) < lbord) .or. (dbord(iCrd) < lbord) ) ctr=.true.
    enddo

    if ( .not. ctr ) return

    write(6,'(/a)') 'centerdyn: System centered in cell.'
    do iCrd = 1, 3

      delta(iCrd) = max_r(iCrd) - min_r(iCrd)
      d0(iCrd)    = ( ucell(iCrd,iCrd) - delta(iCrd) ) * 0.5_dp

      if ( d0(iCrd) < lbord ) &
        write(6,'(/a)') 'centerdyn: QM atoms too close to cell border.'
    enddo

    do iAtom = 1, natot
      rclas(1:3,iAtom) = rclas(1:3,iAtom) - min_r(1:3) + d0(1:3)
    enddo
  end subroutine centerdyn
end module center_all
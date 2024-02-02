module assign_qmmm
  !! This module contains a single routine that assings masses and species
  !! to all atoms.

  implicit none
  public :: assign_atoms
contains

  subroutine assign_atoms( na_qm, na_mm, mm_atoms, qm_atoms, izs, masst )
    !! Subroutine that assigns masses (masst) and atomic symbols (sym).
    use m_qmmm_fdf    , only : fdf_block_qmmm
    use mm_topology   , only : mm_atom_t, qm_atom_t
    use periodic_table, only : ATMASS, SYMBOL
    use precision     , only : dp
    use sys           , only : die

    implicit none
    integer         , intent(in)  :: na_qm
      !! Number of QM atoms.
    integer         , intent(in)  :: na_mm
      !! Number of MM atoms.
    type(mm_atom_t) , intent(in)  :: mm_atoms(na_mm)
      !! MM atom names.
    type(qm_atom_t) , intent(in)  :: qm_atoms(na_qm)
      !! QM atomic numbers.
    integer         , intent(out) :: izs(na_qm+na_mm)
      !! Atomic numbers of all QM+MM atoms.
    real(dp)        , intent(out) :: masst(na_qm+na_mm)
      !! Atomic masses of all QM+MM atoms.

    integer          :: iatom, katom, iu, ios
    real(dp)         :: mass
    character(len=1) :: atn1
    character(len=2) :: atn2, name
    character(len=4) :: atn4

    character(len=2), allocatable :: sym(:)

    allocate( sym( na_qm+na_mm ) )
    masst = 0.0_dp
    izs   = 0
    ! Atoms in the QM region.
    do iatom = 1, na_qm
      masst(iatom) = ATMASS( qm_atoms(iatom)%z )
      sym(iatom)   = SYMBOL( qm_atoms(iatom)%z )
      if ( abs(masst(iatom)) < 1.0d-10 ) &
        call die( "qmmm assign: There are QM atoms without mass." )
    enddo
    izs(1:na_qm) = qm_atoms(1:na_qm)%z

    ! Atoms in the MM region.
    katom        = na_qm +1
    do iatom = 1, na_mm
      atn4 = mm_atoms(iatom)%atname
      atn1 = atn4(1:1)
      atn2 = atn4(1:2)

      if ( atn1 == 'H'  ) izs(katom) =  1 ; if ( atn2 == 'He' ) izs(katom) =  2
      if ( atn2 == 'Li' ) izs(katom) =  3 ; if ( atn2 == 'Be' ) izs(katom) =  4
      if ( atn1 == 'B'  ) izs(katom) =  5 ; if ( atn1 == 'C'  ) izs(katom) =  6
      if ( atn1 == 'N'  ) izs(katom) =  7 ; if ( atn1 == 'O'  ) izs(katom) =  8
      if ( atn1 == 'F'  ) izs(katom) =  9 ; if ( atn2 == 'Ne' ) izs(katom) = 10
      if ( atn2 == 'Na' ) izs(katom) = 11 ; if ( atn2 == 'Mg' ) izs(katom) = 12
      if ( atn2 == 'Al' ) izs(katom) = 13 ; if ( atn2 == 'Si' ) izs(katom) = 14
      if ( atn1 == 'P'  ) izs(katom) = 15 ; if ( atn1 == 'S'  ) izs(katom) = 16
      if ( atn2 == 'Cl' ) izs(katom) = 17 ; if ( atn2 == 'Ar' ) izs(katom) = 18
      if ( atn1 == 'K'  ) izs(katom) = 19 ; if ( atn2 == 'Ca' ) izs(katom) = 20
      if ( atn2 == 'Sc' ) izs(katom) = 21 ; if ( atn2 == 'Ti' ) izs(katom) = 22
      if ( atn1 == 'V'  ) izs(katom) = 23 ; if ( atn2 == 'Cr' ) izs(katom) = 24
      if ( atn2 == 'Mn' ) izs(katom) = 25 ; if ( atn2 == 'Fe' ) izs(katom) = 26
      if ( atn2 == 'Co' ) izs(katom) = 27 ; if ( atn2 == 'Ni' ) izs(katom) = 28
      if ( atn2 == 'Cu' ) izs(katom) = 29 ; if ( atn2 == 'Zn' ) izs(katom) = 30
      if ( atn2 == 'Ga' ) izs(katom) = 31 ; if ( atn2 == 'Ge' ) izs(katom) = 32
      if ( atn2 == 'As' ) izs(katom) = 33 ; if ( atn2 == 'Se' ) izs(katom) = 34
      if ( atn2 == 'Br' ) izs(katom) = 35 ; if ( atn2 == 'Kr' ) izs(katom) = 36
      if ( atn2 == 'Rb' ) izs(katom) = 37 ; if ( atn2 == 'Sr' ) izs(katom) = 38
      if ( atn1 == 'Y'  ) izs(katom) = 39 ; if ( atn2 == 'Zr' ) izs(katom) = 40
      if ( atn2 == 'Nb' ) izs(katom) = 41 ; if ( atn2 == 'Mo' ) izs(katom) = 42
      if ( atn2 == 'Tc' ) izs(katom) = 43 ; if ( atn2 == 'Ru' ) izs(katom) = 44
      if ( atn2 == 'Rh' ) izs(katom) = 45 ; if ( atn2 == 'Pd' ) izs(katom) = 46
      if ( atn2 == 'Ag' ) izs(katom) = 47 ; if ( atn2 == 'Cd' ) izs(katom) = 48
      if ( atn2 == 'In' ) izs(katom) = 49 ; if ( atn2 == 'Sn' ) izs(katom) = 50
      if ( atn2 == 'Sb' ) izs(katom) = 51 ; if ( atn2 == 'Te' ) izs(katom) = 52
      if ( atn1 == 'I'  ) izs(katom) = 53 ; if ( atn2 == 'Xe' ) izs(katom) = 54
      if ( atn2 == 'Cs' ) izs(katom) = 55 ; if ( atn2 == 'Ba' ) izs(katom) = 56
      if ( atn2 == 'La' ) izs(katom) = 57 ; if ( atn2 == 'Ce' ) izs(katom) = 58
      if ( atn2 == 'Pr' ) izs(katom) = 59 ; if ( atn2 == 'Nd' ) izs(katom) = 60
      if ( atn2 == 'Pm' ) izs(katom) = 61 ; if ( atn2 == 'Sm' ) izs(katom) = 62
      if ( atn2 == 'Eu' ) izs(katom) = 63 ; if ( atn2 == 'Gd' ) izs(katom) = 64
      if ( atn2 == 'Tb' ) izs(katom) = 65 ; if ( atn2 == 'Dy' ) izs(katom) = 66
      if ( atn2 == 'Ho' ) izs(katom) = 67 ; if ( atn2 == 'Er' ) izs(katom) = 68
      if ( atn2 == 'Tm' ) izs(katom) = 69 ; if ( atn2 == 'Yb' ) izs(katom) = 70
      if ( atn2 == 'Lu' ) izs(katom) = 71 ; if ( atn2 == 'Hf' ) izs(katom) = 72
      if ( atn2 == 'Ta' ) izs(katom) = 73 ; if ( atn1 == 'W'  ) izs(katom) = 74
      if ( atn2 == 'Re' ) izs(katom) = 75 ; if ( atn2 == 'Os' ) izs(katom) = 76
      if ( atn2 == 'Ir' ) izs(katom) = 77 ; if ( atn2 == 'Pt' ) izs(katom) = 78
      if ( atn2 == 'Au' ) izs(katom) = 79 ; if ( atn2 == 'Hg' ) izs(katom) = 80
      if ( atn2 == 'Tl' ) izs(katom) = 81 ; if ( atn2 == 'Pb' ) izs(katom) = 82
      if ( atn2 == 'Bi' ) izs(katom) = 83 ; if ( atn2 == 'Po' ) izs(katom) = 84
      if ( atn2 == 'At' ) izs(katom) = 85 ; if ( atn2 == 'Rn' ) izs(katom) = 86
      if ( atn2 == 'Fr' ) izs(katom) = 87 ; if ( atn2 == 'Ra' ) izs(katom) = 88
      if ( atn2 == 'Ac' ) izs(katom) = 89 ; if ( atn2 == 'Th' ) izs(katom) = 90
      if ( atn2 == 'Pa' ) izs(katom) = 91 ; if ( atn1 == 'U'  ) izs(katom) = 92
      if ( atn2 == 'Np' ) izs(katom) = 93 ; if ( atn2 == 'Pu' ) izs(katom) = 94

      if ( izs(katom) == 0 ) &
        call die( "qmmm assign: There are MM atoms without atomic number." )

      masst(katom) = ATMASS( izs(katom) )
      sym(katom)   = SYMBOL( izs(katom) )

      if ( abs(masst(katom)) < 1.0d-10 ) &
        call die( "qmmm assign: There are MM atoms without mass." )
      katom = katom +1
    enddo

    ! Read atomic masses of different atoms from fdf block
    if ( fdf_block_qmmm( 'NewMasses', iu ) ) then
      ! This is a very basic fdf block reading, it should be updated for
      ! newer versions of SIESTA block reading.
      do while (.true.)
        read( iu, '(A2)', advance = 'no', iostat = ios ) name
        if ( ios /= 0 ) &
          call die("qmmm assign: Problem reading name from 'NewMasses' block.")

        if ( (name == '%e') .or. (name == '%E') ) exit
        read( iu, *, iostat = ios ) mass
        if ( ios /= 0 ) &
          call die("qmmm assign: Problem reading mass from 'NewMasses' block.")

        write(6,"(/,a, A2, a, f6.2)") "qmmm assign: Read atomic mass of:  ", &
                                      name, "as", mass
        ! Assigns new masses
        do iatom = 1, na_qm + na_mm
          if ( name == sym(iatom) ) masst(iatom) = mass
        enddo
      enddo
    endif

    deallocate( sym )
    return
  end subroutine assign_atoms
end module assign_qmmm
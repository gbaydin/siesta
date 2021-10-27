!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
      MODULE LISTSC_MODULE

      implicit none

      private
      public :: LISTSC_INIT, LISTSC, LISTSC_RESET

      integer, pointer, save :: IND1(:) => null()
      integer, pointer, save :: IND2(:) => null()

      ! For primitives
      public :: LISTSC_INIT_PR, LISTSC_PR
      integer, pointer, save :: IND1PR(:) => null()
      integer, pointer, save :: IND2PR(:) => null()

      CONTAINS

      SUBROUTINE LISTSC_INIT( NSC, NUO )
      use alloc, only: re_alloc

C *********************************************************************
C Initializes listsc.
C Written by J.M.Soler, July 1999
C ************** INPUT ************************************************
C INTEGER NSC(3) : Number of cells in each supercell direction:
C                    SuperCell(ix,i) = CELL(ix,i) * NSC(i)
C INTEGER NUO    : Number of orbitals in unit cell
C *********************************************************************

      IMPLICIT NONE

      integer, intent(in)   :: nsc(3)
      integer, intent(in)   :: nuo

      INTEGER I1, I2, I3, IC, J1, J2, J3, JC,
     .        KUO, LASTIO, LASTJO, NCELLS, NO
      NCELLS = NSC(1) * NSC(2) * NSC(3)
      NO = NUO * NCELLS

      call re_alloc(IND1,1,8*NO,name="ind1",routine="listsc_init")
      call re_alloc(IND2,1,NO,name="ind2",routine="listsc_init")

C     Loop on unit cells of an extended supercell
C     (twice as large in each direction)
      DO J3 = 0,2*NSC(3)-1
      DO J2 = 0,2*NSC(2)-1
      DO J1 = 0,2*NSC(1)-1

C       I1,I2,I3 fold the extended supercell into the normal supercell
        I1 = MOD(J1,NSC(1))
        I2 = MOD(J2,NSC(2))
        I3 = MOD(J3,NSC(3))

C       IC,JC are the cell indexes in the normal and extended supercells
        IC = I1 +   NSC(1)*I2 +   NSC(1)*NSC(2)*I3
        JC = J1 + 2*NSC(1)*J2 + 4*NSC(1)*NSC(2)*J3

C       LASTIO,LASTJO are the indexes of last orbitals of
C       previous unit cells
        LASTIO = IC * NUO
        LASTJO = JC * NUO

C       IND1 folds the extended supercell onto the single supercell
        DO KUO = 1,NUO
          IND1(LASTJO+KUO) = LASTIO + KUO
        ENDDO

C       IND2 inserts the single supercell into the extended supercell
        IF (I1.EQ.J1 .AND. I2.EQ.J2 .AND. I3.EQ.J3) THEN
          DO KUO = 1,NUO
            IND2(LASTIO+KUO) = LASTJO + KUO
          ENDDO
        ENDIF

      ENDDO
      ENDDO
      ENDDO
      END SUBROUTINE LISTSC_INIT


      ! Reset the arrays allocated by LISTSC_INIT
      subroutine LISTSC_RESET()

      use alloc, only: de_alloc

      call de_alloc(IND1,name="ind1",routine="listsc_init")
      call de_alloc(IND2,name="ind2",routine="listsc_init")

      if (associated(IND1PR))
     & call de_alloc(IND1PR,name="ind1pr",routine="listsc_init")
      if (associated(IND2PR))
     & call de_alloc(IND2PR,name="ind2pr",routine="listsc_init")

      end subroutine

      FUNCTION LISTSC( IO, IUO, JUO )
C *********************************************************************
C Translates a listed neighbour from unit cell to supercell
C Written by J.M.Soler, July 1999
C ************** INPUT ************************************************
C INTEGER IO  : Orbital index
C INTEGER IUO : Orbital within unit cell equivalent to IO
C INTEGER JUO : A neighbor orbital of IUO (not necessarily in unit cell)
C ************** OUTPUT ***********************************************
C INTEGER LISTSC : Orbital, equivalent to JUO, which is related to IO
C                  exactly as JUO is related to IUO
C ************** BEHAVIOR *********************************************
C Subroutine LISTSC_INIT must be called once before any call to LISTSC,
C   and it must be called again if NSC or NUO change.
C Arguments must be positive and IO.LE.NO, IUO.LE.NUO, JUO.LE.NO. This
C   is NOT checked, and a core dump is likely if not true.
C *********************************************************************

      IMPLICIT NONE

      integer listsc
      INTEGER, intent(in) ::  IO, IUO, JUO

      LISTSC = IND1( IND2(IO) + IND2(JUO) - IND2(IUO) )

      END FUNCTION LISTSC

      SUBROUTINE LISTSC_INIT_PR( NSC, NUPR )
      use alloc, only: re_alloc

C *********************************************************************
C Initializes listsc for primitive orbitals. Copied from listsc_init.
C ************** INPUT ************************************************
C INTEGER NSC(3) : Number of cells in each supercell direction:
C                    SuperCell(ix,i) = CELL(ix,i) * NSC(i)
C INTEGER NUPR    : Number of primitive orbitals in unit cell
C *********************************************************************
      IMPLICIT NONE

      integer, intent(in)   :: nsc(3)
      integer, intent(in)   :: NUPR

      INTEGER I1, I2, I3, IC, J1, J2, J3, JC,
     .        KUO, LASTIO, LASTJO, NCELLS, NO
      NCELLS = NSC(1) * NSC(2) * NSC(3)
      NO = NUPR * NCELLS

      call re_alloc(IND1PR,1,8*NO,name="ind1PR",routine="listsc_init")
      call re_alloc(IND2PR,1,NO,name="ind2PR",routine="listsc_init")

C     Loop on unit cells of an extended supercell
C     (twice as large in each direction)
      DO J3 = 0,2*NSC(3)-1
      DO J2 = 0,2*NSC(2)-1
      DO J1 = 0,2*NSC(1)-1

C       I1,I2,I3 fold the extended supercell into the normal supercell
        I1 = MOD(J1,NSC(1))
        I2 = MOD(J2,NSC(2))
        I3 = MOD(J3,NSC(3))

C       IC,JC are the cell indexes in the normal and extended supercells
        IC = I1 +   NSC(1)*I2 +   NSC(1)*NSC(2)*I3
        JC = J1 + 2*NSC(1)*J2 + 4*NSC(1)*NSC(2)*J3

C       LASTIO,LASTJO are the indexes of last orbitals of
C       previous unit cells
        LASTIO = IC * NUPR
        LASTJO = JC * NUPR

C       IND1PR folds the extended supercell onto the single supercell
        DO KUO = 1,NUPR
          IND1PR(LASTJO+KUO) = LASTIO + KUO
        ENDDO

C       IND2PR inserts the single supercell into the extended supercell
        IF (I1.EQ.J1 .AND. I2.EQ.J2 .AND. I3.EQ.J3) THEN
          DO KUO = 1,NUPR
            IND2PR(LASTIO+KUO) = LASTJO + KUO
          ENDDO
        ENDIF

      ENDDO
      ENDDO
      ENDDO
      END SUBROUTINE LISTSC_INIT_PR


      FUNCTION LISTSC_PR( IPR, IUPR, JUPR )
C *********************************************************************
C Translates a listed neighbour from unit cell to supercell, in the
C case of primitive orbitals. Copied from LISTSC.
C ************** INPUT ************************************************
C INTEGER IPR : Orbital index
C INTEGER IUPR: Orbital within unit cell equivalent to IO
C INTEGER JUPR: A neighbor orbital of IUPR (not necessarily in unit cell)
C ************** OUTPUT ***********************************************
C INTEGER LISTSC : Orbital, equivalent to JUPR, which is related to IPR
C                  exactly as JUPR is related to IUPR
C *********************************************************************

      IMPLICIT NONE

      integer LISTSC_PR
      INTEGER, intent(in) ::  IPR, IUPR, JUPR

      LISTSC_PR = IND1PR( IND2PR(IPR) + IND2PR(JUPR) - IND2PR(IUPR) )

      END FUNCTION LISTSC_PR
      END MODULE LISTSC_MODULE

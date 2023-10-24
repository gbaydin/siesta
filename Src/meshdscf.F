!
! Copyright (C) 1996-2022	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
      module meshdscf
C
C Stores quantities that are connected with Dscf in mesh local
C form when data is distributed for parallel execution
C
      use precision, only: dp
      implicit none

C ----------------------------------------------------------------------
C Dscf related variables for parallel distributed form
C ----------------------------------------------------------------------
C integer listdl(sum(numdl))           : List of non-zero elements in
C                                      : a row of DscfL
C integer listdlptr(nrowsDscfL)        : Pointer to row in listdl
C integer NeedDscfL(nuotot)            : Pointer as to whether a row of
C                                      : Dscf is needed in DscfL
C integer nrowsDscfL                   : Number of rows of DscfL
C integer numdl(nrowsDscfL)            : Number of non-zero elements in
C                                      : a row of DscfL
C real(dp)  DscfL(maxndl,nrowsDscfL)     : Local copy of Dscf elements
C                                      : needed for the local mesh
C ----------------------------------------------------------------------
      integer, public            :: nrowsDscfL
      integer,  pointer, public  :: listdl(:), listdlptr(:),
     $                              NeedDscfL(:), numdl(:)
      real(dp), pointer, public  :: DscfL(:,:)
      logical           :: first_time = .true.

      public ::  matrixOtoM, matrixMtoO, matrixMtoOC
      public ::  resetDscfPointers
      public ::  CreateLocalDscfPointers

      private

      CONTAINS

      subroutine resetDscfPointers( )
      use alloc, only : de_alloc
      use m_dscfComm, only: resetdscfComm
      implicit none
      call resetdscfComm( )
      call de_alloc( listdl,    'listdl',    'meshdscf' )
      call de_alloc( listdlptr, 'listdlptr', 'meshdscf' )
      call de_alloc( NeedDscfL, 'NeedDscfL', 'meshdscf' )
      call de_alloc( numdl,     'numdl',     'meshdscf' )
      call de_alloc( DscfL,     'DscfL',     'meshdscf' )
      end subroutine resetDscfPointers

      subroutine CreateLocalDscfPointers( nmpl, nuotot, numd,
     &                                    listdptr, listd )
C
C Calculates the values of the orbitals at the mesh points
C
C Update: Computes the communications needed to move data ordered
C by orbitals to data ordered by mesh (function dscfComm). All-to-all
C communications has been substituted by point-to-point communications.
C Written by Rogeli Grima (BSC) Dec.2007
C
C ----------------------------------------------------------------------
C Input :
C ----------------------------------------------------------------------
C integer nmpl          : Number of mesh points in unit cell locally
C integer nuotot        : Total number of basis orbitals in unit cell
C integer numd(nuo)     : Number of nonzero density-matrix
C                       : elements for each matrix row
C integer listdptr(nuo) : Pointer to start of rows of density-matrix
C integer listd(maxnh)  : Nonzero-density-matrix-element column
C                       : indexes for each matrix row
C ----------------------------------------------------------------------
C Output :
C ----------------------------------------------------------------------
C All output quantities are in the module meshdscf
C ----------------------------------------------------------------------

C
C Modules
C
      use atomlist,     only : indxuo
      use meshphi,      only : endpht, lstpht
      use parallel,     only : Node, Nodes
      use parallelsubs, only : GlobalToLocalOrb, WhichNodeOrb
      use precision
      use alloc
      use m_dscfComm,   only : dscfcomm, CommWaitRcv, CommWaitSnd,
     &                         DCtotal, DCmaxnd, DCncom, DCpid,
     &                         DCsnd, DCrcv, DCreq,
     &                         DCinvp, DCself, DCrce, DCsne

#ifdef MPI
      use mpi_siesta
#endif
      implicit none
C
C Passed arguments
C
      integer, intent(in) :: nmpl
      integer, intent(in) :: nuotot
      integer, intent(in) :: numd(*)
      integer, intent(in) :: listdptr(*)
      integer, intent(in) :: listd(*)
C
C Local variables
C
      integer          :: i, ii, j, io, iio, ip, imp, iu, numdele,
     &                    nsize, mm, oNode
      integer, pointer :: ibuffer(:)
#ifdef MPI
      integer          :: MPIerror, Status(MPI_Status_Size)
#endif

#ifdef DEBUG
      call write_debug( '      PRE CreateLocalDscfPointers' )
#endif

      if (first_time) then
        first_time = .false.
      else
        call resetDscfPointers( )
      endif

      nullify( NeedDscfL, listdl, listdlptr, numdl )

C     Create pointer as to whether a given row of DscfL is needed in NeedDscfL
C     This pointer is never deallocated...
      call re_alloc( NeedDscfL, 1, nuotot, 'NeedDscfL', 'meshdscf' )

      do io= 1, nuotot
        NeedDscfL(io) = 0
      enddo

      do ip = 1,nmpl
        do imp = 1+endpht(ip-1), endpht(ip)
          i = lstpht(imp)
          iu = indxuo(i)
          NeedDscfL(iu) = 1
        enddo
      enddo
      nrowsDscfL = 0
      do i = 1,nuotot
        if (NeedDscfL(i).eq.1) then
          nrowsDscfL = nrowsDscfL + 1
          NeedDscfL(i) = nrowsDscfL
        endif
      enddo

C     Computes the communications needed to move data ordered
C     by orbitals to data ordered by mesh.
      call dscfComm( nuotot, nrowsDscfL, NeedDscfL )

C     Allocate/reallocate memory for numdl and listdlptr
      call re_alloc( numdl, 1, max(1,nrowsDscfL), 'numdl', 'meshdscf' )
      call re_alloc( listdlptr, 1, max(1,nrowsDscfL),
     &               'listdlptr', 'meshdscf' )

C     This data is in the current process. No communications needed
      do ii= 1, DCself
        io = DCinvp(ii)
        call GlobalToLocalOrb( io, Node, Nodes, iio )
        numdele              = numd(iio)
        numdl(NeedDscfL(io)) = numdele
      enddo

C     Distribute information about numd globally
C     Use communications scheduling precomputed in dscfComm
      nullify( ibuffer )
      call re_alloc( ibuffer, 1, DCtotal, 'ibuffer', 'meshdscf' )

      i = DCself     ! index of ibuffer and DCinvp
      numdele = 0
#ifdef MPI
C     For all the needed communications
      do ii= 1, DCncom
        oNode = DCpid(ii)               ! Process Id of the other NODE
        if (DCrcv(ii)/=0) then
C         Asynchronous receive: Process data in the next loop
          call MPI_Irecv( ibuffer(i+1), DCrcv(ii), MPI_INTEGER,
     &      oNode, 0, MPI_COMM_WORLD, DCreq(1,ii), MPIerror )
          i = i + DCrcv(ii)             ! Update ibuffer/DCinvp index
        endif
        if (DCsnd(ii)/=0) then
C         Process data into a buffer and do an asynchronous send
          do j= 1, DCsnd(ii)            ! Loop orbitals needed by oNode
            io = DCinvp(i+j)
            call GlobalToLocalOrb( io, Node, Nodes, iio )
            ibuffer(i+j) = numd(iio)
            numdele = numdele + ibuffer(i+j)
          enddo
          call MPI_ISEND( ibuffer(i+1), DCsnd(ii), MPI_INTEGER,
     &      oNode, 0, MPI_Comm_World, DCreq(2,ii), MPIerror )
          i = i + DCsnd(ii)             ! Update ibuffer/DCinvp index
        endif
      enddo

C     Process asynchronous received data
      i = DCself       ! Reset buffer index
C     For all the needed communications
      do ii= 1, DCncom
        oNode = DCpid(ii)               ! Process Id of the other NODE
        if (DCrcv(ii)/=0) then
C         Wait until Receive communication is complete
          call MPI_Wait( DCreq(1,ii), status, MPIerror )
          do j= 1, DCrcv(ii)  ! Loop orbitals received from oNode
            i = i + 1
            io = DCinvp(i)
            numdl(NeedDscfL(io)) = ibuffer(i)
            numdele = numdele + ibuffer(i)
          enddo
        endif
        if (DCsnd(ii)/=0) i = i + DCsnd(ii)   ! Update buffer index
      enddo
C     Check that all asynchronous Sent communication has finished
      call CommWaitSnd( )
#endif
      call de_alloc( ibuffer, 'ibuffer', 'meshdscf' )
      DCmaxnd = numdele

C     Create listdlptr using numdl
      listdlptr(1) = 0
      do io = 2,nrowsDscfL
        listdlptr(io) = listdlptr(io-1) + numdl(io-1)
      enddo

C     Allocate/reallocate listdl
      if (nrowsDscfL.gt.0) then
        nsize = listdlptr(nrowsDscfL)+numdl(nrowsDscfL)
      else
        nsize = 1
      endif
      call re_alloc( listdl, 1, nsize, 'listdl', 'meshdscf' )

C     This data is in the current process. No communications needed
      do ii= 1, DCself
        io = DCinvp(ii)
        call GlobalToLocalOrb(io,Node,Nodes,iio)
        iu = NeedDscfL(io)
        do i = 1,numd(iio)
          listdl(listdlptr(iu)+i) = listd(listdptr(iio)+i)
        enddo
      enddo

C     Distribute information about listd globally
C     Use communications scheduling precomputed in dscfComm
      nullify( ibuffer )
      call re_alloc( ibuffer, 1, DCmaxnd, 'ibuffer', 'meshdscf' )

      i       = DCself                  ! Reset index of DCinvp
      numdele = 0                       ! Reset index of ibuffer
#ifdef MPI
C     For all the needed communications
      do ii= 1, DCncom
        oNode = DCpid(ii)               ! Process Id of the other NODE
        if (DCrcv(ii)/=0) then
C         Count the size of the matrix that we will receive
          DCrce(ii) = 0
          do j= 1, DCrcv(ii)
            i = i + 1
            DCrce(ii) = DCrce(ii) + numdl(NeedDscfL(DCinvp(i)))
          enddo
C         Asynchronous receive: Process data in the next loop
          call MPI_Irecv( ibuffer(numdele+1), DCrce(ii), MPI_INTEGER,
     &      oNode, 0, MPI_COMM_WORLD, DCreq(1,ii), MPIerror )
          numdele = numdele + DCrce(ii) ! Update ibuffer index
        endif
        if (DCsnd(ii)/=0) then
C         Process data into a buffer and do an asynchronous send
          mm = numdele
          do j= 1, DCsnd(ii)            ! Loop orbitals needed by oNode
C           Save matrix row in ibuffer
            i = i + 1
            io = DCinvp(i)
            call GlobalToLocalOrb( io, Node, Nodes, iio )
            ibuffer(mm+1:mm+numd(iio)) = listd(listdptr(iio)+1:
     &                                         listdptr(iio)+numd(iio))
            mm = mm + numd(iio)
          enddo
          DCsne(ii) = mm - numdele      ! Size of the communication
          call MPI_ISend( ibuffer(numdele+1), DCsne(ii), MPI_INTEGER,
     &      oNode, 0, MPI_COMM_WORLD, DCreq(2,ii), MPIerror )
          numdele = mm                  ! Update ibuffer index
        endif
      enddo
C     Process asynchronous received data
      i       = DCself                  ! Reset index of DCinvp
      numdele = 0                       ! Reset index of ibuffer
C     For all the needed communications
      do ii= 1, DCncom
        oNode = DCpid(ii)               ! Process Id of the other NODE
        if (DCrcv(ii)/=0) then
C         Wait until Receive communication is complete
          call MPI_Wait( DCreq(1,ii), status, MPIerror )
          do j= 1, DCrcv(ii)  ! Loop orbitals received from oNode
            i = i + 1
            io = DCinvp(i)
            iu = NeedDscfL(io)
C           Update local matrix structure
            listdl(listdlptr(iu)+1:listdlptr(iu)+numdl(iu)) =
     &              ibuffer(numdele+1:numdele+numdl(iu))
            numdele = numdele + numdl(iu) ! Update buffer index
          enddo
        endif
        if (DCsnd(ii)/=0) then
          numdele = numdele + DCsne(ii) ! Update buffer index
          i = i + DCsnd(ii)             ! Update DCinvp index
        endif
      enddo
C     Check that all asynchronous Sent comm has finished
      call CommWaitSnd( )
#endif
      call de_alloc( ibuffer, 'ibuffer', 'meshdscf' )

#ifdef DEBUG
      call write_debug( '      POS CreateLocalDscfPointers' )
#endif
      end subroutine CreateLocalDscfPointers

      subroutine matrixOtoM( maxnd, numd, listdptr, maxndl, nuo,
     &                       nspin, Dscf, DscfL )
C ********************************************************************
C Transforms a matrix which is distributed by block cyclic
C distribution of orbitals to a matrix that contains all
C the orbital rows needed for a mesh point distribution
C over the nodes.
C Created by J.D.Gale, February 2000
C
C Update: All-to-all communications has been substituted by
C point-to-point communications. These have been precomputed in
C dscfComm.
C Written by Rogeli Grima (BSC) Dec.2007
C
C *********************** INPUT **************************************
C integer maxnd         : First dimension of Dscf
C integer numd(nuo)     : Number of non-zero elements in row of Dscf
C integer listdptr(nuo) : Pointer to start of rows in Dscf
C integer maxndl        : First dimension of DscfL
C integer nuo           : Local no. of orbitals in unit cell
C integer nspin         : Number of spin components
C real*8  Dscf(maxnd,nspin) : Matrix in orbital distributed form
C *********************** OUTPUT *************************************
C real*8  DscfL(maxndl,nspin) : Matrix in mesh distributed form
C ********************************************************************

C  Modules
      use precision
      use alloc,        only : re_alloc, de_alloc
#ifdef MPI
      use mpi_siesta
      use parallel,     only : Node, Nodes
      use parallelsubs, only : WhichNodeOrb, GlobalToLocalOrb
      use m_dscfComm
#endif
      implicit none

C Argument types and dimensions
      integer           :: maxnd, maxndl, nspin, nuo, numd(nuo),
     &                     listdptr(nuo)
      real(dp)          :: Dscf(maxnd,nspin), DscfL(maxndl,nspin)

C Internal variables and arrays
      integer           :: io, ispin
#ifdef MPI
      integer           :: i, j, ii, iu, nn, iio, ini, oNode,
     &                     MPIerror, Status(MPI_Status_Size)
      real(dp), pointer :: buffer(:)
#else
      integer           :: il
#endif

      call timer( "OtoM", 1 )
C***********************
C  Parallel execution  *
C***********************
#ifdef MPI
C     Copy the data that is in the current process
      do ii= 1, DCself
        io = DCinvp(ii)
        call GlobalToLocalOrb(io,Node,Nodes,iio)
        iu = NeedDscfL(io)
        do ispin = 1,nspin
          DscfL(listdlptr(iu)+1:listdlptr(iu)+numdl(iu),ispin) =
     &    Dscf(listdptr(iio)+1:listdptr(iio)+numd(iio),ispin)
        enddo
      enddo
      nn = DCself

C Allocate local Dscf storage array
      nullify(buffer)
      call re_alloc( buffer, 1, DCmaxnd*nspin, 'buffer', 'meshdscf' )

      i  = DCself                       ! Reset index of DCinvp
      nn = 0                            ! Reset index of buffer
C     For all the needed communications
      do ii= 1, DCncom
        oNode = DCpid(ii)               ! Process Id of the other NODE
        if (DCrcv(ii)/=0) then
C         Asynchronous receive: Process data in the next loop
          call MPI_Irecv( buffer(nn+1), DCrce(ii)*nspin,
     &      MPI_double_precision, oNode, 0, MPI_COMM_WORLD,
     &      DCreq(1,ii), MPIerror )
          nn = nn + DCrce(ii)*nspin ! Update buffer index
          i  = i + DCrcv(ii)        ! Update DCinvp index
        endif
        if (DCsnd(ii)/=0) then
C         Process data into a buffer and do an asynchronous send
          ini = nn + 1
          do ispin = 1,nspin
            do j= 1, DCsnd(ii)
              io = DCinvp(i+j)
              call GlobalToLocalOrb( io, Node, Nodes, iio )
              buffer(nn+1:nn+numd(iio)) = Dscf(listdptr(iio)+1:
     &                           listdptr(iio)+numd(iio),ispin)
              nn = nn + numd(iio)       ! Update buffer index
            enddo
          enddo
          call MPI_ISend( buffer(ini), DCsne(ii)*nspin,
     &      MPI_double_precision, oNode, 0, MPI_COMM_WORLD,
     &      DCreq(2,ii), MPIerror )
          i  = i + DCsnd(ii)            ! Update DCinvp index
        endif
      enddo
C     Process asynchronous received data
      i  = DCself                       ! Reset index of DCinvp
      nn = 0                            ! Reset index of ibuffer
C     For all the needed communications
      do ii= 1, DCncom
        oNode = DCpid(ii)               ! Process Id of the other NODE
        if (DCrcv(ii)/=0) then
C         Wait until Receive communication is complete
          call MPI_Wait( DCreq(1,ii), status, MPIerror )

          do ispin = 1,nspin
            do j= 1, DCrcv(ii)          ! Loop orbitals received from oNode
              io = DCinvp(i+j)
              iu = NeedDscfL(io)
C             Save received values in the local matrix
              DscfL(listdlptr(iu)+1:listdlptr(iu)+numdl(iu),ispin) =
     &              buffer(nn+1:nn+numdl(iu))
              nn = nn + numdl(iu)
            enddo
          enddo
          i  = i + DCrcv(ii)        ! Update DCinvp index
        endif
        if (DCsnd(ii)/=0) then
          nn = nn + DCsne(ii)*nspin     ! Update buffer index
          i = i + DCsnd(ii)             ! Update DCinvp index
        endif
      enddo
C     Check that all asynchronous Sent comm has finished
      call CommWaitSnd( )

      call de_alloc( buffer, 'buffer', 'meshdscf' )

#else
C*********************
C  Serial execution  *
C*********************
C Loop over rows of Dscf checking to see if they are in DscfL
      do ispin = 1,nspin
        do io = 1,nuo

C Get pointer for this row of Dscf and see if it is needed for DscfL
          il = NeedDscfL(io)
          if (il.gt.0) then
            DscfL(listdlptr(il)+1:listdlptr(il)+numdl(il),ispin) =
     &        Dscf(listdptr(io)+1:listdptr(io)+numdl(il),ispin)
          endif

        enddo
      enddo
#endif
      call timer( "OtoM", 2 )
      end subroutine matrixOtoM


      subroutine matrixMtoO( maxnvl, maxnv, numVs, listVsptr, nuo,
     &                       nspin, VsL, Vs )
C ********************************************************************
C Transforms a matrix which is distributed by mesh points to a matrix
C that is distributed by a block cyclic distribution over the orbitals
C and adds it to an existing array of this form.
C Created by J.D.Gale, February 2000
C
C Update: All-to-all communications has been substituted by
C point-to-point communications. These have been precomputed in
C dscfComm.
C Written by Rogeli Grima (BSC) Dec.2007
C
C *********************** INPUT **************************************
C integer maxnvl          : First dimension of VsL and maximum number
C                           of nonzero elements in VsL
C integer maxnv           : First dimension of Vs and maximum number
C                           of nonzero elements in Vs
C integer numVs(nuo)      : Number of non-zero elements in row of Vs
C integer listVsptr(nuo)  : Pointer to start of rows in Vs
C integer nuo             : Local no. of orbitals in unit cell
C integer nspin           : Number of spin components
C real*8  VsL(maxnvl,nspin) : Mesh contribution to be added to Vs
C ******************** INPUT AND OUTPUT *******************************
C real*8  Vs(maxnv,nspin) : Value of nonzero elements in each row of Vs
C                           to which the potential matrix elements are
C                           summed up
C *********************************************************************

C  Modules
      use precision
      use alloc, only: re_alloc, de_alloc
#ifdef MPI
      use mpi_siesta
      use parallel,     only : Node, Nodes
      use parallelsubs, only : WhichNodeOrb, GlobalToLocalOrb,
     &                         LocalToGlobalOrb
      use m_dscfComm
#endif

      implicit none

C Argument types and dimensions
      integer
     &   maxnv, maxnvl, nspin, nuo, numVs(nuo),
     &   listVsptr(nuo)
      real(dp)
     &   Vs(maxnv,nspin), VsL(maxnvl,nspin)

C Internal variables and arrays
      integer
     &  i, iu, ispin

#ifdef MPI
      integer           :: j, ii, ini, MPIerror, nn, io, iio, oNode,
     &                     Status(MPI_Status_Size)
      real(dp), pointer :: buffer(:)
#endif
      call timer( "MtoO", 1 )
C***********************
C  Parallel execution  *
C***********************
#ifdef MPI
C     Copy the data that is in the current process from VsL to Vs
      do ii= 1, DCself
        io = DCinvp(ii)
        call GlobalToLocalOrb(io,Node,Nodes,iio)
        iu = NeedDscfL(io)
        do ispin = 1,nspin
          Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio),ispin) =
     &    Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio),ispin) +
     &    VsL(listdlptr(iu)+1:listdlptr(iu)+numdl(iu),ispin)
        enddo
      enddo
      nn = DCself

C     Allocate a buffer to Send/Receive data
      nullify(buffer)
      call re_alloc( buffer, 1, DCmaxnd*nspin, 'buffer', 'meshdscf' )

      i  = DCself                       ! Reset index of DCinvp
      nn = 0                            ! Reset index of buffer
C     For all the needed communications
      do ii= 1, DCncom
        oNode = DCpid(ii)               ! Process Id of the other NODE
        if (DCrcv(ii)/=0) then
C         Process data into a buffer and do an asynchronous send
          ini = nn + 1
          do ispin = 1,nspin
            do j= 1, DCrcv(ii)
              io = DCinvp(i+j)
              iio = NeedDscfL(io)
              buffer(nn+1:nn+numdl(iio)) =
     &        VsL(listdlptr(iio)+1:listdlptr(iio)+numdl(iio),ispin)
              nn = nn + numdl(iio)       ! Update buffer index
            enddo
          enddo
          call MPI_ISend( buffer(ini), DCrce(ii)*nspin,
     &      MPI_double_precision, oNode, 0, MPI_COMM_WORLD,
     &      DCreq(1,ii), MPIerror )
          i  = i + DCrcv(ii)            ! Update DCinvp index
        endif
        if (DCsnd(ii)/=0) then
C         Asynchronous receive: Process data in the next loop
          call MPI_Irecv( buffer(nn+1), DCsne(ii)*nspin,
     &      MPI_double_precision, oNode, 0, MPI_COMM_WORLD,
     &      DCreq(2,ii), MPIerror )
          nn = nn + DCsne(ii)*nspin ! Update buffer index
          i  = i + DCsnd(ii)        ! Update DCinvp index
        endif
      enddo
C     Process asynchronous received data
      i  = DCself                       ! Reset index of DCinvp
      nn = 0                            ! Reset index of ibuffer
C     For all the needed communications
      do ii= 1, DCncom
        oNode = DCpid(ii)               ! Process Id of the other NODE
        if (DCrcv(ii)/=0) then
          nn = nn + DCrce(ii)*nspin     ! Update buffer index
          i = i + DCrcv(ii)             ! Update DCinvp index
        endif

        if (DCsnd(ii)/=0) then
C         Wait until Receive communication is complete
          call MPI_Wait( DCreq(2,ii), status, MPIerror )
          do ispin = 1,nspin
            do j= 1, DCsnd(ii)          ! Loop orbitals received from oNode
              io = DCinvp(i+j)
              call GlobalToLocalOrb( io, Node, Nodes, iio )
C             Accumulate received data into local VS
              Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio),ispin) =
     &        Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio),ispin) +
     &        buffer(nn+1:nn+numVs(iio))
              nn = nn + numVs(iio)      ! Update buffer index
            enddo
          enddo
          i  = i + DCsnd(ii)            ! Update DCinvp index
        endif
      enddo
C     Check that all asynchronous Sent comm has finished
      call CommWaitRcv( )

      call de_alloc( buffer, 'buffer', 'meshdscf' )
#else
C*********************
C  Serial execution  *
C*********************
C Add those elements that are needed locally to the values already
C stored in the orbital oriented array
      do ispin = 1,nspin
        do i = 1,nuo
          iu = NeedDscfL(i)
          if (iu.gt.0) then
            Vs(listVsptr(i)+1:listVsptr(i)+numVs(i),ispin) =
     &        Vs(listVsptr(i)+1:listVsptr(i)+numVs(i),ispin) +
     &        VsL(listdlptr(iu)+1:listdlptr(iu)+numVs(i),ispin)
          endif
        enddo
      enddo
#endif
      call timer( "MtoO", 2 )

      end subroutine matrixMtoO

      subroutine matrixMtoOC( maxnvl, maxnv, numVs, listVsptr, nuo,
     &                        VsL, Vs )
C ********************************************************************
C Transforms a matrix which is distributed by mesh points to a matrix
C that is distributed by a block cyclic distribution over the orbitals
C and adds it to an existing array of this form.
C Created by J.D.Gale, February 2000
C
C Update: All-to-all communications has been substituted by
C point-to-point communications. These have been precomputed in
C dscfComm.
C Written by Rogeli Grima (BSC) Dec.2007
C Generalized by Javier Junquera in May. 2012 to the case where the
C potential is a complex variable.
C
C *********************** INPUT **************************************
C integer maxnvl          : First dimension of VsL and maximum number
C                           of nonzero elements in VsL
C integer maxnv           : First dimension of Vs and maximum number
C                           of nonzero elements in Vs
C integer numVs(nuo)      : Number of non-zero elements in row of Vs
C integer listVsptr(nuo)  : Pointer to start of rows in Vs
C integer nuo             : Local no. of orbitals in unit cell
C real*8  VsL(maxnvl,2)   : Mesh contribution to be added to Vs
C ******************** INPUT AND OUTPUT *******************************
C complex*8  Vs(maxnv)    : Value of nonzero elements in each row of Vs
C                           to which the matrix elements are
C                           summed up
C *********************************************************************

C  Modules
      use precision
      use alloc, only: re_alloc, de_alloc
#ifdef MPI
      use mpi_siesta
      use parallel,     only : Node, Nodes
      use parallelsubs, only : WhichNodeOrb, GlobalToLocalOrb,
     &                         LocalToGlobalOrb
      use m_dscfComm
#endif

      implicit none
      integer     :: maxnv, maxnvl, nuo, numVs(nuo), listVsptr(nuo)
      real(dp)    :: VsL(maxnvl,2)
      complex(dp) :: Vs(maxnv)

      integer :: i, iu, irelim
#ifdef MPI
      integer           :: jj, ii, ini, MPIerror, nn, io, iio, oNode,
     &                     Status(MPI_Status_Size)
      real(dp), pointer :: buffer(:)
#endif
      external :: timer

      call timer( 'MtoOC', 1 )


      !  Parallel execution
#ifdef MPI
      !  Copy the data that is in the current process from VsL to Vs
      do ii= 1, DCself
        io = DCinvp(ii)
        call GlobalToLocalOrb(io,Node,Nodes,iio)
        iu = NeedDscfL(io)
        Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio)) =
     &    Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio)) +
     &    cmplx(VsL(listdlptr(iu)+1:listdlptr(iu)+numdl(iu),1),
     &          VsL(listdlptr(iu)+1:listdlptr(iu)+numdl(iu),2), kind=dp)
      enddo

      ! Allocate a buffer to Send/Receive data
      nullify(buffer)
      call re_alloc( buffer, 1, DCmaxnd*2, 'buffer', 'meshdscf' )

      i  = DCself                       ! Reset index of DCinvp
      nn = 0                            ! Reset index of buffer
      ! For all the needed communications
      do ii= 1, DCncom
        oNode = DCpid(ii)               ! Process Id of the other NODE
        if ( DCrcv(ii) /= 0 ) then
          ! Process data into a buffer and do an asynchronous send
          ini = nn + 1
          do irelim = 1, 2
            do jj = 1, DCrcv(ii)
              io  = DCinvp(i+jj)
              iio = NeedDscfL(io)
              buffer(nn+1:nn+numdl(iio)) =
     &        VsL(listdlptr(iio)+1:listdlptr(iio)+numdl(iio),irelim)
              nn = nn + numdl(iio)       ! Update buffer index
            enddo
          enddo

          call MPI_ISend( buffer(ini), DCrce(ii)*2,
     &      MPI_double_precision, oNode, 0, MPI_COMM_WORLD,
     &      DCreq(1,ii), MPIerror )
          i  = i + DCrcv(ii)            ! Update DCinvp index
        endif
        if ( DCsnd(ii) /= 0 ) then
          ! Asynchronous receive: Process data in the next loop
          call MPI_Irecv( buffer(nn+1), DCsne(ii)*2,
     &      MPI_double_precision, oNode, 0, MPI_COMM_WORLD,
     &      DCreq(2,ii), MPIerror )
          nn = nn + DCsne(ii)*2 ! Update buffer index
          i  = i + DCsnd(ii)    ! Update DCinvp index
        endif
      enddo

      ! Process asynchronous received data
      i  = DCself                       ! Reset index of DCinvp
      nn = 0                            ! Reset index of ibuffer
      ! For all the needed communications
      do ii= 1, DCncom
        oNode = DCpid(ii)           ! Process Id of the other NODE
        if ( DCrcv(ii) /= 0 ) then
          nn = nn + DCrce(ii)*2     ! Update buffer index
          i = i + DCrcv(ii)         ! Update DCinvp index
        endif

        if ( DCsnd(ii) /= 0 ) then
          ! Wait until Receive communication is complete
          call MPI_Wait( DCreq(2,ii), status, MPIerror )

          do irelim = 1, 2
            do jj = 1, DCsnd(ii)     ! Loop orbitals received from oNode
              io = DCinvp(i+jj)
              call GlobalToLocalOrb( io, Node, Nodes, iio )

              if( irelim == 1 ) then
                ! Accumulate received data into local VS
                Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio)) =
     &            Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio)) +
     &            buffer(nn+1:nn+numVs(iio))

              elseif ( irelim == 2 ) then
                Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio)) =
     &            Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio)) +
     &            buffer(nn+1:nn+numVs(iio)) *
     &            cmplx(0.0_dp,1.0_dp,kind=dp)
              endif
              nn = nn + numVs(iio)      ! Update buffer index
            enddo
          enddo
          i  = i + DCsnd(ii)
        endif
      enddo

      ! Check that all asynchronous Sent comm has finished
      call CommWaitRcv( )

      call de_alloc( buffer, 'buffer', 'meshdscf' )
#else
      ! Serial execution
      ! Add those elements that are needed locally to the values already
      ! stored in the orbital oriented array
      do i = 1,nuo
        iu = NeedDscfL(i)
        if (iu.gt.0) then
          Vs(listVsptr(i)+1:listVsptr(i)+numVs(i)) =
     &      Vs(listVsptr(i)+1:listVsptr(i)+numVs(i)) +
     &      cmplx(VsL(listdlptr(iu)+1:listdlptr(iu)+numVs(i),1),
     &            VsL(listdlptr(iu)+1:listdlptr(iu)+numVs(i),2),kind=dp)
        endif
      enddo
#endif
      call timer( 'MtoOC', 2 )

      end subroutine matrixMtoOC

      end module meshdscf


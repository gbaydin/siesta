!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
! Stores quantities that are connected with Dscf in mesh local
! form when data is distributed for parallel execution. We only
! need this for Vmat, so technically Dscf is not used, but V is.
! This module is based on meshdscf, merged with dscfcomm.
module meshdscf_prim
  use precision, only: dp
  implicit none

  ! Dscf related variables for parallel distributed form.
  ! Originally form meshdscf:
  ! int listdl(sum(numdl))       : List of non-zero elements in a row of DscfL
  ! int listdlptr(nrowsDscfL)    : Pointer to row in listdl
  ! int NeedDscfL(nuotot)        : Pointer as to whether a row of Dscf is
  !                                needed in DscfL
  ! int nrowsDscfL               : Number of rows of DscfL
  ! int numdl(nrowsDscfL)        : Number of non-zero elements in a row of
  !                                DscfL
  ! real DscfL(maxndl,nrowsDscfL): Local copy of Dscf elements needed for the
  !                                local mesh
  integer,  public, save          :: nrowsDscfL
  integer,  public, save, pointer :: listdl(:), listdlptr(:), NeedDscfL(:), &
                                     numdl(:)
  real(dp), public, save, pointer :: DscfL(:,:)

  public :: matrixOtoM, matrixMtoO, matrixMtoOC
  public :: CreateLocalDscfPointers, resetDscfPointers

  ! Originally from m_dscfcomm:
  ! integer DCsize         : Number of communications
  ! integer DCself         : Number of orbitals that the current process keeps.
  ! integer DCtotal        : Total Number of orbitals of the local matrix
  ! integer DCmax          : Maximum number of orbitals that we should send
  !                          or receive from/to another process
  ! integer DCmaxnd        : Maximum size of matrix that we should send/receive
  !                          from/to another process
  ! integer DCBuffer(:)    : Buffer that contains all the data
  ! integer DCsrc(DCsize)  : Process ID of the source.
  ! integer DCdst(DCsize)  : Process ID of the destiny.
  ! integer DCsic(DCsize)  : Number of orbitals to send/receive
  ! integer DCinvp(DCtotal): Permutation vector used to transform the received
  !                          data to the local ordering
  integer, public, save          :: DCsize, DCself, DCtotal, DCmax, DCmaxnd
  integer, public, save, pointer :: DCsrc(:), DCdst(:), DCsic(:), DCinvp(:)

  public :: dscfComm

  ! Auxiliary variables.
  private
  logical, save          :: first_time = .true.
  integer, save, pointer :: DCBuffer(:)
CONTAINS

subroutine resetDscfPointers( )
  use alloc, only : de_alloc
  implicit none
  call de_alloc( DCBuffer,  'DCBuffer',  'dscfComm' )
  call de_alloc( DCinvp,    'DCinvp',    'dscfComm' )
  call de_alloc( listdl,    'listdl',    'meshdscf' )
  call de_alloc( listdlptr, 'listdlptr', 'meshdscf' )
  call de_alloc( NeedDscfL, 'NeedDscfL', 'meshdscf' )
  call de_alloc( numdl,     'numdl',     'meshdscf' )
  call de_alloc( DscfL,     'DscfL',     'meshdscf' )
end subroutine resetDscfPointers

subroutine CreateLocalDscfPointers( nmpl, nuotot, numd, listdptr, listd )
! Calculates the values of the orbitals at the mesh points. It also computes
! the communications needed to move data ordered by orbitals to data ordered
! by mesh (function dscfComm). All-to-all communications has been substituted
! by point-to-point communications.
! ----------------------------------------------------------------------
! Input :
! integer nmpl          : Number of mesh points in unit cell locally
! integer nuotot        : Total number of basis orbitals in unit cell
! integer numd(nuo)     : Number of nonzero density-matrix
!                       : elements for each matrix row
! integer listdptr(nuo) : Pointer to start of rows of density-matrix
! integer listd(maxnh)  : Nonzero-density-matrix-element column
!                       : indexes for each matrix row
! ----------------------------------------------------------------------
! Output :
! All output quantities are in the module meshdscf
! ----------------------------------------------------------------------

  use atomlist,     only : indxuo
  use meshphi,      only : endpht, lstpht
  use parallel,     only : Node, Nodes
  use parallelsubs, only : GlobalToLocalOrb, WhichNodeOrb
  use precision
  use alloc
  use m_dscfComm,   only : dscfcomm
  use m_dscfComm,   only : DCsize, DCself, DCtotal, DCmax
  use m_dscfComm,   only : DCmaxnd
  use m_dscfComm,   only : DCsrc, DCdst, DCsic, DCinvp

#ifdef MPI
  use mpi_siesta
#endif
  implicit none

  integer, intent(in) :: nmpl
  integer, intent(in) :: nuotot
  integer, intent(in) :: numd(*)
  integer, intent(in) :: listdptr(*)
  integer, intent(in) :: listd(*)

  integer :: i, ii, io, iio, ip, imp, iu, numdele, maxndmax, nsize, nn, mm
  integer, pointer :: ibuffer(:)

#ifdef MPI
  integer :: MPIerror, Status(MPI_Status_Size)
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

  ! Create pointer as to whether a given row of DscfL is needed in NeedDscfL
  ! This pointer is never deallocated...
  call re_alloc( NeedDscfL, 1, nuotot, 'NeedDscfL', 'meshdscf' )

  NeedDscfL(:) = 0
  do ip = 1, nmpl
    do imp = 1+endpht(ip-1), endpht(ip)
      i = lstpht(imp)
      iu = indxuo(i)
      NeedDscfL(iu) = 1
    enddo
  enddo
  nrowsDscfL = 0

  do i = 1, nuotot
    if (NeedDscfL(i) == 1) then
      nrowsDscfL = nrowsDscfL + 1
      NeedDscfL(i) = nrowsDscfL
    endif
  enddo

  ! Computes the communications needed to move data ordered
  ! by orbitals to data ordered by mesh.
  call dscfComm( nuotot, nrowsDscfL, NeedDscfL )

  ! Allocate/reallocate memory for numdl and listdlptr
  call re_alloc( numdl, 1, max(1,nrowsDscfL), 'numdl', 'meshdscf' )
  call re_alloc( listdlptr, 1, max(1,nrowsDscfL), 'listdlptr', 'meshdscf' )

  ! Distribute information about numd globally
  ! Use communications scheduling precomputed in dscfComm
  nullify( ibuffer )
  call re_alloc( ibuffer, 1, DCmax, 'ibuffer', 'meshdscf' )

  ! This data is in the current process. No communications needed
  do ii = 1, DCself
    io = DCinvp(ii)
    call GlobalToLocalOrb(io,Node,Nodes,iio)
    numdele              = numd(iio)
    numdl(NeedDscfL(io)) = numdele
  enddo

  nn       = DCself + 1
  maxndmax = 0
#ifdef MPI
  do i = 1, DCsize ! For all the needed communications
    numdele = 0
    if (DCsrc(i) == Node) then
      ! If this is the source node, copy data into a buffer and send it to the receiver.
      do ii = 1, DCsic(i)
        io = DCinvp(nn)
        call GlobalToLocalOrb(io,Node,Nodes,iio)
        ibuffer(ii) = numd(iio)
        numdele = numdele + ibuffer(ii)
        nn = nn + 1
      enddo
      call MPI_Send( ibuffer, DCsic(i), MPI_integer,  DCdst(i), 1, &
                     MPI_Comm_World, MPIerror )
    else
      ! If this is the destination node, receive data from source node.
      call mpi_recv( ibuffer, DCsic(i), MPI_integer, DCsrc(i),  1, &
                     MPI_Comm_world, Status, MPIerror )
      do ii= 1, DCsic(i)
        io                   = DCinvp(nn)
        numdl(NeedDscfL(io)) = ibuffer(ii)
        numdele              = numdele + ibuffer(ii)
        nn                   = nn + 1
      enddo
    endif
    if (numdele > maxndmax) maxndmax = numdele
  enddo
#endif
  call de_alloc( ibuffer, 'ibuffer', 'meshdscf' )
  DCmaxnd = maxndmax

  ! Create listdlptr using numdl
  listdlptr(1) = 0
  do io = 2, nrowsDscfL
    listdlptr(io) = listdlptr(io-1) + numdl(io-1)
  enddo

  ! Allocate/reallocate listdl
  nsize = 1
  if (nrowsDscfL > 0) nsize = listdlptr(nrowsDscfL)+numdl(nrowsDscfL)
  call re_alloc( listdl, 1, nsize, 'listdl', 'meshdscf' )

  ! Distribute information about listd globally
  ! Use communications scheduling precomputed in dscfComm
  nullify( ibuffer )
  call re_alloc( ibuffer, 1, DCmaxnd, 'ibuffer', 'meshdscf' )

  ! This data is in the current process. No communications needed
  do ii = 1, DCself
    io = DCinvp(ii)
    call GlobalToLocalOrb(io,Node,Nodes,iio)
    iu = NeedDscfL(io)
    do i = 1,numd(iio)
      listdl(listdlptr(iu)+i) = listd(listdptr(iio)+i)
    enddo
  enddo

  nn = DCself + 1
#ifdef MPI
  do i= 1, DCsize
    ! For all the needed communications
    if (DCsrc(i) == Node) then
      ! If this is the source node, copy data into a buffer
      ! and send it to the receiver.
      mm = 0
      do ii = 1, DCsic(i)
        io = DCinvp(nn)
        call GlobalToLocalOrb(io,Node,Nodes,iio)
        ibuffer(mm+1:mm+numd(iio)) = &
            listd(listdptr(iio)+1: listdptr(iio)+numd(iio))
        mm = mm + numd(iio)
        nn = nn + 1
      enddo
      call MPI_Send( ibuffer, mm, MPI_integer, DCdst(i), 1, MPI_Comm_World, &
                     MPIerror )
    else
      ! If this is the destination node, receive data from source node.
      mm = 0
      do ii = 0, DCsic(i)-1
        io = DCinvp(nn+ii)
        mm = mm + numdl(NeedDscfL(io))
      enddo
      call mpi_recv( ibuffer, mm, MPI_integer, DCsrc(i), 1, MPI_Comm_world, &
                     Status, MPIerror )
      mm = 0
      do ii = 1, DCsic(i)
        io = DCinvp(nn)
        iu = NeedDscfL(io)
        listdl(listdlptr(iu)+1:listdlptr(iu)+numdl(iu)) = &
            ibuffer(mm+1:mm+numdl(iu))
        mm = mm + numdl(iu)
        nn = nn + 1
      enddo
    endif
  enddo
#endif
  call de_alloc( ibuffer, 'ibuffer', 'meshdscf' )

#ifdef DEBUG
  call write_debug( '      POS CreateLocalDscfPointers' )
#endif
end subroutine CreateLocalDscfPointers

subroutine matrixOtoM( maxnd, numd, listdptr, maxndl, nuo, nspin, Dscf, DscfL )
! ********************************************************************
! Transforms a matrix which is distributed by block cyclic
! distribution of orbitals to a matrix that contains all
! the orbital rows needed for a mesh point distribution
! over the nodes.
!
! Input:
!   integer maxnd             : First dimension of Dscf
!   integer numd(nuo)         : Number of non-zero elements in row of Dscf
!   integer listdptr(nuo)     : Pointer to start of rows in Dscf
!   integer maxndl            : First dimension of DscfL
!   integer nuo               : Local no. of orbitals in unit cell
!   integer nspin             : Number of spin components
!   real*8  Dscf(maxnd,nspin) : Matrix in orbital distributed form
!
! Output:
!   real*8  DscfL(maxndl,nspin) : Matrix in mesh distributed form
! ********************************************************************

  use precision
  use alloc,        only : re_alloc, de_alloc
#ifdef MPI
  use mpi_siesta
  use parallel,     only : Node, Nodes
  use parallelsubs, only : WhichNodeOrb, GlobalToLocalOrb
  use m_dscfComm
#endif
  implicit none

  integer, intent(in)  :: maxnd, maxndl, nspin, nuo, numd(nuo), listdptr(nuo)
  real(dp),intent(in)  :: Dscf(maxnd,nspin)
  real(dp),intent(out) :: DscfL(maxndl,nspin)


  external :: memory

  ! Internal variables and arrays
  integer           :: io, ispin, ii
#ifdef MPI
  integer           :: i, iu, mm, nn, iio, MPIerror, Status(MPI_Status_Size)
  real(dp), pointer :: buffer(:)
#endif

#ifdef MPI
  ! Allocate local Dscf storage array
  nullify(buffer)
  call re_alloc( buffer, 1, DCmaxnd*nspin, 'buffer', 'meshdscf' )

  ! Copy the data that is in the current process
  do ii = 1, DCself
    io = DCinvp(ii)
    call GlobalToLocalOrb(io,Node,Nodes,iio)
    iu = NeedDscfL(io)
    do ispin = 1,nspin
      DscfL(listdlptr(iu)+1:listdlptr(iu)+numdl(iu),ispin) = &
           Dscf(listdptr(iio)+1:listdptr(iio)+numd(iio),ispin)
    enddo
  enddo
  nn = DCself

  ! Send or receive the data from/to other processes
  do i = 1, DCsize
    if (DCsrc(i) == Node) then
      mm = 0
      do ispin = 1,nspin
        do ii = 1, DCsic(i)
          io = DCinvp(nn+ii)
          call GlobalToLocalOrb(io,Node,Nodes,iio)
          buffer(mm+1:mm+numd(iio)) = &
                      Dscf(listdptr(iio)+1: listdptr(iio)+numd(iio),ispin)
          mm = mm + numd(iio)
        enddo
      enddo
      call MPI_Send( buffer, mm, MPI_double_precision, DCdst(i), 1, &
                     MPI_Comm_World, MPIerror )
    else
      mm = 0
      do ii = 1, DCsic(i)
        io = DCinvp(nn+ii)
        iu = NeedDscfL(io)
        mm = mm + numdl(iu)
      enddo
      mm = mm * nspin
      call mpi_recv( buffer, mm, MPI_double_precision, DCsrc(i), 1, &
                     MPI_Comm_world, Status, MPIerror )
      mm = 0
      do ispin = 1,nspin
        do ii = 1, DCsic(i)
          io = DCinvp(nn+ii)
          iu = NeedDscfL(io)
          DscfL(listdlptr(iu)+1:listdlptr(iu)+numdl(iu),ispin) = &
                buffer(mm+1:mm+numdl(iu))
          mm = mm + numdl(iu)
        enddo
      enddo
    endif
    nn = nn + DCsic(i)
  enddo
  call de_alloc( buffer, 'buffer', 'meshdscf' )
#else
  ! Serial version: Loop over rows of Dscf checking to see if they are in DscfL
  do ispin = 1,nspin
    do io = 1,nuo
      ! Get pointer for this row of Dscf and see if it is needed for DscfL
      ii = NeedDscfL(io)
      if (ii >  0) then
        DscfL(listdlptr(ii)+1:listdlptr(ii)+numdl(ii),ispin) = &
              Dscf(listdptr(io)+1:listdptr(io)+numdl(ii),ispin)
      endif
    enddo
  enddo
#endif
end subroutine matrixOtoM

subroutine matrixMtoO( maxnvl, maxnv, numVs, listVsptr, nuo, nspin, VsL, Vs )
! Transforms a matrix which is distributed by mesh points to a matrix
! that is distributed by a block cyclic distribution over the orbitals
! and adds it to an existing array of this form.
! Created by J.D.Gale, February 2000
!
!*********************** INPUT **************************************
! integer maxnvl          : First dimension of VsL and maximum number
!                           of nonzero elements in VsL
! integer maxnv           : First dimension of Vs and maximum number
!                           of nonzero elements in Vs
! integer numVs(nuo)      : Number of non-zero elements in row of Vs
! integer listVsptr(nuo)  : Pointer to start of rows in Vs
! integer nuo             : Local no. of orbitals in unit cell
! integer nspin           : Number of spin components
! real*8  VsL(maxnvl,nspin) : Mesh contribution to be added to Vs
!******************** INPUT AND OUTPUT *******************************
! real*8  Vs(maxnv,nspin) : Value of nonzero elements in each row of Vs
!                           to which the potential matrix elements are
!                           summed up
!*********************************************************************
  use precision
  use alloc, only: re_alloc, de_alloc
#ifdef MPI
  use mpi_siesta
  use parallel,     only : Node, Nodes
  use parallelsubs, only : WhichNodeOrb, GlobalToLocalOrb, LocalToGlobalOrb
  use m_dscfComm
#endif

  implicit none

  integer , intent(in)    :: maxnv, maxnvl, nspin, nuo, numVs(nuo), &
                             listVsptr(nuo)
  real(dp), intent(in)    :: VsL(maxnvl,nspin)
  real(dp), intent(inout) :: Vs(maxnv,nspin)

  integer :: i, iu, ispin
#ifdef MPI
  integer           :: ii, MPIerror, Status(MPI_Status_Size), nn, mm, io, iio
  real(dp), pointer :: buffer(:)
#endif

#ifdef MPI
  nullify(buffer) ! Buffer for send-receive.
  call re_alloc( buffer, 1, DCmaxnd*nspin, 'buffer', 'meshdscf' )

  ! Copy the data that is in the current process from VsL to Vs
  do ii= 1, DCself
    io = DCinvp(ii)
    call GlobalToLocalOrb(io,Node,Nodes,iio)
    iu = NeedDscfL(io)
    do ispin = 1,nspin
      Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio),ispin) =       &
            Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio),ispin) + &
            VsL(listdlptr(iu)+1:listdptr(iu)+numdl(iu),ispin)
    enddo
  enddo
  nn = DCself

  ! Send or receive the data from/to other processes
  do i = 1, DCsize
    ! The communication is from dst to src
    if (DCsrc(i) == Node) then
      mm = 0
      do ii = 1, DCsic(i)
        io = DCinvp(nn+ii)
        call GlobalToLocalOrb(io,Node,Nodes,iio)
        mm = mm + numVs(iio)
      enddo
      mm = mm * nspin
      call mpi_recv( buffer, mm, MPI_double_precision, DCdst(i), 1, &
                     MPI_Comm_world, Status, MPIerror )
      mm = 0
      do ispin = 1, nspin
        do ii = 1, DCsic(i)
          io = DCinvp(nn+ii)
          call GlobalToLocalOrb(io,Node,Nodes,iio)
          Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio),ispin) =    &
             Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio),ispin) + &
             buffer(mm+1:mm+numVs(iio))
          mm = mm + numVs(iio)
        enddo
      enddo
    else
      mm = 0
      do ispin = 1, nspin
        do ii = 1, DCsic(i)
          io  = DCinvp(nn+ii)
          iio = NeedDscfL(io)
          buffer(mm+1:mm+numdl(iio)) = &
                VsL(listdlptr(iio)+1:listdlptr(iio)+numdl(iio),ispin)
          mm = mm + numdl(iio)
        enddo
      enddo
      call MPI_Send( buffer, mm, MPI_double_precision, DCsrc(i), 1, &
                     MPI_Comm_World, MPIerror )
    endif
    nn = nn + DCsic(i)
  enddo
  call de_alloc( buffer, 'buffer', 'meshdscf' )
#else
  ! Serial execution
  ! Add those elements that are needed locally to the values already
  ! stored in the orbital oriented array
  do ispin = 1,nspin
    do i = 1,nuo
      iu = NeedDscfL(i)
      if ( iu > 0 ) then
        Vs(listVsptr(i)+1:listVsptr(i)+numVs(i),ispin) = &
          Vs(listVsptr(i)+1:listVsptr(i)+numVs(i),ispin) + &
          VsL(listdlptr(iu)+1:listdlptr(iu)+numVs(i),ispin)
      endif
    enddo
  enddo
#endif
end subroutine matrixMtoO

subroutine matrixMtoOC( maxnvl, maxnv, numVs, listVsptr, nuo, VsL, Vs )
!********************************************************************
! Transforms a matrix which is distributed by mesh points to a matrix
! that is distributed by a block cyclic distribution over the orbitals
! and adds it to an existing array of this form.
! Maybe just overload MtoO?
!*********************** INPUT **************************************
! integer maxnvl          : First dimension of VsL and maximum number
!                           of nonzero elements in VsL
! integer maxnv           : First dimension of Vs and maximum number
!                           of nonzero elements in Vs
! integer numVs(nuo)      : Number of non-zero elements in row of Vs
! integer listVsptr(nuo)  : Pointer to start of rows in Vs
! integer nuo             : Local no. of orbitals in unit cell
! real*8  VsL(maxnvl,2)   : Mesh contribution to be added to Vs
! ******************** INPUT AND OUTPUT *******************************
! complex*8  Vs(maxnv)    : Value of nonzero elements in each row of Vs
!                           to which the matrix elements are
!                           summed up
!*********************************************************************
  use precision
  use alloc, only: re_alloc, de_alloc
#ifdef MPI
  use mpi_siesta
  use parallel,     only : Node, Nodes
  use parallelsubs, only : WhichNodeOrb, GlobalToLocalOrb, LocalToGlobalOrb
  use m_dscfComm
#endif

  implicit none

  integer    , intent(in) :: maxnv, maxnvl, nuo, numVs(nuo), listVsptr(nuo)
  real(dp)   , intent(in) :: VsL(maxnvl,2)
  complex(dp), intent(inout) :: Vs(maxnv)

  integer :: i, iu, irelim
#ifdef MPI
  integer           :: ii, MPIerror, Status(MPI_Status_Size), nn, mm, io, iio
  real(dp), pointer :: buffer(:)

  ! Parallel execution  1
  nullify(buffer) ! Allocate a buffer to Send/Receive data
  call re_alloc( buffer, 1, DCmaxnd*2, 'buffer', 'meshdscf' )

  ! Copy the data that is in the current process from VsL to Vs
  do ii = 1, DCself
    io = DCinvp(ii)
    call GlobalToLocalOrb(io,Node,Nodes,iio)
    iu = NeedDscfL(io)
    Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio)) = &
       Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio)) + &
       cmplx(VsL(listdlptr(iu)+1:listdlptr(iu)+numdl(iu),1), &
             VsL(listdlptr(iu)+1:listdlptr(iu)+numdl(iu),2), kind=dp)
    enddo
    nn = DCself

    ! Send or receive the data from/to other processes
    do i = 1, DCsize
      ! The communication is from dst to src
      if (DCsrc(i) == Node) then
        mm = 0
        do ii= 1, DCsic(i)
        io = DCinvp(nn+ii)
        call GlobalToLocalOrb(io,Node,Nodes,iio)
        mm = mm + numVs(iio)
      enddo
      mm = mm*2
      call mpi_recv( buffer, mm, MPI_double_precision, DCdst(i), 1, &
                     MPI_Comm_world, Status, MPIerror )
      mm = 0
      do irelim = 1, 2
        do ii= 1, DCsic(i)
          io = DCinvp(nn+ii)
          call GlobalToLocalOrb(io,Node,Nodes,iio)
          if( irelim .eq. 1) then
            Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio)) = &
               Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio)) + &
               buffer(mm+1:mm+numVs(iio)) * cmplx(1.0,0.0,kind=dp)
          elseif( irelim .eq. 2) then
            Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio)) = &
               Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio)) + &
               buffer(mm+1:mm+numVs(iio)) * cmplx(0.0,1.0,kind=dp)
          endif
          mm = mm + numVs(iio)
        enddo
      enddo
    else
      mm = 0
      do irelim = 1, 2
        do ii= 1, DCsic(i)
          io = DCinvp(nn+ii)
          iio = NeedDscfL(io)
          buffer(mm+1:mm+numdl(iio)) = &
             VsL(listdlptr(iio)+1:listdlptr(iio)+numdl(iio),irelim)
          mm = mm + numdl(iio)
        enddo
      enddo
      call MPI_Send( buffer, mm, MPI_double_precision, DCsrc(i), 1, &
                     MPI_Comm_World, MPIerror )
    endif
    nn = nn + DCsic(i)
  enddo
  call de_alloc( buffer, 'buffer', 'meshdscf' )
#else
! Serial execution
! Add those elements that are needed locally to the values already
! stored in the orbital oriented array
  do i = 1,nuo
    iu = NeedDscfL(i)
    if (iu.gt.0) then
      Vs(listVsptr(i)+1:listVsptr(i)+numVs(i)) = &
        Vs(listVsptr(i)+1:listVsptr(i)+numVs(i)) + &
        cmplx(VsL(listdlptr(iu)+1:listdlptr(iu)+numVs(i),1), &
              VsL(listdlptr(iu)+1:listdlptr(iu)+numVs(i),2),kind=dp)
    endif
  enddo
#endif
end subroutine matrixMtoOC

subroutine dscfComm( nuotot, nrowsDscfL, NeedDscfL )
! Precomputes the needed communications to transform a matrix
! that is distributed by orbitals to one distributed by mesh
! ==================================================================
!
! INPUT:
!   integer nuotot            : Total number of basis orbitals in unit cell
!   integer nrowsDscfL        : Local number of rows of matrix DSCF
!   integer NeedDscfL(nuotot) : Permutation vector of orbitals from global to local.
!
! OUTPUT:
!   The output values are in the module.
!
! BEHAVIOR:
!   Count the number of orbitals that we should receive from every process.
!   Create a list of communications that every process should do. The process 0
!   receives all of the communications and calls scheduleComm to planify the
!   communication schedule. The rest of processes receive the schedule from
!   from process 0.
  use precision,    only : dp
  use parallel,     only : NODE, NODES
  use parallelsubs, only : GlobalToLocalOrb, WhichNodeOrb
  use alloc,        only : re_alloc, de_alloc
  use scheComm
#ifdef MPI
  use mpi_siesta
#endif
  implicit none
  integer, intent(in) :: nuotot, nrowsDscfL, NeedDscfL(nuotot)

  integer          :: ii, io, ANode, BNode, PP, ncom, com, pos, nn
  integer, pointer :: neights(:), Gneights(:,:), src(:), dst(:), sereBUF(:), &
                      procSrc(:), invpTmp(:), invp(:), xneights(:)
  type(COMM_T)     :: comm
#ifdef MPI
  integer          :: MPIerror, Status(MPI_Status_Size)
#endif

  nullify( neights, xneights, invpTmp, invp, procSrc )
  call re_alloc( xneights, 0, NODES     , 'xneights', 'dscfComm' )
  call re_alloc( invp    , 1, nrowsDscfL, 'invp'    , 'dscfComm' )
  call re_alloc( neights , 0, NODES-1   , 'neights' , 'dscfComm' )
  call re_alloc( invpTmp , 1, nrowsDscfL, 'invpTmp' , 'dscfComm' )
  call re_alloc( procSrc , 1, nrowsDscfL, 'procSrc' , 'dscfComm' )
  neights = 0
  ii      = 0

  ! Count the number of rows of DSCFL that belongs to each domain
  ! Create a permutation vector in order to recover the original
  ! ID of every orbital. Associated to every orbital there is a PID.
  do io = 1, nuotot
    if (NeedDscfL(io) == 0) cycle

    call WhichNodeOrb(io,Nodes,BNode)
    neights(BNode) = neights(BNode) + 1
    ii             = ii + 1
    invpTmp(ii)    = io
    procSrc(ii)    = BNode
  enddo

  ! Reorder the permutation vector giving its PID
  xneights(0) = 1
  do BNode = 1, NODES
    xneights(BNode) = xneights(BNode-1) + neights(BNode-1)
  enddo
  do io = 1, nrowsDscfL
    BNode           = procSrc(io)
    ii              = xneights(BNode)
    invp(ii)        = invpTmp(io)
    xneights(BNode) = xneights(BNode) + 1
  enddo
  xneights(0) = 1
  do BNode = 1, NODES
    xneights(BNode) = xneights(BNode-1) + neights(BNode-1)
  enddo

  call de_alloc( invpTmp, 'invpTmp', 'dscfComm' )
  call de_alloc( procSrc, 'procSrc', 'dscfComm' )

  ! Compute the communications needed. The master process will gather
  ! the vector "neights" from all the other processes
  nullify( Gneights )
  if ( Node == 0 ) then
    call re_alloc( Gneights, 0, NODES-1, 0, NODES-1, 'Gneights', 'dscfComm' )
  else
    call re_alloc( Gneights, 0,       0, 0,       0, 'Gneights', 'dscfComm' )
  endif

#ifdef MPI
  call MPI_Gather( neights, Nodes, MPI_INTEGER, Gneights(0,0), Nodes, &
                   MPI_INTEGER, 0, MPI_COMM_WORLD, MPIerror )
#else
  Gneights(0,0) = neights(0)
#endif
  call de_alloc( neights, 'neights', 'dscfComm' )

  if (Node == 0) then
    ! Count the number of communications
    ncom = 0
    do ANode = 0, Nodes-1
    do BNode = 0, Nodes-1
      if ((Anode /= BNode) .and. (Gneights(BNode,ANode) /= 0) ) ncom = ncom + 1
    enddo
    enddo

    nullify( src, dst )
    call re_alloc( src, 1, ncom, 'src', 'dscfComm' )
    call re_alloc( dst, 1, ncom, 'dst', 'dscfComm' )

    ! Compute the communications
    ncom = 0
    do ANode = 0, Nodes-1
    do BNode = 0, Nodes-1
      if ( (Anode /= BNode) .and. (Gneights(BNode,ANode) /= 0) ) then
        ncom = ncom + 1
        src(ncom) = BNode+1
        dst(ncom) = ANode+1
      endif
    enddo
    enddo

    comm%np = Nodes
    ! reschedule the communications in order to minimize the time
    call scheduleComm( ncom, src, dst, comm )

    nullify( sereBUF )
    call re_alloc( sereBUF, 1, comm%ncol*3, 'sereBUF', 'dscfComm' )

    ! Send the communication scheduling to the other processes
    do PP = 2, Nodes
      com = 0
      do io = 1, comm%Ncol
        if ( comm%ind(io,PP) /= 0) com = com + 1
      enddo
      Ncom = com

      com = 0
      do io = 1, comm%Ncol
        pos = comm%ind(io,PP)
        if (pos /= 0) then
          com = com + 1
          ANode = src(pos)-1
          BNode = dst(pos)-1
          sereBUF(com       ) = ANode
          sereBUF(com+  Ncom) = BNode
          sereBUF(com+2*Ncom) = Gneights(ANode,BNode)
        endif
      enddo
#ifdef MPI
      call MPI_Send( Ncom,         1, MPI_integer, PP-1, 1, MPI_Comm_World, &
                     MPIerror )
      call MPI_Send( sereBUF, Ncom*3, MPI_integer, PP-1, 1, MPI_Comm_World, &
                     MPIerror )
#endif
    enddo
    call de_alloc( sereBUF, 'sereBUF', 'dscfComm' )

    ! Compute the master communication scheduling
    PP  = 1
    com = 0
    do io= 1, comm%Ncol
      if (comm%ind(io,PP).ne.0) com = com + 1
    enddo
    DCsize = com

    nullify(DCBuffer)
    call re_alloc( DCBuffer, 1, DCsize*3, 'DCBuffer', 'dscfComm' )

    DCsrc => DCBuffer(         1:  DCsize)
    DCdst => DCBuffer(  DCsize+1:2*DCsize)
    DCsic => DCBuffer(2*DCsize+1:3*DCsize)

    com = 0
    do io= 1, comm%Ncol
      pos = comm%ind(io,PP)
      if (pos.ne.0) then
        com = com + 1
        ANode = src(pos)-1
        BNode = dst(pos)-1
        DCsrc(com) = ANode
        DCdst(com) = BNode
        DCsic(com) = Gneights(ANode,BNode)
      endif
    enddo

    call de_alloc( comm%ind, 'comm%ind', 'scheComm' )
    call de_alloc( src, 'src', 'dscfComm' )
    call de_alloc( dst, 'dst', 'dscfComm' )
  else ! Others: receive the communication scheduling computed by the master
#ifdef MPI
    call mpi_recv( DCsize  ,        1, MPI_integer, 0,  1, MPI_Comm_world, &
                   Status, MPIerror )
#endif
    nullify( DCBuffer )
    call re_alloc( DCBuffer, 1, DCsize*3, 'DCBuffer', 'dscfComm' )

#ifdef MPI
    call mpi_recv( DCBuffer, DCsize*3, MPI_integer, 0,  1, MPI_Comm_world, &
                   Status, MPIerror )
#endif
    DCsrc => DCBuffer(         1:  DCsize)
    DCdst => DCBuffer(  DCsize+1:2*DCsize)
    DCsic => DCBuffer(2*DCsize+1:3*DCsize)
  endif

  call de_alloc( Gneights, 'Gneights', 'dscfComm' )
  ! Compute the number of elements that we should copy from DSCF to
  ! DSCFL, including the data that is in the current process, the data
  ! that we should send to other processes and the data that we should
  ! recieve from other processes.
  DCself  = xneights(Node+1) - xneights(Node)
  DCtotal = DCself
  do ii = 1, DCsize
    DCtotal = DCtotal + DCsic(ii)
  enddo

  ! Create a permutation vector that allows us to know the original ID
  ! of every orbital that we should send, receive or copy.
  nullify( DCinvp )
  call re_alloc( DCinvp, 1, DCtotal, 'DCinvp', 'dscfComm' )
  io               = xneights(Node)
  DCinvp(1:DCself) = invp(io:io+DCself-1)
  nn               = DCself+1

#ifdef MPI
  do ii= 1, DCsize
    if (DCsrc(ii).eq.Node) then
      call mpi_recv( DCinvp(nn), DCsic(ii), MPI_integer, DCdst(ii), 1, &
                     MPI_Comm_world, Status, MPIerror )
    else
      io = xneights(DCsrc(ii))
      DCinvp(nn:nn+DCsic(ii)-1) = invp(io:io+DCsic(ii)-1)
      call MPI_Send( invp(io)  , DCsic(ii), MPI_integer, DCsrc(ii), 1, &
                     MPI_Comm_World, MPIerror )
    endif
    nn = nn + DCsic(ii)
  enddo
#endif

  call de_alloc( xneights, 'xneights', 'dscfComm' )
  call de_alloc( invp    , 'invp'    , 'dscfComm' )

  DCmax = 0
  do ii = 1, DCsize
    DCmax = max(DCmax, DCsic(ii))
  enddo
end subroutine dscfComm



end module meshdscf_prim


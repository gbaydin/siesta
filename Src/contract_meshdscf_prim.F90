!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
! This is basically the primitive space version of meshdscf.
! It is only used by vmat_prim. Despite the name, what it really
! does is distributing the Hamiltonian terms in the mesh and
! moving data between mesh and global matrix forms.
!
module meshdscf_prim
  use precision, only: dp
  implicit none

!! Dscf related variables for parallel distributed form.
!!
! Originally form meshdscf:
  integer,  public, save          :: nrowsDscfL
    !! Number of rows of DscfL.
  integer,  public, save, pointer :: listdl(:)
    !! List of non-zero elements in a row of DscfL (size sum(numdl)).
  integer,  public, save, pointer :: listdlptr(:)
    !! Pointer to row in listdl (size nrowsDscfL).
  integer,  public, save, pointer :: NeedDscfL(:)
    !! Pointer as to whether a row of Dscf is needed in DscfL (size nuotot).
  integer,  public, save, pointer :: numdl(:)
    !! Number of non-zero elements in a row of DscfL (size nrowsDscfL).
  real(dp), public, save, pointer :: DscfL(:,:)
    !! Local copy of Dscf elements needed for the local mesh.
    !! Size is (maxndl, nrowsDscfL).

  ! Variables for parallel communication management.
  ! Originally from m_dscfcomm:
  integer, save          :: DCsize
    !! Number of communications.
  integer, save          :: DCself
    !! Number of orbitals that the current process keeps.
  integer, save          :: DCtotal
    !! Total Number of orbitals of the local matrix.
  integer, save          :: DCmax
    !! Maximum number of orbitals that we should send or
    !! receive from/to another process.
  integer, save          :: DCmaxnd
    !! Maximum size of matrix that we should send/receive
    !! from/to another process.
  integer, save, pointer :: DCBuffer(:)
    !! Buffer for information exchage between nodes.
  integer, save, pointer :: DCsrc(:)
    !! Process ID of the source.
  integer, save, pointer :: DCdst(:)
    !! Process ID of the destination.
  integer, save, pointer :: DCsic(:)
    !! Number of orbitals to send/receive.
  integer, save, pointer :: DCinvp(:)
    !! Permutation vector used to transform the received data
    !! to the local ordering.

  ! Routines and procedures.
  public :: matrixOtoM_pr, matrixMtoO_pr
  public :: CreateLocalDscfPointers_pr, resetDscfPointers_pr

  interface matrixMtoO_pr
    !! Interface for complex and real cases.
    module procedure matrixMtoOR
    module procedure matrixMtoOC
  end interface matrixMtoO_pr

  private :: dscfComm

  ! Auxiliary variables.
  private
  logical, save          :: first_time = .true.
    !! First time this module is called.
contains

subroutine resetDscfPointers_pr( )
  !! Deallocates all module arrays.
  use alloc, only : de_alloc
  implicit none
  call de_alloc( DCBuffer,  'DCBuffer',  'dscfComm' )
  call de_alloc( DCinvp,    'DCinvp',    'dscfComm' )
  call de_alloc( listdl,    'listdl',    'meshdscf' )
  call de_alloc( listdlptr, 'listdlptr', 'meshdscf' )
  call de_alloc( NeedDscfL, 'NeedDscfL', 'meshdscf' )
  call de_alloc( numdl,     'numdl',     'meshdscf' )
  call de_alloc( DscfL,     'DscfL',     'meshdscf' )
end subroutine resetDscfPointers_pr

subroutine CreateLocalDscfPointers_pr( nmpl, nuotot, numd, listdptr, listd )
  !! Calculates the values of the orbitals at the mesh points. It also
  !! computes the communications needed to move data ordered by orbitals to
  !! data ordered by mesh (function dscfComm). 
  !!
  ! Input :
  !   integer nmpl          : Number of mesh points in unit cell locally
  !   integer nuotot        : Total number of basis orbitals in unit cell
  !   integer numd(nuo)     : Number of nonzero Hamiltonian matrix elements for
  !                           matrix row
  !   integer listdptr(nuo) : Pointer to start of rows of Hamiltonian
  !   integer listd(maxnh)  : Nonzero-H-matrix element column indexes for each
  !                           matrix row
  !
  ! Output :
  !   All output quantities are in the module meshdscf
  !
  use alloc       , only : re_alloc, de_alloc
  use atomlist    , only : indxupr
  use meshphi     , only : endphtpr, lstphtpr
  use parallel    , only : Node, Nodes
  use parallelsubs, only : GlobalToLocalPrim
#ifdef MPI
  use mpi_siesta  , only : MPI_SEND, MPI_RECV, MPI_STATUS_SIZE, &
                           MPI_COMM_WORLD, MPI_INTEGER
#endif

  implicit none
  integer, intent(in) :: nmpl
    !! Number of mesh points in unit cell locally.
  integer, intent(in) :: nuotot
    !! Total number of basis orbitals in unit cell.
  integer, intent(in) :: numd(*)
    !! Number of nonzero Hamiltonian matrix elements for matrix row.
  integer, intent(in) :: listdptr(*)
    !! Pointer to start of rows of Hamiltonian.
  integer, intent(in) :: listd(*)
    !! Nonzero-H-matrix element column indexes for each matrix row.

  integer          :: ii, io, iio, ip, imp, iu, numdele, maxndmax, nsize, &
                      nn, mm
  integer, pointer :: ibuffer(:)

#ifdef MPI
  integer :: MPIerror, Status(MPI_STATUS_SIZE)
#endif

#ifdef DEBUG
  call write_debug( '      PRE CreateLocalDscfPointers' )
#endif

  if ( first_time ) then
    first_time = .false.
  else
    call resetDscfPointers_pr( )
  endif
  nullify( NeedDscfL, listdl, listdlptr, numdl )

  ! Create pointer as to whether a given row of DscfL is needed in NeedDscfL
  ! This pointer is never deallocated...
  call re_alloc( NeedDscfL, 1, nuotot, 'NeedDscfL', 'meshdscf' )

  NeedDscfL(:) = 0
  do ip = 1, nmpl
    do imp = 1+endphtpr(ip-1), endphtpr(ip)
      io = lstphtpr(imp)
      iu = indxupr(io)
      NeedDscfL(iu) = 1
    enddo
  enddo
  nrowsDscfL = 0

  do io = 1, nuotot
    if ( NeedDscfL(io) == 1 ) then
      nrowsDscfL    = nrowsDscfL + 1
      NeedDscfL(io) = nrowsDscfL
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
    call GlobalToLocalPrim( io, Node, Nodes, iio )
    numdele              = numd(iio)
    numdl(NeedDscfL(io)) = numdele
  enddo

  nn       = DCself + 1
  maxndmax = 0
#ifdef MPI
  do ip = 1, DCsize ! For all the needed communications
    numdele = 0
    if ( DCsrc(ip) == Node ) then
      ! If this is the source node, copy data into a buffer and send it to
      ! the receiver.
      do ii = 1, DCsic(ip)
        io = DCinvp(nn)
        call GlobalToLocalPrim( io, Node, Nodes, iio )
        ibuffer(ii) = numd(iio)
        numdele = numdele + ibuffer(ii)
        nn = nn + 1
      enddo
      call MPI_SEND( ibuffer, DCsic(ip), MPI_INTEGER,  DCdst(ip), 1, &
                     MPI_COMM_WORLD, MPIerror )
    else
      ! If this is the destination node, receive data from source node.
      call MPI_RECV( ibuffer, DCsic(ip), MPI_INTEGER, DCsrc(ip),  1, &
                     MPI_COMM_WORLD, Status, MPIerror )
      do ii = 1, DCsic(ip)
        io                   = DCinvp(nn)
        numdl(NeedDscfL(io)) = ibuffer(ii)
        numdele              = numdele + ibuffer(ii)
        nn                   = nn + 1
      enddo
    endif
    if ( numdele > maxndmax ) maxndmax = numdele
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
  if ( nrowsDscfL > 0 ) nsize = listdlptr(nrowsDscfL)+numdl(nrowsDscfL)
  call re_alloc( listdl, 1, nsize, 'listdl', 'meshdscf' )

  ! Distribute information about listd globally
  ! Use communications scheduling precomputed in dscfComm
  nullify( ibuffer )
  call re_alloc( ibuffer, 1, DCmaxnd, 'ibuffer', 'meshdscf' )

  ! This data is in the current process. No communications needed
  do ii = 1, DCself
    io = DCinvp(ii)
    call GlobalToLocalPrim( io, Node, Nodes, iio )
    iu = NeedDscfL(io)
    do ip = 1, numd(iio)
      listdl(listdlptr(iu)+ip) = listd(listdptr(iio)+ip)
    enddo
  enddo

  nn = DCself + 1
#ifdef MPI
  do ip = 1, DCsize
    ! For all the needed communications
    if ( DCsrc(ip) == Node ) then
      ! If this is the source node, copy data into a buffer and send it to the
      ! receiver.
      mm = 0
      do ii = 1, DCsic(ip)
        io = DCinvp(nn)
        call GlobalToLocalPrim( io, Node, Nodes, iio )
        ibuffer(mm+1:mm+numd(iio)) = &
            listd(listdptr(iio)+1: listdptr(iio)+numd(iio))
        mm = mm + numd(iio)
        nn = nn + 1
      enddo
      call MPI_SEND( ibuffer, mm, MPI_INTEGER, DCdst(ip), 1, MPI_COMM_WORLD, &
                     MPIerror )
    else
      ! If this is the destination node, receive data from source node.
      mm = 0
      do ii = 0, DCsic(ip)-1
        io = DCinvp(nn+ii)
        mm = mm + numdl(NeedDscfL(io))
      enddo
      call MPI_RECV( ibuffer, mm, MPI_INTEGER, DCsrc(ip), 1, MPI_COMM_WORLD, &
                     Status, MPIerror )
      mm = 0
      do ii = 1, DCsic(ip)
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
end subroutine CreateLocalDscfPointers_pr

subroutine matrixOtoM_pr( maxnd, numd, listdptr, maxndl, nuo, nspin, Dscf, DscfL )
  !! Transforms a matrix which is distributed by block cyclic distribution of
  !! orbitals to a matrix that contains all the orbital rows needed for a mesh
  !! point distribution over the nodes.
  !
  ! Input:
  !   integer maxnd             : First dimension of Dscf.
  !   integer numd(nuo)         : Number of non-zero elements in row of Dscf.
  !   integer listdptr(nuo)     : Pointer to start of rows in Dscf.
  !   integer maxndl            : First dimension of DscfL.
  !   integer nuo               : Local no. of orbitals in unit cell.
  !   integer nspin             : Number of spin components.
  !   real*8  Dscf(maxnd,nspin) : Matrix in orbital distributed form.
  !
  ! Output:
  !   real*8  DscfL(maxndl,nspin) : Matrix in mesh distributed form.

  use alloc       , only : re_alloc, de_alloc
  use precision   , only : dp
#ifdef MPI
  use mpi_siesta  , only : MPI_SEND, MPI_RECV, MPI_STATUS_SIZE, &
                           MPI_COMM_WORLD, MPI_double_precision
  use parallel    , only : Node, Nodes
  use parallelsubs, only : GlobalToLocalPrim
#endif

  implicit none
  integer, intent(in)  :: maxnd
    !! First dimension of Dscf.
  integer, intent(in)  :: maxndl
    !! First dimension of DscfL.
  integer, intent(in)  :: nspin
    !! Number of spin components.
  integer, intent(in)  :: nuo
    !! Local no. of orbitals in unit cell.
  integer, intent(in)  :: numd(nuo)
    !! Number of non-zero elements in row of Dscf.
  integer, intent(in)  :: listdptr(nuo)
    !! Pointer to start of rows in Dscf.
  real(dp),intent(in)  :: Dscf(maxnd,nspin)
    !! Matrix in orbital distributed form.
  real(dp),intent(out) :: DscfL(maxndl,nspin)
    !! Matrix in mesh distributed form.

  integer           :: io, ispin, ii
#ifdef MPI
  integer           :: i, iu, mm, nn, iio, MPIerror, Status(MPI_STATUS_SIZE)
  real(dp), pointer :: buffer(:)
#endif

#ifdef MPI
  ! Allocate local Dscf storage array
  nullify(buffer)
  call re_alloc( buffer, 1, DCmaxnd*nspin, 'buffer', 'meshdscf' )

  ! Copy the data that is in the current process
  do ii = 1, DCself
    io = DCinvp(ii)
    call GlobalToLocalPrim( io, Node, Nodes, iio )
    iu = NeedDscfL(io)
    do ispin = 1,nspin
      DscfL(listdlptr(iu)+1:listdlptr(iu)+numdl(iu),ispin) = &
           Dscf(listdptr(iio)+1:listdptr(iio)+numd(iio),ispin)
    enddo
  enddo
  nn = DCself

  ! Send or receive the data from/to other processes
  do i = 1, DCsize
    if ( DCsrc(i) == Node ) then
      mm = 0
      do ispin = 1,nspin
        do ii = 1, DCsic(i)
          io = DCinvp(nn+ii)
          call GlobalToLocalPrim( io, Node, Nodes, iio )
          buffer(mm+1:mm+numd(iio)) = &
                      Dscf(listdptr(iio)+1: listdptr(iio)+numd(iio),ispin)
          mm = mm + numd(iio)
        enddo
      enddo
      call MPI_SEND( buffer, mm, MPI_double_precision, DCdst(i), 1, &
                     MPI_COMM_WORLD, MPIerror )
    else
      mm = 0
      do ii = 1, DCsic(i)
        io = DCinvp(nn+ii)
        iu = NeedDscfL(io)
        mm = mm + numdl(iu)
      enddo
      mm = mm * nspin
      call MPI_RECV( buffer, mm, MPI_double_precision, DCsrc(i), 1, &
                     MPI_COMM_WORLD, Status, MPIerror )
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
      if ( ii >  0 ) &
        DscfL(listdlptr(ii)+1:listdlptr(ii)+numdl(ii),ispin) = &
              Dscf(listdptr(io)+1:listdptr(io)+numdl(ii),ispin)
    enddo
  enddo
#endif
end subroutine matrixOtoM_pr

subroutine matrixMtoOR( maxnvl, maxnv, numVs, listVsptr, nuo, nspin, VsL, Vs )
  !! Transforms a matrix which is distributed by mesh points to a matrix
  !! that is distributed by a block cyclic distribution over the orbitals
  !! and adds it to an existing array of this form.
  !
  ! Input:
  !   integer maxnvl           : First dimension of VsL and maximum number of
  !                              nonzero elements in VsL.
  !   integer maxnv            : First dimension of Vs and maximum number of
  !                              nonzero elements in Vs.
  !   integer numVs(nuo)       : Number of non-zero elements in row of Vs.
  !   integer listVsptr(nuo)   : Pointer to start of rows in Vs.
  !   integer nuo              : Local number of orbitals in unit cell.
  !   integer nspin            : Number of spin components.
  !   real*8  VsL(maxnvl,nspin): Mesh contribution to be added to Vs.
  !
  ! Input/Output:
  !   real*8  Vs(maxnv,nspin)  : Value of nonzero elements in each row of Vs to
  !                              which the matrix elements are added up.

  use alloc       , only : re_alloc, de_alloc
  use precision   , only : dp

#ifdef MPI
  use mpi_siesta  , only : MPI_SEND, MPI_RECV, MPI_STATUS_SIZE,  &
                           MPI_COMM_WORLD, MPI_double_precision
  use parallel    , only : Node, Nodes
  use parallelsubs, only : GlobalToLocalPrim
#endif

  implicit none
  integer , intent(in)    :: maxnv
    !! First dimension of Vs and maximum number of nonzero elements in Vs.
  integer , intent(in)    :: maxnvl
    !! First dimension of VsL and maximum number of nonzero elements in VsL.
  integer , intent(in)    :: nspin
    !! Number of spin components.
  integer , intent(in)    :: nuo
    !! Local number of orbitals in unit cell.
  integer , intent(in)    :: numVs(nuo)
    !! Number of non-zero elements in row of Vs.
  integer , intent(in)    :: listVsptr(nuo)
    !! Pointer to start of rows in Vs.
  real(dp), intent(in)    :: VsL(maxnvl,nspin)
    !! Mesh contribution to be added to Vs.
  real(dp), intent(inout) :: Vs(maxnv,nspin)
    !! Value of nonzero elements in each row of Vs to which the matrix
    !! elements are added up.

  integer :: i, iu, ispin
#ifdef MPI
  integer           :: ii, MPIerror, Status(MPI_STATUS_SIZE), nn, mm, io, iio
  real(dp), pointer :: buffer(:)
#endif

#ifdef MPI
  nullify(buffer) ! Buffer for send-receive.
  call re_alloc( buffer, 1, DCmaxnd*nspin, 'buffer', 'meshdscf' )

  ! Copy the data that is in the current process from VsL to Vs
  do ii = 1, DCself
    io = DCinvp(ii)
    call GlobalToLocalPrim( io, Node, Nodes, iio )
    iu = NeedDscfL(io)
    do ispin = 1,nspin
      Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio),ispin) =       &
            Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio),ispin) + &
            VsL(listdlptr(iu)+1:listdlptr(iu)+numdl(iu),ispin)
    enddo
  enddo
  nn = DCself

  ! Send or receive the data from/to other processes
  do i = 1, DCsize
    ! The communication is from dst to src
    if ( DCsrc(i) == Node ) then
      mm = 0
      do ii = 1, DCsic(i)
        io = DCinvp(nn+ii)
        call GlobalToLocalPrim( io, Node, Nodes, iio )
        mm = mm + numVs(iio)
      enddo
      mm = mm * nspin
      call MPI_RECV( buffer, mm, MPI_double_precision, DCdst(i), 1, &
                     MPI_COMM_WORLD, Status, MPIerror )
      mm = 0
      do ispin = 1, nspin
        do ii = 1, DCsic(i)
          io = DCinvp(nn+ii)
          call GlobalToLocalPrim( io, Node, Nodes, iio )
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
      call MPI_SEND( buffer, mm, MPI_double_precision, DCsrc(i), 1, &
                     MPI_COMM_WORLD, MPIerror )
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
end subroutine matrixMtoOR

subroutine matrixMtoOC( maxnvl, maxnv, numVs, listVsptr, nuo, VsL, Vs )
  !! Transforms a matrix which is distributed by mesh points to a matrix that is
  !! distributed by a block cyclic distribution over the orbitals and adds it to
  !! an existing array of this form.
  !
  ! Input:
  !   integer maxnvl          : First dimension of VsL and maximum number of
  !                             nonzero elements in VsL.
  !   integer maxnv           : First dimension of Vs and maximum number of
  !                             nonzero elements in Vs.
  !   integer numVs(nuo)      : Number of non-zero elements in row of Vs.
  !   integer listVsptr(nuo)  : Pointer to start of rows in Vs.
  !   integer nuo             : Local no. of orbitals in unit cell.
  !   real*8  VsL(maxnvl,2)   : Mesh contribution to be added to Vs.
  !
  ! Input/Output:
  !   complex*8  Vs(maxnv)    : Value of nonzero elements in each row of Vs to
  !                             which the matrix elements are added up.

  use alloc       , only : re_alloc, de_alloc
  use precision   , only : dp

#ifdef MPI
  use mpi_siesta  , only : MPI_SEND, MPI_RECV, MPI_STATUS_SIZE,  &
                           MPI_COMM_WORLD, MPI_double_precision
  use parallel    , only : Node, Nodes
  use parallelsubs, only : GlobalToLocalPrim
#endif

  implicit none
  integer    , intent(in)    :: maxnv
    !! First dimension of Vs and maximum number of nonzero elements in Vs.
  integer    , intent(in)    :: maxnvl
    !! First dimension of VsL and maximum number of nonzero elements in VsL.
  integer    , intent(in)    :: nspin
    !! Number of spin components.
  integer    , intent(in)    :: nuo
    !! Local number of orbitals in unit cell.
  integer    , intent(in)    :: numVs(nuo)
    !! Number of non-zero elements in row of Vs.
  integer    , intent(in)    :: listVsptr(nuo)
    !! Pointer to start of rows in Vs.
  real(dp)   , intent(in)    :: VsL(maxnvl,2)
    !! Mesh contribution to be added to Vs.
  complex(dp), intent(inout) :: Vs(maxnv,nspin)
    !! Value of nonzero elements in each row of Vs to which the matrix
    !! elements are added up.


  integer :: i, iu, irelim
#ifdef MPI
  integer           :: ii, MPIerror, Status(MPI_STATUS_SIZE), nn, mm, io, iio
  real(dp), pointer :: buffer(:)

  ! Parallel execution
  nullify(buffer) ! Allocate a buffer to Send/Receive data
  call re_alloc( buffer, 1, DCmaxnd*2, 'buffer', 'meshdscf' )

  ! Copy the data that is in the current process from VsL to Vs
  do ii = 1, DCself
    io = DCinvp(ii)
    call GlobalToLocalPrim( io, Node, Nodes, iio )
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
      if ( DCsrc(i) == Node ) then
        mm = 0
        do ii = 1, DCsic(i)
        io = DCinvp(nn+ii)
        call GlobalToLocalPrim( io, Node, Nodes, iio )
        mm = mm + numVs(iio)
      enddo
      mm = mm*2
      call MPI_RECV( buffer, mm, MPI_double_precision, DCdst(i), 1, &
                     MPI_COMM_WORLD, Status, MPIerror )
      mm = 0
      do irelim = 1, 2
        do ii = 1, DCsic(i)
          io = DCinvp(nn+ii)
          call GlobalToLocalPrim( io, Node, Nodes, iio )
          if ( irelim == 1 ) then
            Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio)) = &
               Vs(listVsptr(iio)+1:listVsptr(iio)+numVs(iio)) + &
               buffer(mm+1:mm+numVs(iio)) * cmplx(1.0,0.0,kind=dp)
          else if ( irelim == 2 ) then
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
        do ii = 1, DCsic(i)
          io = DCinvp(nn+ii)
          iio = NeedDscfL(io)
          buffer(mm+1:mm+numdl(iio)) = &
             VsL(listdlptr(iio)+1:listdlptr(iio)+numdl(iio),irelim)
          mm = mm + numdl(iio)
        enddo
      enddo
      call MPI_SEND( buffer, mm, MPI_double_precision, DCsrc(i), 1, &
                     MPI_COMM_WORLD, MPIerror )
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
    if ( iu > 0 ) then
      Vs(listVsptr(i)+1:listVsptr(i)+numVs(i)) = &
        Vs(listVsptr(i)+1:listVsptr(i)+numVs(i)) + &
        cmplx(VsL(listdlptr(iu)+1:listdlptr(iu)+numVs(i),1), &
              VsL(listdlptr(iu)+1:listdlptr(iu)+numVs(i),2),kind=dp)
    endif
  enddo
#endif
end subroutine matrixMtoOC

subroutine dscfComm( nuotot, nrowsDscfL, NeedDscfL )
  !! Precomputes the needed communications to transform a matrix that is
  !! distributed by orbitals to one distributed by mesh.
  !!
  ! INPUT:
  !   integer nuotot           : Total number of basis orbitals in unit cell.
  !   integer nrowsDscfL       : Local number of rows of matrix DSCF.
  !   integer NeedDscfL(nuotot): Permutation vector of orbitals, global->local.
  !
  ! OUTPUT:
  !   The output values are in the module.
  !
  ! BEHAVIOR:
  !! Counts the number of orbitals that we should receive from every process.
  !! Then creates a list of communications that every process should do. The
  !! process 0 receives all of the communications and calls scheduleComm to
  !! planify the communication schedule. Finally, the rest of processes receive
  !! the schedule from process 0.

  use alloc       , only : re_alloc, de_alloc
  use parallel    , only : NODE, NODES
  use parallelsubs, only : WhichNodePrim
  use precision   , only : dp
  use scheComm    , only : COMM_T, scheduleComm
#ifdef MPI
  use mpi_siesta  , only : MPI_GATHER, MPI_RECV, MPI_SEND, MPI_INTEGER, &
                           MPI_COMM_WORLD, MPI_STATUS_SIZE
#endif
  implicit none
  integer, intent(in) :: nuotot
    !! Total number of basis orbitals in unit cell.
  integer, intent(in) :: nrowsDscfL
    !! Local number of rows of matrix DSCF.
  integer, intent(in) :: NeedDscfL(nuotot)
    !! Permutation vector of orbitals, global to local.

  integer             :: ii, io, ANode, BNode, PP, ncom, com, pos, nn
  integer, pointer    :: neights(:), Gneights(:,:), src(:), dst(:), sereBUF(:),&
                         procSrc(:), invpTmp(:), invp(:), xneights(:)
  type(COMM_T)        :: comm
#ifdef MPI
  integer             :: MPIerror, Status(MPI_STATUS_SIZE)
#endif

  nullify( neights, xneights, invpTmp, invp, procSrc )
  call re_alloc( xneights, 0, NODES     , 'xneights', 'dscfComm' )
  call re_alloc( invp    , 1, nrowsDscfL, 'invp'    , 'dscfComm' )
  call re_alloc( neights , 0, NODES-1   , 'neights' , 'dscfComm' )
  call re_alloc( invpTmp , 1, nrowsDscfL, 'invpTmp' , 'dscfComm' )
  call re_alloc( procSrc , 1, nrowsDscfL, 'procSrc' , 'dscfComm' )
  neights = 0
  ii      = 0

  ! Count the number of rows of DSCFL that belongs to each domain.
  ! Create a permutation vector in order to recover the original
  ! ID of every orbital. Associated to every orbital there is a PID.
  do io = 1, nuotot
    if ( NeedDscfL(io) == 0 ) cycle

    call WhichNodePrim(io,Nodes,BNode)
    neights(BNode) = neights(BNode) + 1
    ii             = ii + 1
    invpTmp(ii)    = io
    procSrc(ii)    = BNode
  enddo

  ! Reorder the permutation vector given its PID
  ! Now invp contains the io needed sorted by the node
  ! index which contains that io. (i.e. first come all
  ! orbital indexes from node 0, then those from node 1,
  ! then node 2, etc.)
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
  call MPI_GATHER( neights, Nodes, MPI_INTEGER, Gneights(0,0), Nodes, &
                   MPI_INTEGER, 0, MPI_COMM_WORLD, MPIerror )
#else
  Gneights(0,0) = neights(0)
#endif
  call de_alloc( neights, 'neights', 'dscfComm' )

  if ( Node == 0 ) then
    ! Count the number of communications, avoiding the diagonal terms
    ! which refer to the same node.
    ncom = 0
    do ANode = 0, Nodes-1
    do BNode = 0, Nodes-1
      if ( (Anode /= BNode) .and. (Gneights(BNode,ANode) /= 0) ) ncom = ncom +1
    enddo
    enddo

    nullify( src, dst )
    call re_alloc( src, 1, ncom, 'src', 'dscfComm' )
    call re_alloc( dst, 1, ncom, 'dst', 'dscfComm' )

    ! Compute the communications, separating them between
    ! source (src) and destination (dst) for each communication.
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
        if ( comm%ind(io,PP) /= 0 ) com = com + 1
      enddo
      Ncom = com

      com = 0
      do io = 1, comm%Ncol
        pos = comm%ind(io,PP)
        if ( pos /= 0 ) then
          com = com + 1
          ANode = src(pos)-1
          BNode = dst(pos)-1
          sereBUF(com       ) = ANode
          sereBUF(com+  Ncom) = BNode
          sereBUF(com+2*Ncom) = Gneights(ANode,BNode)
        endif
      enddo
#ifdef MPI
      call MPI_SEND( Ncom,         1, MPI_INTEGER, PP-1, 1, MPI_COMM_WORLD, &
                     MPIerror )
      call MPI_SEND( sereBUF, Ncom*3, MPI_INTEGER, PP-1, 1, MPI_COMM_WORLD, &
                     MPIerror )
#endif
    enddo
    call de_alloc( sereBUF, 'sereBUF', 'dscfComm' )

    ! Compute the master communication scheduling
    PP  = 1
    com = 0
    do io = 1, comm%Ncol
      if ( comm%ind(io,PP) /= 0 ) com = com + 1
    enddo
    DCsize = com

    nullify(DCBuffer)
    call re_alloc( DCBuffer, 1, DCsize*3, 'DCBuffer', 'dscfComm' )

    DCsrc => DCBuffer(         1:  DCsize)
    DCdst => DCBuffer(  DCsize+1:2*DCsize)
    DCsic => DCBuffer(2*DCsize+1:3*DCsize)

    com = 0
    do io = 1, comm%Ncol
      pos = comm%ind(io,PP)
      if ( pos /= 0 ) then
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
    call MPI_RECV( DCsize  ,        1, MPI_INTEGER, 0,  1, MPI_COMM_WORLD, &
                   Status, MPIerror )
#endif
    nullify( DCBuffer )
    call re_alloc( DCBuffer, 1, DCsize*3, 'DCBuffer', 'dscfComm' )

#ifdef MPI
    call MPI_RECV( DCBuffer, DCsize*3, MPI_INTEGER, 0,  1, MPI_COMM_WORLD, &
                   Status, MPIerror )
#endif
    DCsrc => DCBuffer(         1:  DCsize)
    DCdst => DCBuffer(  DCsize+1:2*DCsize)
    DCsic => DCBuffer(2*DCsize+1:3*DCsize)
  endif

  call de_alloc( Gneights, 'Gneights', 'dscfComm' )
  ! Compute the number of elements that we should copy from DSCF to DSCFL,
  ! including the data that is in the current process, the data that we should
  ! send to other processes and the data that we should recieve from others.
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
  do ii = 1, DCsize
    if ( DCsrc(ii) == Node ) then
      call MPI_RECV( DCinvp(nn), DCsic(ii), MPI_INTEGER, DCdst(ii), 1, &
                     MPI_COMM_WORLD, Status, MPIerror )
    else
      io = xneights(DCsrc(ii))
      DCinvp(nn:nn+DCsic(ii)-1) = invp(io:io+DCsic(ii)-1)
      call MPI_SEND( invp(io)  , DCsic(ii), MPI_INTEGER, DCsrc(ii), 1, &
                     MPI_COMM_WORLD, MPIerror )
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


!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module contract_communicator
  !! This module handles the communication for those situations where contracted
  !! orbital data is needed for the primitive space, or vice-versa.
  !! Aside from trivial routines, this module sets up the communication between
  !! nodes to pass required data from the contracted orbital space (when calculating
  !! dE/da gradients) or the primitive space (when contracting a matrix).
  !
  ! This module is basically an adaptation of meshdscf.
  implicit none
  public :: setup_communicator   ! Sets up function communication.
  public :: destroy_communicator ! Resets and deallocates arrays.
  public :: matrix_comm_t
  public :: external_data_t

  private
  type matrix_comm_t
    !! This structure stores the indices for the
    !! communications performed by this node.
    integer :: comms     = 0 
      !! Number of communications.
    integer :: self_funs = 0
      !! Number of functions in this Node.
    integer :: cmax_funs = 0
      !! Max. number of functions to send/receive.
    integer :: tot_funs  = 0
      !! Total number of functions, including those received.
    integer :: maxmsize  = 0
      !! Maximum size (1D) of matrix to send/receive.
    
    integer, pointer, dimension(:) :: buf
      !! Buffer to contain data (size ?).
    integer, pointer, dimension(:) :: src
      !! ID of source Nodes (size comms).
    integer, pointer, dimension(:) :: dst
      !! ID of destination Nodes (size comms).
    integer, pointer, dimension(:) :: nfn
      !! Functions to send/receive from each communication (size comms).
    integer, pointer, dimension(:) :: loc_ind
      !! Converts received data to the local order (size matprims).
  end type matrix_comm_t

  type :: external_data_t
    !! This structure is used to store the data indeces needed from
    !! other Nodes.  
    integer :: nfun = 0
      !! The number of functions needed from an external source.

    integer, pointer, dimension(:) :: num
      !! "numh" array data coming from other nodes.
    integer, pointer, dimension(:) :: ptr
      !! "listhptr" data coming from other nodes.
    integer, pointer, dimension(:) :: lst
      !! "listh" data coming from other nodes.
  end type external_data_t

contains
  subroutine destroy_communicator( funComm, extFuns )
    !! Deallocates a given communicator data pair.
    use alloc, only : de_alloc
    implicit none
    type(matrix_comm_t)  , intent(inout) :: funComm
      !! Structure containing communication data.
    type(external_data_t), intent(inout) :: extFuns
      !! Structure cotaining data indices coming from other nodes.

    call de_alloc( funComm%buf    , "funComm%buf"    , "destroy_communicator" )
    call de_alloc( funComm%loc_ind, "funComm%loc_ind", "destroy_communicator" )
    nullify( funComm%buf, funComm%src, funComm%dst, funComm%nfn, funComm%loc_ind )

    call de_alloc( extFuns%num, "extFuns%num", "destroy_communicator" )
    call de_alloc( extFuns%ptr, "extFuns%ptr", "destroy_communicator" )
    call de_alloc( extFuns%lst, "extFuns%lst", "destroy_communicator" )
    nullify( extFuns%num, extFuns%ptr, extFuns%lst )
  end subroutine destroy_communicator

  subroutine setup_communicator( nAtoms, nFuncs, nFuncsB, iafunc, lastfunc, numM, &
                                 listM, listMptr, mode, funComm, extFuns )
    ! This routine performs similarily to dscfcomm.
    !!   We first store which functions are needed by each node, and thus the
    !! number of functions needed in an information exchange between them.
    !!   Then node 0 sets up the communication via schecomm, and distributes
    !! the relevant information to all other nodes.
    !!   Afterwards, we set up the following information:
    !!                             
    !!  * The number of functions that we already have in this node.
    !!  * The number of functions sent/received by each communication.
    !!  * The indices of both of those.
    !!  * The number of elements within each matrix column belonging to
    !!    that orbital, and the total for each communication. The maximum
    !!    between all communications sets the buffer size. This basically
    !!    involves exchanging the information in numh and listhptr.
    !!
    ! Input:
    !   nAtoms      : Total number of atoms in unit cell.
    !   nFuncs      : Total number of functions in unit cell that belong to
    !                 the data we need to exchange.
    !   nFuncsB     : Total number of functions in unit cell that belong to
    !                 the data we don't need to exchange.
    !   iafunc(*)   : Atom index corresponding to a given function B.
    !   lastfunc(*) : Index of the last function corresponding to a given atom.
    !   numM(*)     : Number of non-zero elements in row of matrix Mat.
    !   listMptr(*) : Pointer to start of rows in Mat.
    !   listM(*)    : Column index of Mat.
    !   mode        : When = 1, we transfer primitive to contracted data.
    !                 When = 2, we transfer contracted to primitive data.
    !
    ! Output:
    !   funComm     : Contains all of the node-communication related data.
    !   extFuns     : Contains all of the data needed from other nodes.
    !!
    !! As an example:
    !!
    !!   When dealing with matrix contraction, nFuncs refer to primitives and
    !!   nFuncsB to contracted orbitals. When dealing with dEda gradients, its
    !!   the other way around. In the first case mode == 1, and in the second
    !!   mode == 2.
    use alloc       , only : de_alloc, re_alloc
    use parallel    , only : Node, Nodes
    use parallelsubs, only : GlobalToLocalOrb, GlobalToLocalPrim, &
                             WhichNodeOrb, WhichNodePrim
    use scheComm    , only : COMM_T, scheduleComm
#ifdef MPI
    use mpi_siesta  , only : MPI_GATHER, MPI_RECV, MPI_SEND, MPI_INTEGER, &
                             MPI_COMM_WORLD, MPI_STATUS_SIZE
#endif

    implicit none
    integer              , intent(in)   :: nAtoms
      !! Total number of atoms in unit cell.
    integer              , intent(in)   :: nFuncs
      !! Total number of functions in unit cell that belong to
      !! the data we need to exchange.
    integer              , intent(in)   :: nFuncsB
      !! Total number of functions in unit cell that belong to
      !! the data we don't need to exchange.
    integer              , intent(in)   :: iafunc(nFuncsB)
      !! Atom index corresponding to a given function B.
    integer              , intent(in)    :: lastfunc(0:nAtoms)
      !! Index of the last function corresponding to a given atom.
    integer              , intent(in)    :: numM(*)
      !! Number of non-zero elements in row of matrix Mat.
    integer              , intent(in)    :: listM(*)
      !! Pointer to start of rows in Mat.
    integer              , intent(in)    :: listMptr(*)
      !! Column index of Mat.
    integer              , intent(in)    :: mode
      !! When = 1, we transfer primitive to contracted data.
      !! When = 2, we transfer contracted to primitive data.
    type(matrix_comm_t)  , intent(inout) :: funComm
      !! Contains all of the node-communication related data.
    type(external_data_t), intent(inout) :: extFuns
      !! extFuns     : Contains all of the data needed from other nodes.

    integer      :: io, ii, ifn, ifnL, ifnG, funsNeeded, funNode, iNode, &
                    NodeA, NodeB, nComm
    type(COMM_T) :: comm

#ifdef MPI
    integer      :: iRcv, numElems, nEle, MPIerror, Status(MPI_STATUS_SIZE)
    integer, pointer, dimension(:)   :: sndRcvBuffer
#endif
    integer, pointer, dimension(:)   :: hasFuns, funsGID, funsGtmp, &
                                        funsFromNode, NodeStart
    integer, pointer, dimension(:)   :: src, dst
    logical, pointer, dimension(:)   :: funAdded
    integer, pointer, dimension(:,:) :: nFunsExchanged

    if ( nodes == 1 ) return
    call timer('setup_communicator', 1)
    call destroy_communicator( funComm, extFuns )

    nullify( hasFuns, funsGtmp, funAdded, funsFromNode )
    call re_alloc( hasFuns , 1, nFuncs, 'hasFuns' , 'setup_communicator' )
    call re_alloc( funsGtmp, 1, nFuncs, 'funsGtmp', 'setup_communicator' )
    call re_alloc( funAdded, 1, nAtoms, 'funAdded', 'setup_communicator' )
    call re_alloc( funsFromNode, 0, Nodes-1, 'funsFromNode', &
                   'setup_communicator' )

    ! For each orbital, we look if a function is needed, and if so,
    ! we look for the Node containing that function. If it is in a
    ! different Node, we store that Node and the global function id.
    funsNeeded      = 0
    funsFromNode(:) = 0
    funAdded(:)     = .false.
    do ifn = 1, nFuncsB
      if ( mode == 1 ) call WhichNodeOrb(  ifn, Nodes, ii )
      if ( mode == 2 ) call WhichNodePrim( ifn, Nodes, ii )

      if ( ii /= Node ) cycle
      ii = iafunc(ifn)
      ! If we already added the functions from this atom, do not
      ! duplicate. This may (and will) happen since we run this loop
      ! repeatedly for each orbital, regardless of atom of origin.
      if ( funAdded(ii) ) cycle

      do ifnG = lastfunc(ii-1)+1, lastfunc(ii)
        if ( mode == 1 ) call WhichNodePrim( ifnG, Nodes, funNode )
        if ( mode == 2 ) call WhichNodeOrb(  ifnG, Nodes, funNode )

        funsFromNode(funNode) = funsFromNode(funNode) +1

        funsNeeded = funsNeeded +1
        hasFuns(funsNeeded)  = funNode
        funsGtmp(funsNeeded) = ifnG
      enddo

      funAdded(ii) = .true.
    enddo

    ! Given that we look only for those functions needed, this
    ! number is much smaller then 'all of the other functions'.
    extFuns%nfun = funsNeeded - funsFromNode(Node)

    ! We now sort the function ids according to the Node of procedence.
    ! The last value of NodeStart is the total number of functions.
    nullify( funsGID, NodeStart )
    call re_alloc( funsGID  , 1, funsNeeded, 'funsGID'  , &
                   'setup_communicator' )
    call re_alloc( NodeStart, 0, Nodes     , 'NodeStart', &
                   'setup_communicator' )

    NodeStart(0) = 1
    do iNode = 1, Nodes
      NodeStart(iNode) = NodeStart(iNode-1) + funsFromNode(iNode-1)
    enddo

    do ii = 1, funsNeeded
      funNode                     = hasFuns(ii)
      funsGID(NodeStart(funNode)) = funsGtmp(ii)
      NodeStart(funNode)          = NodeStart(funNode) +1
    enddo

    ! We reset NodeStart for later usage.
    NodeStart(0) = 1
    do iNode = 1, Nodes
      NodeStart(iNode) = NodeStart(iNode-1) + funsFromNode(iNode-1)
    enddo
    call de_alloc( funsGtmp, 'funsGtmp', 'setup_communicator' )
    call de_alloc( hasFuns , 'hasFuns' , 'setup_communicator' )

    ! We send all the functions needed to Node 0, which acts as master
    ! Node in order to schedule communications later.
    nullify( nFunsExchanged )
    ii = 0
    if ( Node == 0 ) ii = Nodes-1
    call re_alloc( nFunsExchanged, 0, ii, 0, ii, 'nFunsExchanged', &
                   'setup_communicator' )

#ifdef MPI
    call MPI_GATHER( funsFromNode, Nodes, MPI_INTEGER, &
                     nFunsExchanged(0,0), Nodes, MPI_INTEGER, 0, &
                     MPI_COMM_WORLD, MPIerror )
#else
    nFunsExchanged(0,0) =  funsFromNode(0)
#endif
    call de_alloc( funsFromNode,'funsFromNode','setup_communicator' )

    ! Now we use Node 0 to schedule the communication between Nodes.
    if (Node == 0) then
      ! We count the number of communications needed
      nComm = 0
      do NodeA = 0, Nodes -1
      do NodeB = 0, Nodes -1
        if ( (NodeA /= NodeB) .and. (nFunsExchanged(NodeB, NodeA) > 0) ) &
           nComm = nComm +1
      enddo
      enddo

      nullify( src, dst )
      call re_alloc( src, 1, nComm, 'src', 'setup_communicator' )
      call re_alloc( dst, 1, nComm, 'dst', 'setup_communicator' )

      ! Compute the communications, separating them between
      ! source (src) and destination (dst) for each communication.
      nComm = 0
      do NodeA = 0, Nodes-1
      do NodeB = 0, Nodes-1
        if ( (NodeA /= NodeB) .and. &
           ( nFunsExchanged(NodeB, NodeA) > 0 ) ) then
          nComm      = nComm +1
          src(nComm) = NodeB +1
          dst(nComm) = NodeA +1
        endif
      enddo
      enddo

      ! Call communication scheduler to optimize communications.
      comm%np = Nodes
      call scheduleComm( nComm, src, dst, comm )

#ifdef MPI
      nullify( sndRcvBuffer )
      call re_alloc( sndRcvBuffer, 1, comm%ncol*3, 'sndRcvBuffer', &
                     'setup_communicator' )

      ! We send the communication schedule to other Nodes. We start from
      ! 2 instead of 1 since COMM ind array is allocated from 1 to N, and
      ! we will deal with this Node later.
      ! Here io and ifn do not refer to functions, they are just iterators.
      do iNode = 2, Nodes
        nComm = 0
        do io = 1, comm%Ncol
          if ( comm%Ind(io, iNode) /= 0 ) nComm = nComm +1
        enddo

        ii = 0
        do io = 1, comm%Ncol
          ifn = comm%Ind(io, iNode)
          if ( ifn /= 0 ) then
            ii    = ii +1
            NodeA = src(ifn) -1
            NodeB = dst(ifn) -1

            sndRcvBuffer( ii           ) = NodeA
            sndRcvBuffer( ii +   nComm ) = NodeB
            sndRcvBuffer( ii + 2*nComm ) = nFunsExchanged(NodeA, NodeB)
          endif
        enddo

        ! We first send the amount of communications, then the buffer.
        call MPI_SEND( nComm       ,       1, MPI_INTEGER, iNode-1, 1, &
                       MPI_COMM_WORLD, MPIerror )
        call MPI_SEND( sndRcvBuffer, nComm*3, MPI_INTEGER, iNode-1, 1, &
                       MPI_COMM_WORLD, MPIerror )
      enddo

      call de_alloc( sndRcvBuffer, 'sndRcvBuffer', 'setup_communicator' )
#endif
      ! Here we deal with master Node's comm scheduling.
      nComm = 0
      do io = 1, comm%Ncol
        if ( comm%Ind(io, 1) /= 0 ) nComm = nComm +1
      enddo
      funComm%comms = nComm

      nullify(funComm%buf)
      call re_alloc(funComm%buf, 1, funComm%comms*3, 'funComm%buf', 'setup_communicator')

      funComm%src => funComm%buf(                1:  funComm%comms)
      funComm%dst => funComm%buf(  funComm%comms+1:2*funComm%comms)
      funComm%nfn => funComm%buf(2*funComm%comms+1:3*funComm%comms)

      ii = 0
      do io = 1, comm%Ncol
        ifn = comm%ind(io,1)
        if ( ifn /= 0 ) then
          ii = ii + 1
          NodeA = src(ifn)-1
          NodeB = dst(ifn)-1
          funComm%src(ii) = NodeA
          funComm%dst(ii) = NodeB
          funComm%nfn(ii) = nFunsExchanged(NodeA,NodeB)
        endif
      enddo

      call de_alloc( comm%ind, 'comm%ind', 'setup_communicator' )
      call de_alloc( src     , 'src'     , 'setup_communicator' )
      call de_alloc( dst     , 'dst'     , 'setup_communicator' )
    else
      ! We deal with the rest of the Nodes in a similar fashion.
#ifdef MPI
      call MPI_RECV( funComm%comms, 1, MPI_INTEGER, 0, 1, MPI_COMM_WORLD, Status, &
                     MPIerror )
#endif
      nullify( funComm%buf )
      call re_alloc(funComm%buf, 1, funComm%comms*3, 'funComm%buf', 'setup_communicator')

#ifdef MPI
      call MPI_RECV( funComm%buf, funComm%comms*3, MPI_INTEGER, 0, 1, MPI_COMM_WORLD, &
                     Status, MPIerror )
#endif
      funComm%src => funComm%buf(                1:  funComm%comms)
      funComm%dst => funComm%buf(  funComm%comms+1:2*funComm%comms)
      funComm%nfn => funComm%buf(2*funComm%comms+1:3*funComm%comms)
    endif
    call de_alloc(nFunsExchanged, 'nFunsExchanged', 'setup_communicator')

    ! For now, we have set the main communication variables: number of
    ! number of communications, sender and receiver for each communication,
    ! and the amount of functions transfered in each communication.

    ! We now proceed to compute the number of elements that should be transfered
    ! between each sender and receiver, given that each function implies an
    ! entire row of a given matrix (S, H, etc.)

    ! First, set the total number of functions involved.
    funComm%self_funs = NodeStart(Node +1) - NodeStart(Node)
    funComm%tot_funs  = funComm%self_funs
    do ii = 1, funComm%comms
      funComm%tot_funs = funComm%tot_funs + funComm%nfn(ii)
    enddo

    ! Store the local ID of every function, either received
    ! or stored here.
    nullify( funComm%loc_ind )
    call re_alloc( funComm%loc_ind, 1, funComm%tot_funs, 'funComm%loc_ind', &
                   'setup_communicator' )
    ifn = NodeStart(Node)
    funComm%loc_ind( 1 : funComm%self_funs ) = funsGID( ifn : ifn + funComm%self_funs -1 )

#ifdef MPI
    ! In this case SRC is the receiver and DST the sender. This is because SRC
    ! needs to collect which functions to send to DST for later.
    io  = funComm%self_funs +1
    do ii = 1, funComm%comms
      if ( funComm%src(ii) == Node ) then
        call MPI_RECV( funComm%loc_ind(io), funComm%nfn(ii), MPI_INTEGER, funComm%dst(ii),&
                       1, MPI_COMM_WORLD, Status, MPIerror )
      else
        ifn = NodeStart( funComm%src(ii) )
        funComm%loc_ind(io : io+funComm%nfn(ii)-1) = funsGID(ifn : ifn+funComm%nfn(ii)-1)

        call MPI_SEND( funsGID(ifn), funComm%nfn(ii), MPI_INTEGER, funComm%src(ii), &
                       1, MPI_COMM_WORLD, MPIerror )
      endif
      io = io + funComm%nfn(ii)
    enddo
#endif
    call de_alloc( NodeStart, 'NodeStart', 'setup_communicator' )
    call de_alloc( funsGID  , 'funsGID'  , 'setup_communicator' )

    funComm%cmax_funs = 0
    do ii = 1, funComm%comms
      funComm%cmax_funs = max(funComm%cmax_funs, funComm%nfn(ii))
    enddo

    ! Now that we have all of the communication set-up, we exchange the
    ! required information of num, listptr, and list.
    call re_alloc( extFuns%num, 1, max(1,extFuns%nfun), &
                   'extFuns%num', 'setup_communicator' )
    call re_alloc( extFuns%ptr, 1, max(1,extFuns%nfun), &
                   'extFuns%ptr', 'setup_communicator' )

#ifdef MPI
    nullify( sndRcvBuffer )
    call re_alloc( sndRcvBuffer, 1, max(1,funComm%cmax_funs), 'sndRcvBuffer2', &
                  'setup_communicator' )

    io   = funComm%self_funs
    iRcv = 0
    do ii = 1, funComm%comms
      if ( funComm%src(ii) == Node ) then
        ! We build the buffer to send.
        numElems = 0
        do ifn = 1, funComm%nfn(ii)
          ifnG = funComm%loc_ind(ifn + io)

          if ( mode == 1 ) call GlobalToLocalPrim( ifnG, Node, Nodes, ifnL )
          if ( mode == 2 ) call GlobalToLocalOrb( ifnG, Node, Nodes, ifnL )

          sndRcvBuffer(ifn) = numM(ifnL)
          numElems = numElems + numM(ifnL)
        enddo

        call MPI_SEND( sndRcvBuffer, funComm%nfn(ii), MPI_INTEGER, funComm%dst(ii), &
                      1, MPI_COMM_WORLD, MPIerror )
      else
        numElems = 0
        call MPI_RECV( sndRcvBuffer, funComm%nfn(ii), MPI_INTEGER, funComm%src(ii), &
                      1, MPI_COMM_WORLD, Status, MPIerror )

        do ifn = 1, funComm%nfn(ii)
          extFuns%num(iRcv+ifn) = sndRcvBuffer(ifn)
          numElems = numElems + sndRcvBuffer(ifn)
        enddo
        iRcv = iRcv + funComm%nfn(ii)
      endif
      if ( numElems > funComm%maxmsize ) funComm%maxmsize = numElems
      io = io + funComm%nfn(ii)
    enddo
#endif

    ! Setting up the pointer list is relatively easy.
    extFuns%ptr(1) = 0
    do ifn = 2, extFuns%nfun
      extFuns%ptr(ifn) = extFuns%ptr(ifn-1) + extFuns%num(ifn-1)
    enddo

    ! Now we finally need to exchange the "listh" analog.
    ifn = extFuns%ptr(extFuns%nfun) + extFuns%num(extFuns%nfun)
    call re_alloc( extFuns%lst, 1, max(1,ifn), 'extFuns%lst', &
                  'setup_communicator' )

#ifdef MPI
    nullify( sndRcvBuffer )
    call re_alloc( sndRcvBuffer, 1, max(1,funComm%maxmsize), 'sndRcvBuffer3', &
                  'setup_communicator' )

    io   = funComm%self_funs
    iRcv = 0
    nEle = 0
    do ii = 1, funComm%comms
      if ( funComm%src(ii) == Node ) then
        ! If this is the source Node, copy data into a buffer and send it
        ! to the receiver.
        numElems = 0
        do ifn = 1, funComm%nfn(ii)
          ifnG = funComm%loc_ind(io+ifn)

          if ( mode == 1 ) call GlobalToLocalPrim( ifnG, Node, Nodes, ifnL )
          if ( mode == 2 ) call GlobalToLocalOrb( ifnG, Node, Nodes, ifnL )

          sndRcvBuffer(numElems+1 : numElems+numM(ifnL)) = &
                      listM(listMptr(ifnL)+1: listMptr(ifnL) + numM(ifnL))
          numElems = numElems + numM(ifnL)
        enddo

        call MPI_SEND( sndRcvBuffer, numElems, MPI_INTEGER, funComm%dst(ii), 1, &
                      MPI_COMM_WORLD, MPIerror )
      else
        ! If this is the destination Node, receive data from source Node.
        numElems = 0
        do ifn = 1, funComm%nfn(ii)
          numElems = numElems + extFuns%num(iRcv+ifn)
        enddo
        call MPI_RECV( sndRcvBuffer, numElems, MPI_INTEGER, funComm%src(ii), 1, &
                      MPI_COMM_WORLD, Status, MPIerror )

        extFuns%lst(nEle+1 : nEle+numElems) = sndRcvBuffer(1:numElems)

        nEle = nEle + numElems
        iRcv = iRcv + funComm%nfn(ii)
      endif
      io = io + funComm%nfn(ii)
    enddo
#endif

    call timer('setup_communicator', 2)
  end subroutine setup_communicator

end module contract_communicator

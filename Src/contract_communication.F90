module m_contract_comm
  ! This module is mainly adapted from meshdscf. The idea here is to
  ! set up communication for matrix size reduction from the primitive
  ! space to the contracted basis space.
  implicit none

  public :: setup_primitive_comm
  public :: contract_matrix
  public :: destroy_primitive_comm

  private
  type matrix_comm
    integer :: comms    = 0  ! Number of communications.
    integer :: self_prs = 0  ! Number of primitives in this Node.
    integer :: cmax_prs = 0  ! Max. number of primitives to send/receive.
    integer :: tot_prs  = 0  ! Total number of primitives, including those
                             ! received.
    integer :: maxmsize = 0  ! Max. size of matrix to send/receive.

    ! Buffer to contain data (size ?).
    integer, pointer, dimension(:) :: buf
    ! ID of source Nodes (size comms).
    integer, pointer, dimension(:) :: src
    ! ID of destination Nodes (size comms).
    integer, pointer, dimension(:) :: dst
    ! Primitives to send/receive from each communication (size comms).
    integer, pointer, dimension(:) :: npr
    ! Converts received data to the local order (size matprims).
    integer, pointer, dimension(:) :: loc_ind
  end type matrix_comm

  ! Structure used to store the primitive data needed
  ! from other Nodes.
  type :: external_data
    ! The number of primitives needed from an external source.
    integer :: npr = 0

    integer, pointer, dimension(:) :: num
    integer, pointer, dimension(:) :: ptr
    integer, pointer, dimension(:) :: lst
  end type external_data

  type(matrix_comm)  , public :: PRC
  type(external_data), public :: extern_pr

contains
  subroutine destroy_primitive_comm()
    use alloc, only : de_alloc
    implicit none

    call de_alloc( PRC%buf, "PRC%buf", "destroy_primitive_comm" )
    call de_alloc( PRC%loc_ind, "PRC%loc_ind", "destroy_primitive_comm" )
    nullify( PRC%buf, PRC%src, PRC%dst, PRC%npr, PRC%loc_ind )

    call de_alloc( extern_pr%num, "extern_pr%num", "destroy_primitive_comm" )
    call de_alloc( extern_pr%ptr, "extern_pr%ptr", "destroy_primitive_comm" )
    call de_alloc( extern_pr%lst, "extern_pr%lst", "destroy_primitive_comm" )
    nullify( extern_pr%num, extern_pr%ptr, extern_pr%lst )
  end subroutine destroy_primitive_comm

  ! Sets up the information to pass between Nodes. Heavily based on
  ! dscfcomm.
  subroutine setup_primitive_comm( nAtoms, nPrims, nOrbs, iaorb, lastpr, numMp, &
                                   listMp, listMptrp)
  ! Contract a primitive-based matrix into an orbital-based matrix.
  !
  ! Input:
  !   integer nAtoms      : Total number of atoms in unit cell.
  !   integer nPrims      : Total number of primitives in unit cell.
  !   integer nOrbs       : Total number of orbitals in unit cell.
  !   integer iaorb(*)    : Atom index corresponding to a given orbital.
  !   integer lastpr(*)   : Index of the last primitive orbital corresponding
  !                         to a given atom.
  !   integer numMp(*)    : Number of non-zero elements in row of a
  !                         primitive-based matrix pMat.
  !   integer listMptrp(*): Pointer to start of rows in pMat.
  !   integer listMp(*)   : Column index of pMat.
  !
  ! Output:
  !   All outputs are within this module. This routine basically sets all of
  !   the attributes of PRC (containing all of the node-communication related
  !   data) and extern_pr (containing all of the data needed from other nodes).

    use alloc       , only : de_alloc, re_alloc
    use parallel    , only : Node, Nodes
    use parallelsubs, only : GetNodeOrbs, GetNodePrims, GlobalToLocalPrim, &
                             WhichNodeOrb, WhichNodePrim
    use scheComm    , only : COMM_T, scheduleComm
#ifdef MPI
    use mpi_siesta  , only : MPI_GATHER, MPI_RECV, MPI_SEND, MPI_INTEGER, &
                             MPI_COMM_WORLD, MPI_STATUS_SIZE
#endif
    implicit none
    integer, intent(in) :: nAtoms
    integer, intent(in) :: nPrims
    integer, intent(in) :: nOrbs
    integer, intent(in) :: iaorb(nOrbs)
    integer, intent(in) :: lastpr(0:nAtoms)
    integer, intent(in) :: numMp(*)
    integer, intent(in) :: listMp(*)
    integer, intent(in) :: listMptrp(*)


    integer      :: io, ii, ipr, iprL, iprG, primsNeeded, prNode, iNode, &
                    NodeA, NodeB, nComm
    type(COMM_T) :: comm

#ifdef MPI
    integer      :: iRcv, numElems, MPIerror, Status(MPI_STATUS_SIZE)
    integer, pointer, dimension(:)   :: sndRcvBuffer
#endif

    integer, pointer, dimension(:)   :: hasPrims, primsGID, primsGtmp, &
                                        primsFromNode, NodeStart
    integer, pointer, dimension(:)   :: src, dst
    logical, pointer, dimension(:)   :: primAdded
    integer, pointer, dimension(:,:) :: nPrimsExchanged

    if ( nodes == 1 ) return
    call timer('setup_prim_comm', 1)
    call destroy_primitive_comm()

    nullify( hasPrims, primsGtmp, primAdded, primsFromNode )
    call re_alloc( hasPrims , 1, nPrims, 'hasPrims' , 'setup_primitive_comm' )
    call re_alloc( primsGtmp, 1, nPrims, 'primsGtmp', 'setup_primitive_comm' )
    call re_alloc( primAdded, 1, nAtoms, 'primAdded', 'setup_primitive_comm' )
    call re_alloc( primsFromNode, 0, Nodes-1, 'primsFromNode', &
                   'setup_primitive_comm' )

    ! For each orbital, we look if a primitive is needed, and if so,
    ! we look for the Node containing that primitive. If it is in a
    ! different Node, we store that Node and the global primitive id.
    primsNeeded      = 0
    primsFromNode(:) = 0
    primAdded(:)     = .false.
    do io = 1, nOrbs
      call WhichNodeOrb( io, Nodes, ii )
      if ( ii /= Node ) cycle

      ii = iaorb(io)
      ! If we already added the primitives from this atom, do not
      ! duplicate. This may (and will) happen since we run this loop
      ! repeatedly for each orbital, regardless of atom of origin.
      if ( primAdded(ii) ) cycle

      do iprG = lastpr(ii-1)+1, lastpr(ii)
        call WhichNodePrim( iprG, Nodes, prNode )
        primsFromNode(prNode) = primsFromNode(prNode) +1

        primsNeeded = primsNeeded +1
        hasPrims(primsNeeded)  = prNode
        primsGtmp(primsNeeded) = iprG
      enddo

      primAdded(ii) = .true.
    enddo

    ! Given that we look only for those primitives needed, this
    ! number is much smaller then 'all of the other primitives'.
    extern_pr%npr = primsNeeded - primsFromNode(Node)

    ! We now sort the primitive ids according to the Node of procedence.
    ! The last value of NodeStart is the total number of primitives.
    nullify( primsGID, NodeStart )
    call re_alloc( primsGID, 1, primsNeeded, 'primsGID', &
                   'setup_primitive_comm' )
    call re_alloc( NodeStart, 0, Nodes     , 'NodeStart', &
                   'setup_primitive_comm' )

    NodeStart(0) = 1
    do iNode = 1, Nodes
      NodeStart(iNode) = NodeStart(iNode-1) + primsFromNode(iNode-1)
    enddo

    do ii = 1, primsNeeded
      prNode                      = hasPrims(ii)
      primsGID(NodeStart(prNode)) = primsGtmp(ii)
      NodeStart(prNode)           = NodeStart(prNode) +1
    enddo

    ! We reset NodeStart for later usage.
    NodeStart(0) = 1
    do iNode = 1, Nodes
      NodeStart(iNode) = NodeStart(iNode-1) + primsFromNode(iNode-1)
    enddo
    call de_alloc( primsGtmp, 'primsGtmp', 'setup_primitive_comm' )
    call de_alloc( hasPrims , 'hasPrims' , 'setup_primitive_comm' )

    ! We send all the primitives needed to Node 0, which acts as master
    ! Node in order to schedule communications later.
    nullify( nPrimsExchanged )
    ii = 0
    if ( Node == 0 ) ii = Nodes-1
    call re_alloc( nPrimsExchanged, 0, ii, 0, ii, 'nPrimsExchanged', &
                   'setup_primitive_comm' )

#ifdef MPI
    call MPI_GATHER( primsFromNode, Nodes, MPI_INTEGER, &
                     nPrimsExchanged(0,0), Nodes, MPI_INTEGER, 0, &
                     MPI_COMM_WORLD, MPIerror )
#else
    nPrimsExchanged(0,0) =  primsFromNode(0)
#endif
    call de_alloc( primsFromNode,'primsFromNode','setup_primitive_comm' )

    ! Now we use Node 0 to schedule the communication between Nodes.
    if (Node == 0) then
      ! We count the number of communications needed
      nComm = 0
      do NodeA = 0, Nodes -1
      do NodeB = 0, Nodes -1
        if ( (NodeA /= NodeB) .and. (nPrimsExchanged(NodeB, NodeA) > 0) ) &
           nComm = nComm +1
      enddo
      enddo

      nullify( src, dst )
      call re_alloc( src, 1, nComm, 'src', 'setup_primitive_comm' )
      call re_alloc( dst, 1, nComm, 'dst', 'setup_primitive_comm' )

      ! Compute the communications, separating them between
      ! source (src) and destination (dst) for each communication.
      nComm = 0
      do NodeA = 0, Nodes-1
      do NodeB = 0, Nodes-1
        if ( (NodeA /= NodeB) .and. &
           ( nPrimsExchanged(NodeB, NodeA) > 0 ) ) then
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
                     'setup_primitive_comm' )

      ! We send the communication schedule to other Nodes. We start from
      ! 2 instead of 1 since COMM ind array is allocated from 1 to N, and
      ! we will deal with this Node later.
      ! Here io and ipr do not refer to orbitals or primitives, they are
      ! just iterators.
      do iNode = 2, Nodes
        nComm = 0
        do io = 1, comm%Ncol
          if ( comm%Ind(io, iNode) /= 0 ) nComm = nComm +1
        enddo

        ii = 0
        do io = 1, comm%Ncol
          ipr = comm%Ind(io, iNode)
          if ( ipr /= 0 ) then
            ii    = ii +1
            NodeA = src(ipr) -1
            NodeB = dst(ipr) -1

            sndRcvBuffer( ii           ) = NodeA
            sndRcvBuffer( ii +   nComm ) = NodeB
            sndRcvBuffer( ii + 2*nComm ) = nPrimsExchanged(NodeA, NodeB)
          endif
        enddo

        ! We first send the amount of communications, then the buffer.
        call MPI_SEND( nComm       ,        1, MPI_INTEGER, iNode-1, 1, &
                       MPI_COMM_WORLD, MPIerror )
        call MPI_SEND( sndRcvBuffer, nComm*3, MPI_INTEGER, iNode-1, 1, &
                       MPI_COMM_WORLD, MPIerror )
      enddo

      call de_alloc( sndRcvBuffer, 'sndRcvBuffer', 'setup_primitive_comm' )
#endif
      ! Here we deal with master Node's comm scheduling.
      nComm = 0
      do io = 1, comm%Ncol
        if ( comm%Ind(io, 1) /= 0 ) nComm = nComm +1
      enddo
      PRC%comms = nComm

      nullify(PRC%buf)
      call re_alloc(PRC%buf, 1, PRC%comms*3, 'PRC%buf', 'setup_primitive_comm')

      PRC%src => PRC%buf(            1:  PRC%comms)
      PRC%dst => PRC%buf(  PRC%comms+1:2*PRC%comms)
      PRC%npr => PRC%buf(2*PRC%comms+1:3*PRC%comms)

      ii = 0
      do io = 1, comm%Ncol
        ipr = comm%ind(io,1)
        if ( ipr /= 0 ) then
          ii = ii + 1
          NodeA = src(ipr)-1
          NodeB = dst(ipr)-1
          PRC%src(ii) = NodeA
          PRC%dst(ii) = NodeB
          PRC%npr(ii) = nPrimsExchanged(NodeA,NodeB)
        endif
      enddo

      call de_alloc( comm%ind, 'comm%ind', 'setup_primitive_comm' )
      call de_alloc( src     , 'src'     , 'setup_primitive_comm' )
      call de_alloc( dst     , 'dst'     , 'setup_primitive_comm' )
    else
      ! We deal with the rest of the Nodes in a similar fashion.
#ifdef MPI
      call MPI_RECV( PRC%comms, 1, MPI_INTEGER, 0, 1, MPI_COMM_WORLD, Status, &
                     MPIerror )
#endif
      nullify( PRC%buf )
      call re_alloc(PRC%buf, 1, PRC%comms*3, 'PRC%buf', 'setup_primitive_comm')

#ifdef MPI
      call MPI_RECV( PRC%buf, PRC%comms*3, MPI_INTEGER, 0, 1, MPI_COMM_WORLD, &
                     Status, MPIerror )
#endif
      PRC%src => PRC%buf(            1:  PRC%comms)
      PRC%dst => PRC%buf(  PRC%comms+1:2*PRC%comms)
      PRC%npr => PRC%buf(2*PRC%comms+1:3*PRC%comms)
    endif
    call de_alloc(nPrimsExchanged, 'nPrimsExchanged', 'setup_primitive_comm')

    ! For now, we have set the main communication variables: number of
    ! number of communications, sender and receiver for each communication,
    ! and the amount of primitives transfered in each communication.

    ! We now proceed to compute the number of elements that should be transfered
    ! between each sender and receiver, given that each primitive implies an
    ! entire row of a given matrix (S, H, etc.)

    ! First, set the total number of primitives involved.
    PRC%self_prs = NodeStart(Node +1) - NodeStart(Node)
    PRC%tot_prs  = PRC%self_prs
    do ii = 1, PRC%comms
      PRC%tot_prs = PRC%tot_prs + PRC%npr(ii)
    enddo

    ! Store the local ID of every primitive, either received
    ! or stored here.
    nullify( PRC%loc_ind )
    call re_alloc( PRC%loc_ind, 1, PRC%tot_prs, 'PRC%loc_ind', &
                   'setup_primitive_comm' )
    ipr = NodeStart(Node)
    PRC%loc_ind( 1 : PRC%self_prs ) = primsGID( ipr : ipr + PRC%self_prs -1 )

#ifdef MPI
    ! In this case SRC is the receiver and DST the sender. This is because SRC
    ! needs to collect which primitives to send to DST for later.
    io  = PRC%self_prs +1
    do ii = 1, PRC%comms
      if ( PRC%src(ii) == Node ) then
        call MPI_RECV( PRC%loc_ind(io), PRC%npr(ii), MPI_INTEGER, PRC%dst(ii),&
                       1, MPI_COMM_WORLD, Status, MPIerror )
      else
        ipr = NodeStart( PRC%src(ii) )
        PRC%loc_ind(io : io+PRC%npr(ii)-1) = primsGID(ipr : ipr+PRC%npr(ii)-1)

        call MPI_SEND( primsGID(ipr), PRC%npr(ii), MPI_INTEGER, PRC%src(ii), &
                       1, MPI_COMM_WORLD, MPIerror )
      endif
      io = io + PRC%npr(ii)
    enddo
#endif
  call de_alloc( NodeStart, 'NodeStart', 'setup_primitive_comm' )
  call de_alloc( primsGID , 'primsGID' , 'setup_primitive_comm' )

  PRC%cmax_prs = 0
  do ii = 1, PRC%comms
    PRC%cmax_prs = max(PRC%cmax_prs, PRC%npr(ii))
  enddo

  ! Now that we have all of the communication set-up, we exchange the
  ! required information of num, listptr, and list.
  call re_alloc( extern_pr%num, 1, max(1,extern_pr%npr), 'extern_pr%num', &
                 'setup_primitive_comm' )
  call re_alloc( extern_pr%ptr, 1, max(1,extern_pr%npr), 'extern_pr%ptr', &
                 'setup_primitive_comm' )

#ifdef MPI
  nullify( sndRcvBuffer )
  call re_alloc( sndRcvBuffer, 1, max(1,PRC%cmax_prs), 'sndRcvBuffer2',&
                 'setup_primitive_comm' )

  io   = PRC%self_prs
  iRcv = 0
  do ii = 1, PRC%comms
    if ( PRC%src(ii) == Node ) then
      ! We build the buffer to send.
      numElems = 0
      do ipr = 1, PRC%npr(ii)
        iprG = PRC%loc_ind(ipr + io)
        call GlobalToLocalPrim( iprG, Node, Nodes, iprL )
        sndRcvBuffer(ipr) = numMp(iprL)
        numElems = numElems + numMp(iprL)
      enddo

      call MPI_SEND( sndRcvBuffer, PRC%npr(ii), MPI_INTEGER, PRC%dst(ii), &
                     1, MPI_COMM_WORLD, MPIerror )
    else
      numElems = 0
      call MPI_RECV( sndRcvBuffer, PRC%npr(ii), MPI_INTEGER, PRC%src(ii), &
                     1, MPI_COMM_WORLD, Status, MPIerror )

      do ipr = 1, PRC%npr(ii)
        extern_pr%num(iRcv+ipr) = sndRcvBuffer(ipr)
        numElems = numElems + sndRcvBuffer(ipr)
      enddo
      iRcv = iRcv + PRC%npr(ii)
    endif
    if ( numElems > PRC%maxmsize ) PRC%maxmsize = numElems
    io = io + PRC%npr(ii)
  enddo
#endif
  ! Setting up the pointer list is relatively easy.
  extern_pr%ptr(1) = 0
  do ipr = 2, extern_pr%npr
    extern_pr%ptr(ipr) = extern_pr%ptr(ipr-1) + extern_pr%num(ipr-1)
  enddo

  ! Now we finally need to exchange the "listh" analog.
  ipr = extern_pr%ptr(extern_pr%npr) + extern_pr%num(extern_pr%npr)
  call re_alloc( extern_pr%lst, 1, max(1,ipr), 'extern_pr%lst', &
                 'setup_primitive_comm' )

#ifdef MPI
  nullify( sndRcvBuffer )
  call re_alloc( sndRcvBuffer, 1, max(1,PRC%maxmsize), 'sndRcvBuffer3', &
                 'setup_primitive_comm' )

  io   = PRC%self_prs
  iRcv = 0
  nodeA = 0 ! We just use nodeA as a counter of the total elements
            ! received so far, nothing else.
  do ii = 1, PRC%comms
    if ( PRC%src(ii) == Node ) then
      ! If this is the source Node, copy data into a buffer and send it to the
      ! receiver.
      numElems = 0
      do ipr = 1, PRC%npr(ii)
        iprG = PRC%loc_ind(io+ipr)
        call GlobalToLocalPrim( iprG, Node, Nodes, iprL )
        sndRcvBuffer(numElems+1 : numElems+numMp(iprL)) = &
                    listMp(listMptrp(iprL)+1: listMptrp(iprL) + numMp(iprL))
        numElems = numElems + numMp(iprL)
      enddo

      call MPI_SEND( sndRcvBuffer, numElems, MPI_INTEGER, PRC%dst(ii), 1, &
                     MPI_COMM_WORLD, MPIerror )
    else
      ! If this is the destination Node, receive data from source Node.
      numElems = 0
      do ipr = 1, PRC%npr(ii)
        numElems = numElems + extern_pr%num(iRcv+ipr)
      enddo
      call MPI_RECV( sndRcvBuffer, numElems, MPI_INTEGER, PRC%src(ii), 1, &
                     MPI_COMM_WORLD, Status, MPIerror )

      extern_pr%lst(nodeA+1 : nodeA+numElems) = sndRcvBuffer(1:numElems)

      nodeA = nodeA + numElems
      iRcv  = iRcv + PRC%npr(ii)
    endif
    io = io + PRC%npr(ii)
  enddo
#endif
  call timer('setup_prim_comm', 2)

  end subroutine setup_primitive_comm

  subroutine contract_matrix( maxnM,  numM,  listMptr,  listM,        &
                              maxnMp, numMp, listMptrp, listMp,       &
                              lasto, iaorb, iphorb, lastpr, iaprim,   &
                              iprimit, nua, nupr, nAtm, nPrim, nSpin, &
                              pMat, oMat, addToMat )
  ! Contract a primitive-based matrix into an orbital-based matrix.
  !
  ! Input:
  !   integer maxnM              : First dimension of oMat, indicates the
  !                                maximum number of nonzero elements in oMat.
  !   integer numM(*)            : Number of non-zero elements in row of oMat.
  !   integer listMptr(*)        : Pointer to start of rows in oMat.
  !   integer listM(*)           : Column index of oMat.
  !   integer maxnMp             : First dimension of pMat, indicates the
  !                                maximum number of nonzero elements in pMat.
  !   integer numMp(*)           : Number of non-zero elements in row of pMat.
  !   integer listMptrp(*)       : Pointer to start of rows in pMat.
  !   integer listMp(*)          : Column index of pMat.
  !   integer lasto(*)           : Index of the last orbital corresponding to
  !                                a given atom.
  !   integer iaorb(*)           : Atom index corresponding to a given orbital.
  !   integer iphorb(*)          : Orbital index corresponding to a given
  !                                orbital within its atom.
  !   integer iaprim(*)          : Atom index corresponding to a given
  !                                primitive orbital.
  !   integer iprimit(*)         : Primitive index corresponding to a given
  !                                primitive orbital within its atom.
  !   integer nupr               : Local number of primitives in unit cell.
  !   integer nSpin              : Number of spin components.
  !   real*8  pMat(maxnMp,nSpin) : Matrix in the primitive-basis space.
  !   logical addToMat           : Add components to an existing orbital-basis
  !                                matrix instead of just converting from
  !                                primitive-based to orbital-based.
  !
  ! Output:
  !   real*8  oMat(maxnM,nSpin)   : Matrix in the orbital-basis space.
    use alloc         , only : re_alloc, de_alloc
    use contract_basis, only : cont_coef, coef_tol
    use precision     , only : dp
#ifdef MPI
    use mpi_siesta    , only : MPI_SEND, MPI_RECV, MPI_STATUS_SIZE, &
                               MPI_COMM_WORLD, MPI_INTEGER, &
                               MPI_double_precision
    use parallel      , only : Node, Nodes
    use parallelsubs  , only : GlobalToLocalPrim, GlobalToLocalOrb
#endif

    implicit none
    integer , intent(in)    :: maxnMp
    integer , intent(in)    :: maxnM
    integer , intent(in)    :: nSpin
    integer , intent(in)    :: nua
    integer , intent(in)    :: nupr
    integer , intent(in)    :: nAtm
    integer , intent(in)    :: nPrim
    integer , intent(in)    :: iaorb(*)
    integer , intent(in)    :: iphorb(*)
    integer , intent(in)    :: iaprim(*)
    integer , intent(in)    :: iprimit(*)
    integer , intent(in)    :: lasto(0:nAtm)
    integer , intent(in)    :: lastpr(0:nAtm)
    integer , intent(in)    :: numM(*)
    integer , intent(in)    :: listM(*)
    integer , intent(in)    :: listMptr(*)
    integer , intent(in)    :: numMp(*)
    integer , intent(in)    :: listMp(*)
    integer , intent(in)    :: listMptrp(*)
    real(dp), intent(in)    :: pMat(maxnMp,nSpin)
    real(dp), intent(inout) :: oMat(maxnM ,nSpin)

    logical , intent(in), optional :: addToMat

    integer  :: ia, io, ioa, ipr, ipra, iSpin, mInd, mIndp, &
                ja, jo, joa, jpr, jpra, jc
    real(dp) :: accum, cCoef_i, cCoef_j
#ifdef MPI
    integer           :: MPIerror, Status(MPI_STATUS_SIZE), iio , ii, iipr, &
                         iprL, iCom, rowSize, rowStart, iRcv, indStart, bufSize
    integer , pointer :: prim_idx(:)
    real(dp), pointer :: buffer(:)
#endif

    call timer('contract_matrix', 1)
    if (present(addToMat)) then
      if (addToMat .eqv. .false.) oMat = 0.0_dp
    else
      oMat = 0.0_dp
    endif

    nullify( prim_idx )
    call re_alloc( prim_idx, 1, nPrim, 'prim_idx', 'contract_matrix')
    prim_idx(1:nPrim) = 0

    if ( nodes == 1) then
      ! Serial execution
      do iSpin = 1, nSpin
        ! Loop over all of the orbitals.
        do ia = 1, nua
          do io = lasto(ia-1) +1, lasto(ia)
            ioa = iphorb(io)

            do ipr = lastpr(ia-1) +1, lastpr(ia)
              ipra    = iprimit(ipr)
              cCoef_i = cont_coef(ia, ioa, ipra)
              if ( abs(cCoef_i) < coef_tol ) cycle

              prim_idx(1:nPrim) = 0
              do jc = 1, numMp(ipr)
                mIndp = listMptrp(ipr) + jc
                jpr   = listMp(mIndp)
                prim_idx(jpr) = mIndp
              enddo

              ! We then loop over all non-zero elements
              ! corresponding to a given orbital. Also, we
              ! need to recover the original atom and orbital
              ! identities.
              do jc = 1, numM(io)
                mInd = listMptr(io) + jc
                jo  = listM(mInd)
                ja  = iaorb(jo)
                joa = iphorb(jo)

                accum = 0.0_dp
                do jpr = lastpr(ja-1) +1, lastpr(ja)
                  mIndp = prim_idx(jpr)
                  if ( mIndp == 0 ) cycle

                  jpra    = iprimit(jpr)
                  cCoef_j = cont_coef(ja, joa, jpra)
                  if ( abs(cCoef_j) < coef_tol ) cycle

                  accum = accum + cCoef_j * cCoef_i * pMat(mIndp, iSpin)
                enddo

                oMat( mInd, iSpin ) = oMat( mInd, iSpin ) + accum
              enddo
            enddo
          enddo
        enddo
      enddo

      call de_alloc( prim_idx, 'prim_idx', 'add_dEda')
      call timer('contract_matrix', 2)
      return
    endif

    ! We only do the following if we have MPI and more than one node.
#ifdef MPI
    nullify( buffer ) ! Buffer for send-receive.
    call re_alloc(buffer, 1, PRC%maxmsize * nSpin, 'buffer', 'contract_matrix')

    do iSpin = 1, nSpin
      do iprL = 1, PRC%self_prs
        ipr  = PRC%loc_ind(iprL)
        ia   = iaprim(ipr)
        ipra = iprimit(ipr)
        call GlobalToLocalPrim( ipr, Node, Nodes, iipr )

        prim_idx(1:nPrim) = 0
        do jc = 1, numMp(iipr)
          mIndp = listMptrp(iipr) + jc
          jpr   = listMp(mIndp)
          prim_idx(jpr) = mIndp
        enddo

        do io = lasto(ia-1) +1, lasto(ia)
          call GlobalToLocalOrb( io, Node, Nodes, iio )
          if ( iio < 1 ) cycle

          ioa     = iphorb(io)
          cCoef_i = cont_coef(ia, ioa, ipra)
          if ( abs(cCoef_i) < coef_tol ) cycle

          do jc = 1, numM(iio)
            mInd= listMptr(iio) + jc
            jo  = listM(mInd)
            ja  = iaorb(jo)
            joa = iphorb(jo)

            accum = 0.0_dp
            do jpr = lastpr(ja-1) +1, lastpr(ja)
              mIndp = prim_idx(jpr)
              if ( mIndp == 0 ) cycle

              jpra    = iprimit(jpr)
              cCoef_j = cont_coef(ja, joa, jpra)
              if ( abs(cCoef_j) < coef_tol ) cycle

              accum = accum + cCoef_j * cCoef_i * pMat(mIndp, iSpin)
            enddo

            oMat( mInd, iSpin ) = oMat( mInd, iSpin ) + accum
          enddo
        enddo
      enddo
    enddo

    ! Send/receive the data from/to other processes.
    indStart = PRC%self_prs
    iRcv     = 0
    do iCom = 1, PRC%comms
      if ( PRC%dst(iCom) == Node ) then
        ! We receive the primitive-basis data from other processes.
        ! Receive first mm as the buffer size.
        call MPI_RECV( bufSize, 1, MPI_INTEGER, PRC%src(iCom), 1, MPI_COMM_WORLD, &
                       Status, MPIerror )
        call MPI_RECV( buffer, bufSize, MPI_double_precision, PRC%src(iCom), 1, &
                       MPI_COMM_WORLD, Status, MPIerror )

        ! And we now add the primitive components to the orbital matrix.
        iprL = 0
        do iSpin = 1, nSpin
          do ii = 1, PRC%npr(iCom)
            ipr  = PRC%loc_ind(indStart + ii)
            ia   = iaprim(ipr)
            ipra = iprimit(ipr)
            iipr = ii + iRcv

            prim_idx(1:nPrim) = 0
            do jc = 1, extern_pr%num(iipr)
              mIndp = extern_pr%ptr(iipr) + jc
              jpr   = extern_pr%lst(mIndp)
              prim_idx(jpr) = mIndp
            enddo

            do io = lasto(ia-1) +1, lasto(ia)
              call GlobalToLocalOrb( io, Node, Nodes, iio )
              if ( iio < 1 ) cycle
              ioa = iphorb(io)
              cCoef_i = cont_coef(ia, ioa, ipra)

              if ( abs(cCoef_i) < coef_tol ) cycle

              do jc = 1, numM(iio)
                mInd= listMptr(iio) + jc
                jo  = listM(mInd)
                ja  = iaorb(jo)
                joa = iphorb(jo)

                accum = 0.0_dp
                do jpr = lastpr(ja-1) +1, lastpr(ja)
                  mIndp = prim_idx(jpr)
                  if ( mIndp == 0 ) cycle

                  jpra    = iprimit(jpr)
                  cCoef_j = cont_coef(ja, joa, jpra)

                  if ( abs(cCoef_j) < coef_tol ) cycle
                  ! The buffer is comprised of nSpin blocks, but
                  ! iprL has that already taken into account due
                  ! to the way the loop is performed.

                  ! We need to recover "jc" for buffer locations.
                  mIndp = mIndp - extern_pr%ptr(iipr)
                  accum = accum + cCoef_j * cCoef_i * buffer(iprL + mIndp)
                enddo

                oMat( mInd, iSpin ) = oMat( mInd, iSpin ) + accum
              enddo
            enddo
            iprL = iprL + extern_pr%num(iipr)
          enddo
        enddo

        iRcv = iRcv + PRC%npr(iCom)
      else
        ! Here we just send the data needed by other processes.
        iprL = 0
        do iSpin = 1, nSpin
          do ii = 1, PRC%npr(iCom)
            ipr  = PRC%loc_ind(indStart + ii)
            call GlobalToLocalPrim( ipr, Node, Nodes, iipr )

            rowSize  = numMp(iipr)
            rowStart = listMptrp(iipr)

            buffer(iprL+1 : iprL+rowSize) = &
                  pMat(rowStart+1 : rowStart+rowSize, iSpin)
            iprL = iprL + rowSize
          enddo
        enddo
        ! We first send the buffer size, then the buffer itself.
        call MPI_SEND( iprL, 1, MPI_INTEGER, PRC%dst(iCom), 1, MPI_COMM_WORLD, &
                       MPIerror )
        call MPI_SEND( buffer, iprL, MPI_double_precision, PRC%dst(iCom), 1, &
                       MPI_COMM_WORLD, MPIerror )
      endif

      indStart = indStart + PRC%npr(iCom)
    enddo
    call de_alloc( buffer  , 'buffer'  , 'contract_matrix' )
    call de_alloc( prim_idx, 'prim_idx', 'contract_matrix')
    call timer('contract_matrix', 2)
#endif
  end subroutine contract_matrix

end module m_contract_comm
module m_contract_comm

  implicit none

  public :: setup_primitive_comm

  private
  type primitive_comm
    integer :: comms    = 0  ! Number of communications.
    integer :: self_prs = 0  ! Number of primitives in this node.
    integer :: cmax_prs = 0  ! Max. number of primitives to send/receive.
    integer :: tot_prs  = 0  ! Total number of primitives, including those
                             ! received.
    integer :: maxmsize = 0  ! Max. size of matrix to send/receive.

    ! Buffer to contain data (size ?).
    integer, pointer, dimension(:) :: buf
    ! ID of source nodes (size comms).
    integer, pointer, dimension(:) :: src
    ! ID of destination nodes (size comms).
    integer, pointer, dimension(:) :: dst
    ! Primitives to send/receive from each communication (size comms).
    integer, pointer, dimension(:) :: npr
    ! Converts received data to the local order (size matprims).
    integer, pointer, dimension(:) :: loc_ind
  end type primitive_comm

  ! Structure used to store the primitive data needed
  ! from other nodes.
  type :: ext_primitive_data
    ! The number of primitives needed from an external source.
    integer :: npr = 0

    integer, pointer, dimension(:) :: num
    integer, pointer, dimension(:) :: ptr
    integer, pointer, dimension(:) :: lst
  end type ext_primitive_data

  type(primitive_comm)     :: PRC
  type(ext_primitive_data) :: extern_pr

contains

  ! Sets up the information to pass between nodes. Heavily based on
  ! dscfcomm.
  subroutine setup_primitive_comm( natoms, nprims, norbs, iaorb, lastpr, numMp, &
                                   listMp, listMptrp)
    use alloc         , only : de_alloc, re_alloc
    use parallel      , only : node, nodes
    use scheComm      , only : COMM_T, scheduleComm
    use parallelsubs  , only : GetNodeOrbs, GetNodePrims, GlobalToLocalPrim, &
                               WhichNodeOrb, WhichNodePrim
#ifdef MPI
    use mpi_siesta,   only : MPI_GATHER, MPI_RECV, MPI_SEND, MPI_INTEGER, &
                             MPI_COMM_WORLD, MPI_STATUS_SIZE
#endif
    implicit none
    integer, intent(in) :: natoms
    integer, intent(in) :: nprims
    integer, intent(in) :: norbs
    integer, intent(in) :: iaorb(norbs)
    integer, intent(in) :: lastpr(natoms)
    integer, intent(in) :: numMp(*)
    integer, intent(in) :: listMp(*)
    integer, intent(in) :: listMptrp(*)


    integer      :: ia, io, ii, prims_needed, ncoms, num_elems, mm
    integer      :: node_orbs, node_prims, nodeA, nodeB, inode
    integer      :: orbnode, prnode, lipr, gipr, ipr
    type(COMM_T) :: comm

#ifdef MPI
    integer :: MPIerror, Status(MPI_STATUS_SIZE)
    integer, pointer, dimension(:)   :: sndrcv_buffer
    integer :: icom, mn, ircv
#endif

    integer, pointer, dimension(:)   :: has_prims, gprims_id, gprims_tmp, &
                                        nprims_from_node, node_start
    integer, pointer, dimension(:)   :: src, dst
    logical, pointer, dimension(:)   :: prim_added
    integer, pointer, dimension(:,:) :: nprims_exchanged

    call GetNodeOrbs(  norbs , node, nodes, node_orbs  )
    call GetNodePrims( nprims, node, nodes, node_prims )

    nullify( has_prims, gprims_id, nprims_from_node )
    call re_alloc( has_prims , 1, nprims, 'has_prims' , 'setup_primitive_comm')
    call re_alloc( gprims_tmp, 1, nprims, 'gprims_tmp', 'setup_primitive_comm')
    call re_alloc( prim_added, 1, natoms, 'prim_added', 'setup_primitive_comm')
    call re_alloc( nprims_from_node, 0, nodes-1, 'nprims_from_node', &
                   'setup_primitive_comm' )

    ! For each orbital, we look if a primitive is needed, and if so,
    ! we look for the node containing that primitive. If it is in a
    ! different node, we store that node and the global primitive id.
    ii = 0
    nprims_from_node(:) = 0
    prim_added(:)       = .false.
    do io = 1, norbs
      call WhichNodeOrb( io, nodes, orbnode )
      if (orbnode /= node) cycle

      ia = iaorb(io)
      ! If we already added the primitives from this atom, do not
      ! duplicate. This may (and will) happen since we run this loop
      ! repeatedly for each orbital, regardless of atom of origin.
      if (prim_added(ia)) cycle
      prim_added(ia) = .true.

      do gipr = lastpr(ia-1)+1, lastpr(ia)
        call WhichNodePrim( gipr, nodes, prnode )
        nprims_from_node(prnode) = nprims_from_node(prnode) +1

        ii = ii +1
        has_prims(ii)  = prnode
        gprims_tmp(ii) = gipr
      enddo
    enddo

    ! Given that we look only for those primitives needed, this
    ! number is much smaller then 'all of the other primitives'.
    prims_needed  = ii
    extern_pr%npr = ii - nprims_from_node(node)

    ! We now sort the primitive ids according to the node of procedence.
    nullify( gprims_id, node_start )
    call re_alloc( gprims_id, 1, prims_needed, 'gprims_id', &
                   'setup_primitive_comm' )
    call re_alloc( node_start, 0, nodes -1, 'node_start', &
                   'setup_primitive_comm' )

    node_start(0) = 1
    do inode = 1, nodes-1
      node_start(inode) = node_start(inode-1) + nprims_from_node(inode-1)
    enddo

    do ii = 1, prims_needed
      prnode                        = has_prims(ii)
      gprims_id(node_start(prnode)) = gprims_tmp(ii)
      node_start(prnode)            = node_start(prnode) +1
    enddo

    ! We reset node_start for later usage.
    do inode = 1, nodes-1
      node_start(inode) = node_start(inode-1) + nprims_from_node(inode-1)
    enddo
    call de_alloc( gprims_tmp, 'gprims_tmp', 'setup_primitive_comm' )
    call de_alloc( has_prims , 'has_prims' , 'setup_primitive_comm' )

    ! We send all the primitives needed to node 0, which acts as master
    ! node in order to schedule communications later.
    nullify(nprims_exchanged)
    ii = 0
    if (node == 0) ii = nodes-1
    call re_alloc( nprims_exchanged, 0, ii, 0, ii, 'nprims_exchanged', &
                   'setup_primitive_comm' )

#ifdef MPI
    call MPI_GATHER( nprims_from_node, nodes, MPI_INTEGER, &
                     nprims_exchanged(0,0), nodes, MPI_INTEGER, 0, &
                     MPI_COMM_WORLD, MPIerror )
#else
    nprims_exchanged(0,0) =  nprims_from_node(0)
#endif
    call de_alloc( nprims_from_node,'nprims_from_node','setup_primitive_comm' )

    ! Now we use node 0 to schedule the communication between nodes.
    if (node == 0) then
      ! We count the number of communications needed
      ncoms = 0
      do nodeA = 0, nodes -1
      do nodeB = 0, nodes -1
        if ( (nodeA /= nodeB) .and. (nprims_exchanged(nodeA, nodeB) > 0) ) &
           ncoms = ncoms +1
      enddo
      enddo

      nullify( src, dst )
      call re_alloc( src, 1, ncoms, 'src', 'setup_primitive_comm' )
      call re_alloc( dst, 1, ncoms, 'dst', 'setup_primitive_comm' )

      ! Compute the communications, separating them between
      ! source (src) and destination (dst) for each communication.
      ncoms = 0
      do nodeA = 0, Nodes-1
      do nodeB = 0, Nodes-1
        if ( (nodeA /= nodeB).and.(nprims_exchanged(nodeB, nodeA) /= 0) ) then
          ncoms      = ncoms +1
          src(ncoms) = nodeB +1
          dst(ncoms) = nodeA +1
        endif
      enddo
      enddo

      ! Call communication scheduler to optimize communications.
      comm%np = Nodes
      call scheduleComm( ncoms, src, dst, comm )

#ifdef MPI
      nullify(sndrcv_buffer)
      call re_alloc( sndrcv_buffer, 1, comm%ncol*3, 'sndrcv_buffer', &
                     'setup_primitive_comm' )

      ! We send the communication schedule to other nodes. We start from
      ! 2 instead of 1 since COMM ind array is allocated from 1 to N, and
      ! we will deal with this node later.
      ! Here io and ipr do not refer to orbitals or primitives, they are
      ! just iterators.
      do inode = 2, nodes
        ncoms = 0
        do io = 1, comm%Ncol
          if (comm%Ind(io, inode) /= 0) ncoms = ncoms +1
        enddo

        ii = 0
        do io = 1, comm%Ncol
          ipr = comm%Ind(io, inode)
          if (ipr /= 0) then
            ii    = ii +1
            nodeA = src(ipr)
            nodeB = dst(ipr)

            sndrcv_buffer( ii           ) = nodeA
            sndrcv_buffer( ii +   ncoms ) = nodeB
            sndrcv_buffer( ii + 2*ncoms ) = nprims_exchanged(nodeA, nodeB)
          endif
        enddo

        ! We first send the amount of communications, then the buffer.
        call MPI_SEND( ncoms       ,        1, MPI_INTEGER, inode-1, 1, &
                       MPI_COMM_WORLD, MPIerror )
        call MPI_SEND( sndrcv_buffer, ncoms*3, MPI_INTEGER, inode-1, 1, &
                       MPI_COMM_WORLD, MPIerror )
      enddo

      call de_alloc( sndrcv_buffer, 'sndrcv_buffer', 'setup_primitive_comm' )
#endif
      ! Here we deal with master node's comm scheduling.
      ncoms = 0
      do io = 1, comm%Ncol
        if (comm%Ind(io, 1) /= 0) ncoms = ncoms +1
      enddo
      PRC%comms = ncoms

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
          nodeA = src(ipr)-1
          nodeB = dst(ipr)-1
          PRC%src(ii) = nodeA
          PRC%dst(ii) = nodeB
          PRC%npr(ii) = nprims_exchanged(nodeA,nodeB)
        endif
      enddo

      call de_alloc( comm%ind, 'comm%ind', 'setup_primitive_comm' )
      call de_alloc( src     , 'src'     , 'setup_primitive_comm' )
      call de_alloc( dst     , 'dst'     , 'setup_primitive_comm' )
    else
      ! We deal with the rest of the nodes in a similar fashion.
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
    call de_alloc(nprims_exchanged, 'nprims_exchanged', 'setup_primitive_comm')

    ! For now, we have set the main communication variables: number of
    ! number of communications, sender and receiver for each communication,
    ! and the amount of primitives transfered in each communication.

    ! We now proceed to compute the number of elements that should be transfered
    ! between each sender and receiver, given that each primitive implies an
    ! entire row of a given matrix (S, H, etc.)

    ! First, set the total number of primitives involved.
    PRC%self_prs = node_start(node +1) - node_start(node)
    PRC%tot_prs  = PRC%self_prs
    do ii = 1, PRC%comms
      PRC%tot_prs = PRC%tot_prs + PRC%npr(ii)
    enddo

    ! Store the local ID of every primitive, either received
    ! or stored here.
    nullify( PRC%loc_ind )
    call re_alloc( PRC%loc_ind, 1, PRC%tot_prs, 'PRC%loc_ind', &
                   'setup_primitive_comm' )
    ipr = node_start(Node)
    PRC%loc_ind( 1 : PRC%self_prs ) = gprims_id( ipr : ipr + PRC%self_prs -1 )

#ifdef MPI
    ! In this case SRC is the receiver and DST the sender. This is because SRC
    ! needs to collect which primitives to send to DST for later.
    io  = PRC%self_prs +1
    do ii = 1, PRC%comms
      if ( PRC%src(ii) == Node ) then
        call MPI_RECV( PRC%loc_ind(io), PRC%npr(ii), MPI_INTEGER, PRC%dst(ii),&
                       1, MPI_COMM_WORLD, Status, MPIerror )
      else
        ipr = node_start( PRC%src(ii) )
        PRC%loc_ind(io : io+PRC%npr(ii)-1) = gprims_id(ipr : ipr+PRC%npr(ii)-1)

        call MPI_SEND( gprims_id(ipr), PRC%npr(ii), MPI_INTEGER, PRC%src(ii), &
                       1, MPI_COMM_WORLD, MPIerror )
      endif
      io = io + PRC%npr(ii)
    enddo
#endif

  call de_alloc( node_start, 'node_start', 'setup_primitive_comm' )
  call de_alloc( gprims_id , 'gprims_id' , 'setup_primitive_comm' )

  PRC%cmax_prs = 0
  do ii = 1, PRC%comms
    PRC%cmax_prs = max(PRC%cmax_prs, PRC%npr(ii))
  enddo

  ! Now that we have all of the communication set-up, we exchange the
  ! required information of num, listptr, and list.
  call re_alloc( extern_pr%num, 1, max(1,extern_pr%npr), 'extern_pr%num', &
                 'setup_primitive_comm' )
  call re_alloc( extern_pr%ptr, 1, max(1,extern_pr%npr), 'extern_pr%ptr', &
                 'setup_primitive_comm')

#ifdef MPI
  nullify(sndrcv_buffer)
  call re_alloc( sndrcv_buffer, 1, max(1,extern_pr%npr), 'sndrcv_buffer2', &
                 'setup_primitive_comm' )

  io   = PRC%self_prs +1
  iRcv = 0
  do ii = 1, PRC%comms
    if ( PRC%src(ii) == Node ) then
      ! We build the buffer to send.
      num_elems = 0
      do ipr = 1, PRC%npr(ii)
        gipr = PRC%loc_ind(ipr + io)
        call GlobalToLocalPrim(gipr, node, nodes, lipr)
        sndrcv_buffer(ipr) = numMp(lipr)
        num_elems = num_elems + numMp(lipr)
      enddo

      call MPI_SEND( sndrcv_buffer, PRC%npr(ii), MPI_INTEGER, PRC%dst(ii), &
                     1, MPI_COMM_WORLD, MPIerror )
    else
      call MPI_RECV( sndrcv_buffer, PRC%npr(ii), MPI_INTEGER, PRC%src(ii), &
                     1, MPI_COMM_WORLD, Status, MPIerror )

      do ipr = 1, PRC%npr(ii)
        extern_pr%num(iRcv+ipr) = sndrcv_buffer(ipr)
        num_elems = num_elems + numMp(lipr)
      enddo
      iRcv = iRcv + PRC%npr(ii)
    endif
    if (num_elems > PRC%maxmsize) PRC%maxmsize = num_elems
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
  nullify(sndrcv_buffer)
  call re_alloc( sndrcv_buffer, 1, max(1,PRC%maxmsize), 'sndrcv_buffer3', &
                 'setup_primitive_comm' )

  io   = PRC%self_prs + 1
  iRcv = 0
  do ii = 1, PRC%comms
    if ( PRC%src(ii) == Node ) then
      ! If this is the source node, copy data into a buffer and send it to the
      ! receiver.
      mm = 0
      do ipr = 1, PRC%npr(ii)
        gipr = PRC%loc_ind(io)
        call GlobalToLocalPrim( gipr, Node, Nodes, lipr )
        sndrcv_buffer(mm+1:mm+numMp(lipr)) = &
                    listMp(listMptrp(lipr)+1: listMptrp(lipr) + numMp(lipr))
        mm = mm + numMp(lipr)
      enddo

      call MPI_SEND( sndrcv_buffer, mm, MPI_INTEGER, PRC%dst(ii), 1, &
                     MPI_COMM_WORLD, MPIerror )
    else
      ! If this is the destination node, receive data from source node.
      mm = 0
      do ipr = 1, PRC%npr(ii)
        mm = mm + extern_pr%num(iRcv)
      enddo
      call MPI_RECV( sndrcv_buffer, mm, MPI_INTEGER, PRC%src(ii), 1, &
                     MPI_COMM_WORLD, Status, MPIerror )

      extern_pr%lst(iRcv+1 : iRcv+mm) = sndrcv_buffer(1:mm)

      iRcv = iRcv + PRC%npr(ii)
    endif
    io = io + PRC%npr(ii)
  enddo
#endif

  end subroutine setup_primitive_comm

  subroutine contract_matrix( maxnM,  numM,  listMptr,  listM,  &
                              maxnMp, numMp, listMptrp, listMp, &
                              iaorb, iphorb, iaprim, iprimit,   &
                              lasto, nuo, nupr, nspin, pMat, oMat )
  ! Contract a primitive-based matrix into an orbital-based matrix.
  !
  ! Input:
  !   integer maxnMp             : First dimension of pMat, indicates the
  !                                maximum number of nonzero elements in pMat.
  !   integer maxnM              : First dimension of oMat, indicates the
  !                                maximum number of nonzero elements in oMat.
  !   integer numM(nuo)          : Number of non-zero elements in row of oMat.
  !   integer listMptr(nuo)      : Pointer to start of rows in oMat.
  !   integer nuo                : Local no. of orbitals in unit cell.
  !   integer nspin              : Number of spin components.
  !   real*8  pMat(maxnMp,nspin) : Matrix in the primitive-basis space.
  !
  ! Output:
  !   real*8  oMat(maxnM,nspin)   : Matrix in the orbital-basis space.
    use precision,    only : dp
    use alloc,        only : re_alloc, de_alloc
    use contract_basis, only : cont_coef
#ifdef MPI
    use mpi_siesta,   only : MPI_SEND, MPI_RECV, MPI_STATUS_SIZE, &
                             MPI_COMM_WORLD, MPI_INTEGER, &
                             MPI_double_precision
    use parallel,     only : Node, Nodes
    use parallelsubs, only : GlobalToLocalPrim, GlobalToLocalOrb
#endif

    implicit none
    integer , intent(in)  :: maxnMp
    integer , intent(in)  :: maxnM
    integer , intent(in)  :: nspin
    integer , intent(in)  :: nuo
    integer , intent(in)  :: nupr
    integer , intent(in)  :: iaorb(*)
    integer , intent(in)  :: iphorb(*)
    integer , intent(in)  :: iaprim(*)
    integer , intent(in)  :: iprimit(*)
    integer , intent(in)  :: lasto(*)
    integer , intent(in)  :: numM(*)
    integer , intent(in)  :: listM(*)
    integer , intent(in)  :: listMptr(*)
    integer , intent(in)  :: numMp(*)
    integer , intent(in)  :: listMp(*)
    integer , intent(in)  :: listMptrp(*)
    real(dp), intent(in)  :: pMat(maxnMp,nspin)
    real(dp), intent(out) :: oMat(maxnM,nspin)

    integer  :: ia, io, ioa, ispin, ipr, gipr, ipra, &
                ja, jc, jo, joa, jpc, jpr, jpra, jprat
    real(dp) :: accum, ccoef_i, ccoef_j
#ifdef MPI
    integer           :: ii, MPIerror, Status(MPI_STATUS_SIZE), mm, iio
    integer           :: rowSize, rowStart, indStart, lipr, icom, iipr
    integer           :: mind, mindp
    real(dp), pointer :: buffer(:)
    integer , pointer :: num_buf(:), ptr_buf(:), lst_buf(:)
#endif

#ifdef MPI
    nullify(buffer) ! Buffer for send-receive.
    call re_alloc(buffer, 1, PRC%maxmsize * nspin, 'buffer', 'contract_matrix')

    nullify(num_buf, ptr_buf, lst_buf)
    call re_alloc(num_buf, 1, PRC%cmax_prs, 'num_buf', 'contract_matrix')
    call re_alloc(ptr_buf, 1, PRC%cmax_prs, 'ptr_buf', 'contract_matrix')
    call re_alloc(lst_buf, 1, PRC%maxmsize * PRC%cmax_prs, 'lst_buf', &
                  'contract_matrix')

    do lipr = 1, PRC%self_prs
      ipr  = PRC%loc_ind(ipr)
      ia   = iaprim(ipr)
      ipra = iprimit(ipr)
      call GlobalToLocalPrim( ipr, Node, Nodes, iipr )

      do io = lasto(ia-1) +1, lasto(ia)
        call GlobalToLocalOrb( io, Node, Nodes, iio )
        if (iio < 1) cycle
        ioa = iphorb(io)
        ccoef_i = cont_coef(ia, ioa, ipra)
        if (abs(ccoef_i) < 1d-10) cycle

        do jc = 1, numM(iio)
          mInd= listMptr(iio) + jc
          jo  = listM(mInd)
          ja  = iaorb(jo)
          joa = iphorb(jo)

          accum = 0.0_dp
          ! Here we cannot loop over lastpr(ja), since the matrices
          ! only contain certain combinations (non-zero) of primitives.
          do jpc = 1, numMp(iipr)
            mIndp = listMptrp(iipr) + jpc
            jpr   = listMp(mIndp)
            jprat = iaprim(jpr)

            ! We advance until we find the proper
            ! primitives we need.
            if (jprat /= ja) cycle

            jpra    = iprimit(jpr)
            ccoef_j = cont_coef(ja, joa, jpra)
            if (abs(ccoef_j) < 1d-10) cycle

            accum = accum + ccoef_j * ccoef_i * pMat(mIndp, ispin)
          enddo

          oMat( mInd, ispin ) = oMat( mInd, ispin ) + accum
        enddo
      enddo
    enddo

    ! Send/receive the data from/to other processes.
    indStart = PRC%self_prs
    do iCom = 1, PRC%comms
      ! The communication is from dst to src
      if ( PRC%src(iCom) == Node ) then
        ! We receive the primitive-basis data from other processes.
        ! Receive first mm as the buffer size.
        call MPI_RECV( mm, 1, MPI_INTEGER, PRC%dst(iCom), 1, MPI_COMM_WORLD, &
                       Status, MPIerror )
        call MPI_RECV( buffer, mm, MPI_double_precision, PRC%dst(iCom), 1, &
                       MPI_COMM_WORLD, Status, MPIerror )

        ! And we now add the primitive components to the orbital matrix.
        mm = 0
        do ispin = 1, nspin
          do ii = 1, PRC%npr(iCom)
            ipr  = PRC%loc_ind(indStart + ii)
            ia   = iaprim(ipr)
            ipra = iprimit(ipr)
            iipr = ii + mm

            do io = lasto(ia-1) +1, lasto(ia)
              call GlobalToLocalOrb( io, Node, Nodes, iio )
              if (iio < 1) cycle
              ioa = iphorb(io)
              ccoef_i = cont_coef(ia, ioa, ipra)
              if (abs(ccoef_i) < 1d-10) cycle

              do jc = 1, numM(iio)
                mInd= listMptr(iio) + jc
                jo  = listM(mInd)
                ja  = iaorb(jo)
                joa = iphorb(jo)

                accum = 0.0_dp
                ! Here we cannot loop over lastpr(ja), since the matrices
                ! only contain certain combinations (non-zero) of primitives.
                do jpc = 1, numMp(iipr)
                  mIndp = listMptrp(iipr) + jpc
                  jpr   = listMp(mIndp)
                  jprat = iaprim(jpr)

                  ! We advance until we find the proper
                  ! primitives we need.
                  if (jprat /= ja) cycle

                  jpra    = iprimit(jpr)
                  ccoef_j = cont_coef(ja, joa, jpra)
                  if (abs(ccoef_j) < 1d-10) cycle

                  accum = accum + ccoef_j * ccoef_i * buffer(mm + jpc)
                enddo

                oMat( mInd, ispin ) = oMat( mInd, ispin ) + accum
              enddo
            enddo

            mm = mm + numMp(iipr)
          enddo
        enddo

      else
        ! Here we just send the data needed by other processes.
        mm = 0
        do ispin = 1, nspin
          do ii = 1, PRC%npr(iCom)
            ipr  = PRC%loc_ind(indStart + ii)
            call GlobalToLocalPrim( ipr, Node, Nodes, iipr )

            rowSize  = numMp(iipr)
            rowStart = listMptrp(iipr)

            buffer(mm+1 : mm+rowSize) = &
                  pMat(rowStart+1 : rowStart+rowSize, ispin)
            mm = mm + rowSize
          enddo
        enddo
        ! We first send the buffer size, then the buffer itself.
        call MPI_SEND( mm, 1, MPI_INTEGER, PRC%src(iCom), 1, MPI_COMM_WORLD, &
                       MPIerror )
        call MPI_SEND( buffer, mm, MPI_double_precision, PRC%src(iCom), 1, &
                       MPI_COMM_WORLD, MPIerror )
      endif

      indStart = indStart + PRC%npr(iCom)
    enddo
    call de_alloc( buffer , 'buffer' , 'contract_matrix' )
    call de_alloc( num_buf, 'num_buf', 'contract_matrix' )
    call de_alloc( ptr_buf, 'ptr_buf', 'contract_matrix' )
    call de_alloc( lst_buf, 'lst_buf', 'contract_matrix' )

#else
    ! Serial execution
    do ispin = 1, nspin
      ! Loop over all of the orbitals.
      do ipr = 1, nupr
        ipra = iprimit(ipr)
        ia   = iaprim(ipr)

        do io = lasto(ia-1)+1, lasto(ia)
          ia  = iaorb(io)
          ioa = iphorb(io)
          ccoef_i = cont_coef(ia,ioa,ipra)
          if (abs(ccoef_i) < 1d-10) cycle

          ! We then loop over all non-zero elements
          ! corresponding to a given orbital. Also, we
          ! need to recover the original atom and orbital
          ! identities.
          do jc = 1, numM(io)
            jo  = listM(listMptr(io) + jc)
            ja  = iaorb(jo)
            joa = iphorb(jo)

            accum = 0.0_dp
            ! Same as before, but we must now check that the
            ! atom id for both the primitive and the orbital
            ! coincide.
            do jpc = 1, numMp(ipr)
              jpr   = listMp(listMptrp(ipr) + jpc)
              jprat = iaprim(jpr)

              ! We advance until we find the proper
              ! primitives we need.
              if (jprat /= ja) cycle

              jpra    = iprimit(jpr)
              ccoef_j = cont_coef(ja,joa,jpra)
              if (abs(ccoef_j) < 1d-10) cycle

              accum = accum + ccoef_j * ccoef_i * &
                      pMat(listMptrp(ipr) + jpc, ispin)

            enddo
          enddo

          oMat( listMptr(io) + jc, ispin ) = &
              oMat( listMptr(io) + jc, ispin ) + accum
        enddo
      enddo

    enddo
#endif
  end subroutine contract_matrix

end module m_contract_comm
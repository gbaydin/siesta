module m_contract_comm_orb
  use precision, only: dp
  ! This module loans heavily from contract communication, even though the
  ! purpose is entirely different.
  ! In this case, we need to transfer data FROM the contracted space TO
  ! the primitive in order to calculate energy derivatives of the energy
  ! with respect to the contracction coefficients, to then calculate
  ! the new coefficients after an outer SCF cycle.
  implicit none
  public :: setup_orbital_comm        ! Sets up communication arrays.
  public :: add_dEda                  ! Adds energy derivative terms.
  public :: reset_dEda                ! Resets energy derivatives to 0.
  public :: advance_coefficients      ! Performs a coefficient move step.
  public :: renormalize_coefficients  ! Renormalizes coefficients if needed.

  private
  type orbital_comm
    integer :: comms     = 0  ! Number of communications.
    integer :: self_orbs = 0  ! Number of orbitals in this Node.
    integer :: cmax_orbs = 0  ! Max. number of orbitals to send/receive.
    integer :: tot_orbs  = 0  ! Total number of orbitals, including those
                              ! received.
    integer :: maxmsize  = 0  ! Max. size of matrix to send/receive.

    ! Buffer to contain data (size ?).
    integer, pointer, dimension(:) :: buf
    ! ID of source Nodes (size comms).
    integer, pointer, dimension(:) :: src
    ! ID of destination Nodes (size comms).
    integer, pointer, dimension(:) :: dst
    ! Orbitals to send/receive from each communication (size comms).
    integer, pointer, dimension(:) :: npr
    ! Converts received data to the local order (size matprims).
    integer, pointer, dimension(:) :: loc_ind
  end type orbital_comm

  ! Structure used to store the orbital data needed
  ! from other Nodes.
  type :: ext_orbital_data
    ! The number of orbitals needed from an external source.
    integer :: norb = 0

    integer, pointer, dimension(:) :: num
    integer, pointer, dimension(:) :: ptr
    integer, pointer, dimension(:) :: lst
  end type ext_orbital_data

  type(orbital_comm)     :: ORBC
  type(ext_orbital_data) :: extern_orb

  ! For convergence in coefficients.
  type convg_data
    real(dp) :: last = 0.0D0
    real(dp) :: step = 1.0D0
  end type convg_data
  type(convg_data) :: convergence
contains

  ! Sets up the information to pass between Nodes. Heavily based on
  ! dscfcomm.
  subroutine setup_orbital_comm( nAtoms, nPrims, nOrbs, iaprim, lasto, numM, &
                                 listM, listMptr )
  ! Input:
  !   integer nAtoms     : Total number of atoms in unit cell.
  !   integer nPrims     : Total number of orbitals in unit cell.
  !   integer nOrbs      : Total number of orbitals in unit cell.
  !   integer iaprim(*)  : Atom index corresponding to a given primitive.
  !   integer lasto(*)   : Index of the last orbital corresponding to a given
  !                        atom.
  !   integer numM(*)    : Number of non-zero elements in row of a
  !                        orbital-based matrix oMat.
  !   integer listMptr(*): Pointer to start of rows in oMat.
  !   integer listM(*)   : Column index of oMat.
  !
  ! Output:
  !   All outputs are within this module. This routine basically sets all of
  !   the attributes of ORBC (containing all of the node-communication related
  !   data) and extern_orb (containing all of the data needed from other nodes).
    use alloc         , only : de_alloc, re_alloc
    use parallel      , only : Node, Nodes
    use scheComm      , only : COMM_T, scheduleComm
    use parallelsubs  , only : GetNodeOrbs, GetNodePrims, GlobalToLocalOrb, &
                               WhichNodeOrb, WhichNodePrim
#ifdef MPI
    use mpi_siesta    , only : MPI_GATHER, MPI_RECV, MPI_SEND, MPI_INTEGER, &
                               MPI_COMM_WORLD, MPI_STATUS_SIZE
#endif
    implicit none
    integer, intent(in) :: nAtoms
    integer, intent(in) :: nPrims
    integer, intent(in) :: nOrbs
    integer, intent(in) :: iaprim(nPrims)
    integer, intent(in) :: lasto(0:nAtoms)
    integer, intent(in) :: numM(*)
    integer, intent(in) :: listM(*)
    integer, intent(in) :: listMptr(*)

    integer      :: io, ii, ipr, ioL, ioG, orbsNeeded, orbNode, iNode, &
                    NodeA, NodeB, nComm
    type(COMM_T) :: comm

#ifdef MPI
    integer      :: iRcv, numElems, nEle, MPIerror, Status(MPI_STATUS_SIZE)
    integer, pointer, dimension(:)   :: sndRcvBuffer
#endif

    integer, pointer, dimension(:)   :: hasOrbs, orbsGID, orbsGtmp, &
                                        orbsFromNode, NodeStart
    integer, pointer, dimension(:)   :: src, dst
    logical, pointer, dimension(:)   :: orbAdded
    integer, pointer, dimension(:,:) :: nOrbsExchanged

    if ( nodes == 1 ) return
    nullify( hasOrbs, orbsGtmp, orbAdded, orbsFromNode )
    call re_alloc( hasOrbs , 1, nOrbs , 'hasOrbs' , 'setup_orbital_comm' )
    call re_alloc( orbsGtmp, 1, nOrbs , 'orbsGtmp', 'setup_orbital_comm' )
    call re_alloc( orbAdded, 1, nAtoms, 'orbAdded', 'setup_orbital_comm' )
    call re_alloc( orbsFromNode, 0, Nodes-1, 'orbsFromNode', &
                   'setup_orbital_comm' )

    ! For each orbital, we look if a primitive is needed, and if so,
    ! we look for the Node containing that primitive. If it is in a
    ! different Node, we store that Node and the global primitive id.
    orbsNeeded      = 0
    orbsFromNode(:) = 0
    orbAdded(:)     = .false.


    do ipr = 1, nPrims
      call WhichNodePrim( ipr, Nodes, ii )
      if ( ii /= Node ) cycle

      ii = iaprim(ipr)
      if ( orbAdded(ii) ) cycle

      do io = lasto(ii-1) +1, lasto(ii)
        call WhichNodeOrb( io, Nodes, orbNode )
        orbsFromNode(orbNode) = orbsFromNode(orbNode) +1

        orbsNeeded = orbsNeeded +1
        hasOrbs(orbsNeeded)  = orbNode
        orbsGtmp(orbsNeeded) = io
      enddo

      orbAdded(ii) = .true.
    enddo

    ! Given that we look only for those orbitals needed, this
    ! number is much smaller then 'all of the other orbitals'.
    orbsNeeded      = orbsNeeded
    extern_orb%norb = orbsNeeded - orbsFromNode(Node)

    ! We now sort the primitive ids according to the Node of procedence.
    nullify( orbsGID, NodeStart )
    call re_alloc( orbsGID  , 1, orbsNeeded, 'orbsGID'  , &
                   'setup_orbital_comm' )
    call re_alloc( NodeStart, 0, Nodes     , 'NodeStart', &
                   'setup_orbital_comm' )

    NodeStart(0) = 1
    do iNode = 1, Nodes
      NodeStart(iNode) = NodeStart(iNode-1) + orbsFromNode(iNode-1)
    enddo

    do ii = 1, orbsNeeded
      orbNode                     = hasOrbs(ii)
      orbsGID(NodeStart(orbNode)) = orbsGtmp(ii)
      NodeStart(orbNode)          = NodeStart(orbNode) +1
    enddo

    ! We reset NodeStart for later usage.
    NodeStart(0) = 1
    do iNode = 1, Nodes
      NodeStart(iNode) = NodeStart(iNode-1) + orbsFromNode(iNode-1)
    enddo
    call de_alloc( orbsGtmp, 'orbsGtmp', 'setup_orbital_comm' )
    call de_alloc( hasOrbs , 'hasOrbs' , 'setup_orbital_comm' )

    ! We send all the orbitals needed to Node 0, which acts as master
    ! Node in order to schedule communications later.
    nullify( nOrbsExchanged )
    ii = 0
    if ( Node == 0 ) ii = Nodes-1
    call re_alloc( nOrbsExchanged, 0, ii, 0, ii, 'nOrbsExchanged', &
                   'setup_orbital_comm' )

#ifdef MPI
    call MPI_GATHER( orbsFromNode, Nodes, MPI_INTEGER, &
                     nOrbsExchanged(0,0), Nodes, MPI_INTEGER, 0, &
                     MPI_COMM_WORLD, MPIerror )
#else
    nOrbsExchanged(0,0) =  orbsFromNode(0)
#endif
    call de_alloc( orbsFromNode,'orbsFromNode','setup_orbital_comm' )

    ! Now we use Node 0 to schedule the communication between Nodes.
    if (Node == 0) then
      ! We count the number of communications needed
      nComm = 0
      do NodeA = 0, Nodes -1
      do NodeB = 0, Nodes -1
        if ( (NodeA /= NodeB) .and. (nOrbsExchanged(NodeB, NodeA) > 0) ) &
           nComm = nComm +1
      enddo
      enddo

      nullify( src, dst )
      call re_alloc( src, 1, nComm, 'src', 'setup_orbital_comm' )
      call re_alloc( dst, 1, nComm, 'dst', 'setup_orbital_comm' )

      ! Compute the communications, separating them between
      ! source (src) and destination (dst) for each communication.
      nComm = 0
      do NodeA = 0, Nodes-1
      do NodeB = 0, Nodes-1
        if ( (NodeA /= NodeB) .and. &
           ( nOrbsExchanged(NodeB, NodeA) /= 0 ) ) then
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
                     'setup_orbital_comm' )

      ! We send the communication schedule to other Nodes. We start from
      ! 2 instead of 1 since COMM ind array is allocated from 1 to N, and
      ! we will deal with this Node later.
      ! Here io and ipr do not refer to orbitals or orbitals, they are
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
            sndRcvBuffer( ii + 2*nComm ) = nOrbsExchanged(NodeA, NodeB)
          endif
        enddo

        ! We first send the amount of communications, then the buffer.
        call MPI_SEND( nComm       ,       1, MPI_INTEGER, iNode-1, 1, &
                       MPI_COMM_WORLD, MPIerror )
        call MPI_SEND( sndRcvBuffer, nComm*3, MPI_INTEGER, iNode-1, 1, &
                       MPI_COMM_WORLD, MPIerror )
      enddo

      call de_alloc( sndRcvBuffer, 'sndRcvBuffer', 'setup_orbital_comm' )
#endif
      ! Here we deal with master Node's comm scheduling.
      nComm = 0
      do io = 1, comm%Ncol
        if ( comm%Ind(io, 1) /= 0 ) nComm = nComm +1
      enddo
      ORBC%comms = nComm

      nullify(ORBC%buf)
      call re_alloc(ORBC%buf, 1, ORBC%comms*3, 'ORBC%buf', 'setup_orbital_comm')

      ORBC%src => ORBC%buf(             1:  ORBC%comms)
      ORBC%dst => ORBC%buf(  ORBC%comms+1:2*ORBC%comms)
      ORBC%npr => ORBC%buf(2*ORBC%comms+1:3*ORBC%comms)

      ii = 0
      do io = 1, comm%Ncol
        ipr = comm%ind(io,1)
        if ( ipr /= 0 ) then
          ii = ii + 1
          NodeA = src(ipr)-1
          NodeB = dst(ipr)-1
          ORBC%src(ii) = NodeA
          ORBC%dst(ii) = NodeB
          ORBC%npr(ii) = nOrbsExchanged(NodeA,NodeB)
        endif
      enddo

      call de_alloc( comm%ind, 'comm%ind', 'setup_orbital_comm' )
      call de_alloc( src     , 'src'     , 'setup_orbital_comm' )
      call de_alloc( dst     , 'dst'     , 'setup_orbital_comm' )
    else
      ! We deal with the rest of the Nodes in a similar fashion.
#ifdef MPI
      call MPI_RECV( ORBC%comms, 1, MPI_INTEGER, 0, 1, MPI_COMM_WORLD, Status, &
                     MPIerror )
#endif
      nullify( ORBC%buf )
      call re_alloc(ORBC%buf, 1, ORBC%comms*3, 'ORBC%buf', 'setup_orbital_comm')

#ifdef MPI
      call MPI_RECV( ORBC%buf, ORBC%comms*3, MPI_INTEGER, 0, 1, MPI_COMM_WORLD, &
                     Status, MPIerror )
#endif
      ORBC%src  => ORBC%buf(             1:  ORBC%comms)
      ORBC%dst  => ORBC%buf(  ORBC%comms+1:2*ORBC%comms)
      ORBC%npr => ORBC%buf(2*ORBC%comms+1:3*ORBC%comms)
    endif
    call de_alloc(nOrbsExchanged, 'nOrbsExchanged', 'setup_orbital_comm')

    ! For now, we have set the main communication variables: number of
    ! number of communications, sender and receiver for each communication,
    ! and the amount of orbitals transfered in each communication.

    ! We now proceed to compute the number of elements that should be transfered
    ! between each sender and receiver, given that each orbital implies an
    ! entire row of a given matrix (S, H, etc.)

    ! First, set the total number of orbitals involved.
    ORBC%self_orbs = NodeStart(Node +1) - NodeStart(Node)
    ORBC%tot_orbs  = ORBC%self_orbs
    do ii = 1, ORBC%comms
      ORBC%tot_orbs = ORBC%tot_orbs + ORBC%npr(ii)
    enddo

    ! Store the local ID of every orbital, either received
    ! or stored here.
    nullify( ORBC%loc_ind )
    call re_alloc( ORBC%loc_ind, 1, ORBC%tot_orbs, 'ORBC%loc_ind', &
                   'setup_orbital_comm' )
    ipr = NodeStart(Node)
    ORBC%loc_ind( 1 : ORBC%self_orbs ) = orbsGID( ipr : ipr + ORBC%self_orbs -1 )

#ifdef MPI
    ! In this case SRC is the receiver and DST the sender. This is because SRC
    ! needs to collect which orbitals to send to DST for later.
    io  = ORBC%self_orbs +1
    do ii = 1, ORBC%comms
      if ( ORBC%src(ii) == Node ) then
        call MPI_RECV( ORBC%loc_ind(io), ORBC%npr(ii), MPI_INTEGER, ORBC%dst(ii),&
                       1, MPI_COMM_WORLD, Status, MPIerror )
      else
        ipr = NodeStart( ORBC%src(ii) )
        ORBC%loc_ind(io : io+ORBC%npr(ii)-1) = orbsGID(ipr : ipr+ORBC%npr(ii)-1)

        call MPI_SEND( orbsGID(ipr), ORBC%npr(ii), MPI_INTEGER, ORBC%src(ii), &
                       1, MPI_COMM_WORLD, MPIerror )
      endif
      io = io + ORBC%npr(ii)
    enddo
#endif
  call de_alloc( NodeStart, 'NodeStart', 'setup_orbital_comm' )
  call de_alloc( orbsGID , 'orbsGID' , 'setup_orbital_comm' )

  ORBC%cmax_orbs = 0
  do ii = 1, ORBC%comms
    ORBC%cmax_orbs = max(ORBC%cmax_orbs, ORBC%npr(ii))
  enddo

  ! Now that we have all of the communication set-up, we exchange the
  ! required information of num, listptr, and list.
  call re_alloc( extern_orb%num, 1, max(1,extern_orb%norb), 'extern_orb%num', &
                 'setup_orbital_comm' )
  call re_alloc( extern_orb%ptr, 1, max(1,extern_orb%norb), 'extern_orb%ptr', &
                 'setup_orbital_comm' )

#ifdef MPI
  nullify( sndRcvBuffer )
  call re_alloc( sndRcvBuffer, 1, max(1,ORBC%cmax_orbs), 'sndRcvBuffer2', &
                 'setup_orbital_comm' )

  io   = ORBC%self_orbs
  iRcv = 0
  do ii = 1, ORBC%comms
    if ( ORBC%src(ii) == Node ) then
      ! We build the buffer to send.
      numElems = 0
      do ipr = 1, ORBC%npr(ii)
        ioG = ORBC%loc_ind(ipr + io)
        call GlobalToLocalOrb( ioG, Node, Nodes, ioL )
        sndRcvBuffer(ipr) = numM(ioL)
        numElems = numElems + numM(ioL)
      enddo

      call MPI_SEND( sndRcvBuffer, ORBC%npr(ii), MPI_INTEGER, ORBC%dst(ii), &
                     1, MPI_COMM_WORLD, MPIerror )
    else
      numElems = 0
      call MPI_RECV( sndRcvBuffer, ORBC%npr(ii), MPI_INTEGER, ORBC%src(ii), &
                     1, MPI_COMM_WORLD, Status, MPIerror )

      do ipr = 1, ORBC%npr(ii)
        extern_orb%num(iRcv+ipr) = sndRcvBuffer(ipr)
        numElems = numElems + numM(ioL)
      enddo
      iRcv = iRcv + ORBC%npr(ii)
    endif
    if ( numElems > ORBC%maxmsize ) ORBC%maxmsize = numElems
    io = io + ORBC%npr(ii)
  enddo
#endif

  ! Setting up the pointer list is relatively easy.
  extern_orb%ptr(1) = 0
  do ipr = 2, extern_orb%norb
    extern_orb%ptr(ipr) = extern_orb%ptr(ipr-1) + extern_orb%num(ipr-1)
  enddo

  ! Now we finally need to exchange the "listh" analog.
  ipr = extern_orb%ptr(extern_orb%norb) + extern_orb%num(extern_orb%norb)
  call re_alloc( extern_orb%lst, 1, max(1,ipr), 'extern_orb%lst', &
                 'setup_orbital_comm' )

#ifdef MPI
  nullify( sndRcvBuffer )
  call re_alloc( sndRcvBuffer, 1, max(1,ORBC%maxmsize), 'sndRcvBuffer3', &
                 'setup_orbital_comm' )

  io   = ORBC%self_orbs
  iRcv = 0
  nEle = 0
  do ii = 1, ORBC%comms
    if ( ORBC%src(ii) == Node ) then
      ! If this is the source Node, copy data into a buffer and send it to the
      ! receiver.
      numElems = 0
      do ipr = 1, ORBC%npr(ii)
        ioG = ORBC%loc_ind(io+ipr)
        call GlobalToLocalOrb( ioG, Node, Nodes, ioL )
        sndRcvBuffer(numElems+1 : numElems+numM(ioL)) = &
                    listM(listMptr(ioL)+1: listMptr(ioL) + numM(ioL))
        numElems = numElems + numM(ioL)
      enddo

      call MPI_SEND( sndRcvBuffer, numElems, MPI_INTEGER, ORBC%dst(ii), 1, &
                     MPI_COMM_WORLD, MPIerror )
    else
      ! If this is the destination Node, receive data from source Node.
      numElems = 0
      do ipr = 1, ORBC%npr(ii)
        numElems = numElems + extern_orb%num(iRcv+ipr)
      enddo
      call MPI_RECV( sndRcvBuffer, numElems, MPI_INTEGER, ORBC%src(ii), 1, &
                     MPI_COMM_WORLD, Status, MPIerror )

      extern_orb%lst(nEle+1 : nEle+numElems) = sndRcvBuffer(1:numElems)

      iRcv = iRcv + ORBC%npr(ii)
      nEle = nEle + numElems
    endif
    io = io + ORBC%npr(ii)
  enddo
#endif

  end subroutine setup_orbital_comm

  ! Add a term to dEda
  subroutine add_dEda(maxnM,  numM,  listMptr,  listM,        &
                      maxnMp, numMp, listMptrp, listMp,       &
                      lastpr, iaorb, iphorb, iaprim, iprimit, &
                      nupr, nuo, nAtm, nSpin, pMat, oMat, subtract, pDmat)
  ! Adds terms to the derivative of the energy with respect to
  ! contraction coefficients.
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
  !   integer lastpr(*)          : Index of the last orbital corresponding to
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
  !   real*8  oMat(maxnM,nSpin)  : Matrix in the orbital-basis space.
  !   logical addToMat           : Add components to an existing orbital-basis
  !                                matrix instead of just converting from
  !                                primitive-based to orbital-based.
  ! Input / Output:
  !   pDmat(maxnMp)              : A matrix in the primitive basis that
  !                                stores contributions to derivatives in the
  !                                primitive space. It will be needed later
  !                                in order to advance the coefficients.
  !   The rest of the output is stored in the contract_basis module via the
  !   add_deriv method (i.e. we ADD to the existing derivatives.)
    use precision     , only : dp
    use alloc         , only : re_alloc, de_alloc
    use contract_basis, only : cont_coef, add_deriv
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
    integer , intent(in)    :: nupr
    integer , intent(in)    :: nuo
    integer , intent(in)    :: nAtm
    integer , intent(in)    :: iaorb(*)
    integer , intent(in)    :: iphorb(*)
    integer , intent(in)    :: iaprim(*)
    integer , intent(in)    :: iprimit(*)
    integer , intent(in)    :: lastpr(0:nAtm)
    integer , intent(in)    :: numM(*)
    integer , intent(in)    :: listM(*)
    integer , intent(in)    :: listMptr(*)
    integer , intent(in)    :: numMp(*)
    integer , intent(in)    :: listMp(*)
    integer , intent(in)    :: listMptrp(*)
    logical , intent(in)    :: subtract
    real(dp), intent(in)    :: pMat(maxnMp,nSpin)
    real(dp), intent(in)    :: oMat(maxnM ,nSpin)
    real(dp), intent(inout), optional :: pDmat(maxnMp)

    integer  :: ia, io, ioa, ipr, ipra, jc , iSpin, sgn, &
                ja, jo, joa, jpr, jpra, jpc, jprat
    real(dp) :: accum, accumpr, cCoef_j
    logical  :: calc_dmatrix
#ifdef MPI
    integer           :: MPIerror, Status(MPI_STATUS_SIZE), iio , ii, iipr,   &
                         ioL, iCom, mInd, mIndp, rowSize, rowStart, indStart, &
                         iRcv
    real(dp), pointer :: buffer(:)
#endif

    sgn = 2
    if ( subtract ) sgn = -2
    calc_dmatrix = .false.
    if ( present(pDmat) ) calc_dmatrix = .true.

    if ( nodes == 1 ) then
      ! Serial execution
      do iSpin = 1, nSpin
        ! Loop over all of the orbitals.
        do io = 1, nuo
          ioa = iphorb(io)
          ia  = iaorb(io)

          do ipr = lastpr(ia-1) +1, lastpr(ia)
            ipra = iprimit(ipr)

            if ( abs(cont_coef(ia, ioa, ipra)) < 1d-10 ) cycle
            ! We then loop over all non-zero elements
            ! corresponding to a given orbital. Also, we
            ! need to recover the original atom and orbital
            ! identities.
            accum = 0.0_dp

            do jc = 1, numM(io)
              mInd = listMptr(io) + jc
              jo   = listM(mInd)
              ja   = iaorb(jo)
              joa  = iphorb(jo)

              ! Same as before, but we must now check that the
              ! atom id for both the primitive and the orbital
              ! coincide.
              accumpr = 0.0_dp
              do jpc = 1, numMp(ipr)
                mIndp = listMptrp(ipr) + jpc
                jpr   = listMp(mIndp)
                jprat = iaprim(jpr)

                ! We advance until we find the proper
                ! primitives we need.
                if ( jprat /= ja ) cycle

                jpra    = iprimit(jpr)
                cCoef_j = cont_coef(ja, joa, jpra)

                if ( calc_dmatrix ) pDmat(mIndp) = pDmat(mIndp) &
                                    + pMat(mIndp, iSpin) * oMat(mInd, iSpin)
                if ( abs(cCoef_j) < 1d-10 ) cycle
                accumpr = accumpr + cCoef_j * pMat(mIndp, iSpin)
              enddo
              accum = accum + accumpr * oMat(mInd, iSpin)
            enddo

            accum = sgn * accum
            call add_deriv( ia, ioa, ipra, accum )
          enddo
        enddo
      enddo
      return
    endif

#ifdef MPI
    nullify( buffer ) ! Buffer for send-receive.
    call re_alloc(buffer, 1, ORBC%maxmsize * nSpin, 'buffer', 'contract_matrix')

    do iSpin = 1, nSpin
      do ioL = 1, ORBC%self_orbs
        io  = ORBC%loc_ind(ioL)
        ia  = iaorb(io)
        ioa = iphorb(io)
        call GlobalToLocalOrb( io, Node, Nodes, iio )

        do ipr = lastpr(ia-1)+1, lastpr(ia)
          call GlobalToLocalPrim( ipr, Node, Nodes, iipr )
          if ( iipr < 1 ) cycle
          ipra = iprimit(ipr)
          if ( abs(cont_coef(ia, ioa, ipra)) < 1d-10 ) cycle

          accum = 0.0_dp
          do jc = 1, numM(iio)
            mInd= listMptr(iio) + jc
            jo  = listM(mInd)
            ja  = iaorb(jo)
            joa = iphorb(jo)


            ! Here we cannot loop over lastpr(ja), since the matrices
            ! only contain certain combinations (non-zero) of primitives.
            accumpr = 0.0_dp
            do jpc = 1, numMp(iipr)
              mIndp = listMptrp(iipr) + jpc
              jpr   = listMp(mIndp)
              jprat = iaprim(jpr)

              ! We advance until we find the proper
              ! primitives we need.
              if ( jprat /= ja ) cycle

              jpra    = iprimit(jpr)
              cCoef_j = cont_coef(ja, joa, jpra)

              if ( calc_dmatrix ) pDmat(mIndp) = pDmat(mIndp) &
                                  + pMat(mIndp, iSpin) * oMat(mInd, iSpin)

              if ( abs(cCoef_j) < 1d-10 ) cycle
              accumpr = accumpr + cCoef_j * pMat(mIndp, iSpin)
            enddo
            accum = accum + accumpr * oMat(mInd, iSpin)
          enddo
          accum = sgn * accum

          call add_deriv( ia, ioa, ipra, accum )
        enddo
      enddo
    enddo

    ! Send/receive the data from/to other processes.
    indStart = ORBC%self_orbs
    iRcv     = 0
    do iCom = 1, ORBC%comms
      if ( ORBC%dst(iCom) == Node ) then
        ! We receive the primitive-basis data from other processes.
        ! Receive first mm as the buffer size.
        call MPI_RECV( ioL, 1, MPI_INTEGER, ORBC%src(iCom), 1, MPI_COMM_WORLD, &
                       Status, MPIerror )
        call MPI_RECV( buffer, ioL, MPI_double_precision, ORBC%src(iCom), 1, &
                       MPI_COMM_WORLD, Status, MPIerror )

        ! And we now add the primitive components to the orbital matrix.
        ioL = 0
        do iSpin = 1, nSpin
          do ii = 1, ORBC%npr(iCom)
            io  = ORBC%loc_ind(indStart + ii)
            ia  = iaorb(io)
            ioa = iphorb(io)
            iio = ii + iRcv

            do ipr = lastpr(ia-1) +1, lastpr(ia)
              call GlobalToLocalPrim( ipr, Node, Nodes, iipr )
              if ( iipr < 1 ) cycle
              ipra = iprimit(ipr)
              if ( abs(cont_coef(ia, ioa, ipra)) < 1d-10 ) cycle

              accum = 0.0_dp
              do jc = 1, extern_orb%num(iio)
                mInd= extern_orb%ptr(iio) + jc
                jo  = extern_orb%lst(mInd)
                ja  = iaorb(jo)
                joa = iphorb(jo)

                ! Here we cannot loop over lastpr(ja), since the matrices
                ! only contain certain combinations (non-zero) of primitives.
                accumpr = 0.0_dp
                do jpc = 1, numMp(iipr)
                  mIndp = listMptrp(iipr) + jpc
                  jpr   = listMp(mIndp)
                  jprat = iaprim(jpr)

                  ! We advance until we find the proper
                  ! primitives we need.
                  if ( jprat /= ja ) cycle

                  jpra    = iprimit(jpr)
                  cCoef_j = cont_coef(ja, joa, jpra)

                  if ( calc_dmatrix ) pDmat(mIndp) = pDmat(mIndp) &
                                      + pMat(mIndp, iSpin) * buffer(ioL + jc)

                  if ( abs(cCoef_j) < 1d-10 ) cycle
                  accumpr = accumpr + cCoef_j * pMat( mIndp, iSpin )
                enddo
                accum = accum + accumpr * buffer(ioL + jc)
              enddo
              accum = sgn * accum

              call add_deriv( ia, ioa, ipra, accum )
            enddo
            ioL = ioL + extern_orb%num(iio)
          enddo
        enddo
        iRcv = iRcv + ORBC%npr(iCom)
      else
        ! Here we just send the data needed by other processes.
        ioL = 0
        do iSpin = 1, nSpin
          do ii = 1, ORBC%npr(iCom)
            io  = ORBC%loc_ind(indStart + ii)
            call GlobalToLocalOrb( io, Node, Nodes, iio )

            rowSize  = numM(iio)
            rowStart = listMptr(iio)

            buffer(ioL+1 : ioL+rowSize) = &
                  oMat(rowStart+1 : rowStart+rowSize, iSpin)
            ioL = ioL + rowSize
          enddo
        enddo
        ! We first send the buffer size, then the buffer itself.
        call MPI_SEND( ioL, 1, MPI_INTEGER, ORBC%dst(iCom), 1, MPI_COMM_WORLD, &
                       MPIerror )
        call MPI_SEND( buffer, ioL, MPI_double_precision, ORBC%dst(iCom), 1, &
                       MPI_COMM_WORLD, MPIerror )
      endif

      indStart = indStart + ORBC%npr(iCom)
    enddo
    call de_alloc( buffer , 'buffer' , 'contract_matrix' )
#endif
  end subroutine add_dEda

  subroutine reset_dEda(n_atoms, isa)
    use atmfuncs      , only : noprims, nofis
    use contract_basis, only : set_deriv
    use precision     , only : dp

    implicit none
    integer, intent(in) :: n_atoms
    integer, intent(in) :: isa(*)

    integer :: is, iatom, iorb, iprim

    do iatom = 1, n_atoms
      is = isa(iatom)

      do iorb = 1, nofis(is)
      do iprim = 1, noprims(is)
        call set_deriv(iatom, iorb, iprim, 0.0_dp)
      enddo
      enddo
    enddo
  end subroutine reset_dEda

  subroutine advance_coefficients( nupr, nuat, iaprim, iprimit, isa, &
                                   numMp, listMptrp, listMp, pDmat , &
                                   deriv_sum, cont_iter )
    use atmfuncs      , only : nofis, noprims
    use contract_basis, only : cont_deriv, cont_coef, set_coef, &
                               get_total_coefs
    use parallel      , only : Node, Nodes
    use parallelsubs  , only : GlobalToLocalPrim
    use precision     , only : dp
#ifdef MPI
    use mpi_siesta    , only : MPI_COMM_WORLD, MPI_ALLREDUCE, &
                               MPI_double_precision, MPI_sum
#endif
    implicit none
    integer , intent(in)  :: nupr
    integer , intent(in)  :: nuat
    integer , intent(in)  :: cont_iter
    integer , intent(in)  :: iaprim(*)
    integer , intent(in)  :: iprimit(*)
    integer , intent(in)  :: isa(*)
    integer , intent(in)  :: numMp(*)
    integer , intent(in)  :: listMptrp(*)
    integer , intent(in)  :: listMp(*)
    real(dp), intent(in)  :: pDmat(*)
    real(dp), intent(out) :: deriv_sum

    integer  :: ipr, ipra, ioa, is, ia, iipr, mIndp, &
                jpr, jpra, joa, js, ja, jpc
    real(dp) :: termA, termB, lambda_step, accum_a, accum_b
#ifdef MPI
    integer  :: MPIerror
    real(dp) :: buffer(2), rcvbuffer(2)
#endif

#ifdef NOTNOW
    ! We first calculate our local values for A and B.
    termA = 0.0_dp
    termB = 0.0_dp
    do ipr = 1, nupr
      call GlobalToLocalPrim( ipr, Node, Nodes, iipr )
      if ( iipr < 1 ) cycle
      ia   = iaprim(ipr)
      is   = isa(ia)
      ipra = iprimit(ipr)

      accum_a = 0.0_dp
      do jpc = 1, numMp(iipr)
        mIndp = listMptrp(iipr) + jpc
        jpr   = listMp(mIndp)
        jpra  = iprimit(jpr)
        ja    = iaprim(jpr)
        js    = isa(ja)

        do joa = 1, nofis(js)
          accum_a = accum_a + pDmat(mIndp) * cont_deriv(ja, joa, jpra)

          accum_b = 0.0_dp
          do ioa = 1, nofis(is)
            accum_b = accum_b + cont_deriv(ia, ioa, ipra)
          enddo
          termB = termB + accum_b * pDmat(mIndp) * cont_deriv(ja, joa, jpra)
        enddo
      enddo

      ! Since every primitive is involved in every orbital, we need
      ! to add this term a number of times equal to said orbital.
      termA = termA + accum_a * accum_a !* nofis(is)
    enddo


    ! We now collect all and add the values of A and B, then
    ! we calculate the move step lambda
#ifdef MPI
    buffer(1) = termA
    buffer(2) = termB
    rcvbuffer = 0.0_dp

    call MPI_ALLREDUCE( buffer, rcvbuffer, 2, MPI_double_precision, &
                        MPI_sum, MPI_COMM_WORLD, MPIerror )

    termA = rcvbuffer(1)
    termB = rcvbuffer(2)
#endif
#endif
    ! We now move coefficients by  - lambda * deriv.
    ! We must also renormalize them to guarantee a proper wavefunction.
    ! Here accum_b stores the quadratic difference beween current and
    ! previous coefficients to check for convergence.
    accum_b  = 0.0_dp
    do ia = 1, nuat
      is = isa(ia)

      do ioa = 1, nofis(is)
        ! We add the -lamda * deriv term, accumulating
        ! the quadratic difference for convergence.
        do ipra = 1, noprims(is)
          termA   = cont_deriv(ia, ioa, ipra)
          accum_b = accum_b + termA * termA
        enddo
      enddo
    enddo

    deriv_sum = sqrt( accum_b / get_total_coefs() )
    termA = 2.0_dp * ( deriv_sum - convergence%last ) / &
                     ( deriv_sum + convergence%last )

    convergence%step = 1.0_dp


    print*, "STEP", convergence%step, convergence%last, deriv_sum, termA
    convergence%last = deriv_sum

    ! Getting the step, we now move things.
    lambda_step = convergence%step

    ! We reset the step size in case the module of the derivative has increased.

    do ia = 1, nuat
      is = isa(ia)
      do ioa = 1, nofis(is)
        ! We add the -lamda * deriv term, accumulating
        ! the quadratic difference for convergence.
        do ipra = 1, noprims(is)
          termA = cont_deriv(ia, ioa, ipra)
          termA = cont_coef(ia, ioa, ipra) - lambda_step * termA
          call set_coef(ia, ioa, ipra, termA)
        enddo
      enddo
    enddo

  end subroutine advance_coefficients

  subroutine renormalize_coefficients( n_atoms, isa, n_orb, lasto, iphorb, &
                                       numM, listMptr, listM, Smat )
    use alloc         , only: re_alloc, de_alloc
    use precision     , only: dp
    use contract_basis, only: normalize_contraction
    use parallel      , only: Node, Nodes
    use parallelsubs  , only: GlobalToLocalOrb
#ifdef MPI
    use mpi_siesta    , only: MPI_ALLREDUCE, MPI_double_precision, MPI_sum, &
                              MPI_COMM_WORLD
#endif

    implicit none
    integer , intent(in) :: n_atoms
    integer , intent(in) :: isa(*)
    integer , intent(in) :: n_orb
    integer , intent(in) :: lasto(0:n_atoms)
    integer , intent(in) :: iphorb(*)
    integer , intent(in) :: numM(*)
    integer , intent(in) :: listMptr(*)
    integer , intent(in) :: listM(*)
    real(dp), intent(in) :: Smat(*)

    integer :: is, ia, io, jo, jc, mInd, iio
    real(dp), pointer :: norm_coef(:)

#ifdef MPI
    real(dp), pointer :: rcvbuffer(:)
    integer :: MPI_error
#endif

    nullify( norm_coef )
    call re_alloc( norm_coef, 1, n_orb, 'norm_coef', &
                   'renormalize_coefficients' )
    norm_coef = 0.0d0

    do io = 1, n_orb
      call GlobalToLocalOrb( io, Node, Nodes, iio )
      if ( iio < 1 ) cycle

      do jc = 1, numM(iio)
        mInd = listMptr(iio) + jc
        jo   = listM(mInd)

        ! We only need diagonal terms.
        if ( jo /= io) cycle

        norm_coef(io) = 1.0_dp / sqrt( Smat(mInd) )
      enddo
    enddo

#ifdef MPI
    if ( nodes > 1) then
      nullify( rcvbuffer )
      call re_alloc( rcvbuffer, 1, n_orb, 'rcvbuffer', &
                     'renormalize_coefficients' )
      call MPI_ALLREDUCE( norm_coef, rcvbuffer, n_orb, MPI_double_precision, &
                          MPI_sum, MPI_COMM_WORLD, MPI_error )

      norm_coef(1:n_orb) = rcvbuffer(1:n_orb)
      call de_alloc( rcvbuffer, 'rcvbuffer', 'renormalize_coefficients' )
    endif
#endif

    do ia = 1, n_atoms
      is = isa(ia)

      do io = lasto(ia-1) +1, lasto(ia)
        mInd = iphorb(io)
        call normalize_contraction( ia, is, mInd, norm_coef(io) )
      enddo
    enddo

    call de_alloc( norm_coef, 'norm_coef', 'renormalize_coefficients' )
  end subroutine renormalize_coefficients
end module m_contract_comm_orb
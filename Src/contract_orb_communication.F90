!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module m_contract_comm_orb
  ! This module handles the communation for those situations where contracted
  ! orbital data is needed for the primitive space or coefficient calculations.
  ! Aside from trivial routines, this module does three things:
  !   * Sets up communication between nodes to pass required data from the
  !     contracted orbital space (intended for Dscf and Escf matrices).
  !   * Calculates the coefficient derivatives dEda.
  !   * Calculates a preconditioner/initial H0 for the LBFGS algorithm that
  !     minimises contraction coefficients.
  !
  ! This module loans heavily from contract communication, even though the
  ! purpose is entirely different.
  implicit none
  public :: setup_orbital_comm        ! Sets up communication arrays.
  public :: add_dEda                  ! Adds energy derivative terms.
  public :: reset_dEda                ! Resets energy derivatives to 0.
  public :: add_precond_linear
  public :: destroy_orb_comm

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
contains
  subroutine destroy_orb_comm()
    use alloc, only : de_alloc
    implicit none

    call de_alloc( ORBC%buf, "ORBC%buf", "destroy_orb_comm" )
    call de_alloc( ORBC%loc_ind, "ORBC%loc_ind", "destroy_orb_comm" )
    nullify( ORBC%buf, ORBC%dst,  ORBC%src, ORBC%npr, ORBC%loc_ind )

    call de_alloc( extern_orb%num, "extern_orb%num", "destroy_orb_comm" )
    call de_alloc( extern_orb%ptr, "extern_orb%ptr", "destroy_orb_comm" )
    call de_alloc( extern_orb%lst, "extern_orb%lst", "destroy_orb_comm" )
    nullify( extern_orb%num, extern_orb%ptr, extern_orb%lst )
  end subroutine destroy_orb_comm

  subroutine setup_orbital_comm( nAtoms, nPrims, nOrbs, iaprim, lasto, numM, &
                                 listM, listMptr )
    ! This routine performs similarily to dscfcomm.
    !   We first store which orbitals are needed by each node, and thus the
    ! number of orbitals needed in an information exchange between them.
    !   Then node 0 sets up the communication via schecomm, and distributes
    ! the relevant information to all other nodes.
    !   Afterwards, we set up the following information:
    !     * The number of orbitals that we already have in this node.
    !     * The number of orbitals sent/received by each communication.
    !     * The indices of both of those.
    !     * The number of elements within each matrix column belonging to
    !       that orbital, and the total for each communication. The maximum
    !       between all communications sets the buffer size. This basically
    !       involves exchanging the information in numh and listhptr.
    !
    ! Input:
    !   nAtoms     : Total number of atoms in unit cell.
    !   nPrims     : Total number of orbitals in unit cell.
    !   nOrbs      : Total number of orbitals in unit cell.
    !   iaprim(*)  : Atom index corresponding to a given primitive.
    !   lasto(*)   : Index of the last orbital corresponding to a given atom.
    !   numM(*)    : Number of non-zero elements in row of a contracted
    !                orbital matrix oMat.
    !   listMptr(*): Pointer to start of rows in oMat.
    !   listM(*)   : Column index of oMat.
    !
    ! Output:
    !   All outputs are within this module. This routine basically sets all of
    !   the attributes of ORBC (containing all of the node-communication related
    !   data) and extern_orb (containing all of the data needed from other nodes).
    use alloc         , only : de_alloc, re_alloc
    use parallel      , only : Node, Nodes
    use parallelsubs  , only : GetNodeOrbs, GetNodePrims, GlobalToLocalOrb, &
                               WhichNodeOrb, WhichNodePrim
    use scheComm      , only : COMM_T, scheduleComm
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
    call timer('setup_orbital_comm', 1)
    call destroy_orb_comm()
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
      ORBC%src => ORBC%buf(             1:  ORBC%comms)
      ORBC%dst => ORBC%buf(  ORBC%comms+1:2*ORBC%comms)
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
    call re_alloc( extern_orb%num, 1, max(1,extern_orb%norb), &
                   'extern_orb%num', 'setup_orbital_comm' )
    call re_alloc( extern_orb%ptr, 1, max(1,extern_orb%norb), &
                   'extern_orb%ptr', 'setup_orbital_comm' )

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
          numElems = numElems + sndRcvBuffer(ipr)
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
        ! If this is the source Node, copy data into a buffer and send it
        ! to the receiver.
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
    call timer('setup_orbital_comm', 2)
  end subroutine setup_orbital_comm

  subroutine add_dEda( maxnM, numM, listMptr, listM, maxnMp, numMp, listMptrp, &
                       listMp, lastpr, iaorb, iphorb, iprimit, nuo, nAtm,      &
                       nPrim, nSpin, hMat, pMat, sMat, eMat )
    ! Adds terms to the derivative of the energy with respect to
    ! contraction coefficients, according to the equation found in Ozaki, 2003:
    !
    !   dE/da_iq = 4 * sum_j ( < chi_q | H | phi_j > Pmat_ij -
    !                          < chi_q | phi_j > Emat_ij )
    !
    ! Where chi are the primitive basis and phi the contracted ones, Pmat is the
    ! density matrix (Dscf) and Emat is the energy density matrix (Escf). For
    ! the purposes of this calculation, we also expand the phi_j orbitals in
    ! terms of their basis orbitals chi_r:
    !
    !   phi_j = sum_r ( a_jr * chi_r )
    !
    ! Input:
    !   maxnM             : First dimension of oMat, indicates the
    !                       maximum number of nonzero elements in oMat.
    !   numM(*)           : Number of non-zero elements in row of oMat.
    !   listMptr(*)       : Pointer to start of rows in oMat.
    !   listM(*)          : Column index of oMat.
    !   maxnMp            : First dimension of pMat, indicates the
    !                       maximum number of nonzero elements in pMat.
    !   numMp(*)          : Number of non-zero elements in row of pMat.
    !   listMptrp(*)      : Pointer to start of rows in pMat.
    !   listMp(*)         : Column index of pMat.
    !   lastpr(*)         : Index of the last primitive orbital
    !                       corresponding to a given atom.
    !   iaorb(*)          : Atom index corresponding to a given orbital.
    !   iphorb(*)         : Orbital index corresponding to a given
    !                       orbital within its atom.
    !   iprimit(*)        : Primitive index corresponding to a given
    !                       primitive orbital within its atom.
    !   nuo               : The number of contracted orbitals in unit cell.
    !   nAtm              : Number of atoms in supercell.
    !   nPrim             : Number of primitive orbitals in supercell.
    !   nSpin             : Number of spin components.
    !   hMat(maxnMp,nSpin): Hamiltonian matrix (primitive).
    !   pMat(maxnM,nSpin) : Density matrix (contracted).
    !   sMat(maxnMp,nSpin): Overlap matrix (primitive).
    !   eMat(maxnM,nSpin) : Energy density matrix (contracted).
    !
    ! Output:
    !   The output is stored in the contract_basis module via the
    !   add_deriv method (i.e. we ADD to the existing derivatives.)
    use alloc         , only : re_alloc, de_alloc
    use contract_basis, only : cont_coef, add_deriv
    use precision     , only : dp
    use parallel      , only : Nodes
#ifdef MPI
    use mpi_siesta    , only : MPI_SEND, MPI_RECV, MPI_STATUS_SIZE, &
                               MPI_COMM_WORLD, MPI_INTEGER, &
                               MPI_double_precision
    use parallel      , only : Node
    use parallelsubs  , only : GlobalToLocalPrim, GlobalToLocalOrb
#endif

    implicit none
    integer , intent(in) :: maxnMp
    integer , intent(in) :: maxnM
    integer , intent(in) :: nSpin
    integer , intent(in) :: nuo
    integer , intent(in) :: nAtm
    integer , intent(in) :: nPrim
    integer , intent(in) :: iaorb(*)
    integer , intent(in) :: iphorb(*)
    integer , intent(in) :: iprimit(*)
    integer , intent(in) :: lastpr(0:nAtm)
    integer , intent(in) :: numM(*)
    integer , intent(in) :: listM(*)
    integer , intent(in) :: listMptr(*)
    integer , intent(in) :: numMp(*)
    integer , intent(in) :: listMp(*)
    integer , intent(in) :: listMptrp(*)
    real(dp), intent(in) :: hMat(maxnMp,nSpin)
    real(dp), intent(in) :: pMat(maxnM ,nSpin)
    real(dp), intent(in) :: sMat(maxnMp)
    real(dp), intent(in) :: eMat(maxnM ,nSpin)

    integer  :: ia, io, ioa, ipr, ipra, iSpin, mIndp, mInd, &
                ja, jo, joa, jpr, jpra, jc
    real(dp) :: accum, cCoef_j, accum_s, accum_h
    integer , pointer :: prim_idx(:)
#ifdef MPI
    integer           :: MPIerror, Status(MPI_STATUS_SIZE), iio , ii, iipr,   &
                         ioL, iCom, rowSize, rowStart, indStart, iRcv
    real(dp), pointer :: buffer_p(:), buffer_e(:)
#endif
    call timer('add_dEda', 1)

    nullify( prim_idx )
    call re_alloc( prim_idx, 1, nPrim, 'prim_idx', 'add_dEda')
    prim_idx(1:nPrim) = 0

    if ( nodes == 1 ) then
      ! Serial execution
      do iSpin = 1, nSpin
        ! Loop over all of the orbitals.
        do io = 1, nuo
          ioa = iphorb(io)
          ia  = iaorb(io)

          do ipr = lastpr(ia-1) +1, lastpr(ia)
            ipra = iprimit(ipr)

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
            accum = 0.0_dp
            do jc = 1, numM(io)
              mInd = listMptr(io) + jc
              jo   = listM(mInd)
              ja   = iaorb(jo)
              joa  = iphorb(jo)

              accum_s = 0.0_dp
              accum_h = 0.0_dp
              do jpr = lastpr(ja-1) +1, lastpr(ja)
                mIndp = prim_idx(jpr)
                if ( mIndp == 0 ) cycle

                jpra    = iprimit(jpr)
                cCoef_j = cont_coef(ja, joa, jpra)

                accum_s = accum_s + cCoef_j * sMat(mIndp)
                accum_h = accum_h + cCoef_j * hMat(mIndp, iSpin)
              enddo
              accum = accum + accum_h * pMat(mInd, iSpin) &
                            - accum_s * eMat(mInd, iSpin)
            enddo
            call add_deriv( ia, ioa, ipra, 4.0_dp * accum )
          enddo
        enddo
      enddo

      call de_alloc( prim_idx, 'prim_idx', 'add_dEda')
      call timer('add_dEda', 2)
      return
    endif

#ifdef MPI
    nullify( buffer_p, buffer_e ) ! Buffer for send-receive.
    call re_alloc( buffer_p, 1, ORBC%maxmsize * nSpin, 'buffer_p', 'add_dEda' )
    call re_alloc( buffer_e, 1, ORBC%maxmsize * nSpin, 'buffer_e', 'add_dEda' )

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

          prim_idx(1:nPrim) = 0
          do jc = 1, numMp(iipr)
            mIndp = listMptrp(iipr) + jc
            jpr   = listMp(mIndp)
            prim_idx(jpr) = mIndp
          enddo

          accum = 0.0_dp
          do jc = 1, numM(iio)
            mInd= listMptr(iio) + jc
            jo  = listM(mInd)
            ja  = iaorb(jo)
            joa = iphorb(jo)

            accum_s = 0.0_dp
            accum_h = 0.0_dp
            do jpr = lastpr(ja-1) +1, lastpr(ja)
              mIndp = prim_idx(jpr)
              if ( mIndp == 0 ) cycle

              jpra    = iprimit(jpr)
              cCoef_j = cont_coef(ja, joa, jpra)

              accum_s = accum_s + cCoef_j * sMat(mIndp)
              accum_h = accum_h + cCoef_j * hMat(mIndp, iSpin)
            enddo
            accum = accum + accum_h * pMat(mInd, iSpin) &
                          - accum_s * eMat(mInd, iSpin)
          enddo
          call add_deriv( ia, ioa, ipra, 4.0_dp * accum )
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
        call MPI_RECV( ioL, 1, MPI_INTEGER, ORBC%src(iCom), 1, MPI_COMM_WORLD,&
                       Status, MPIerror )
        call MPI_RECV( buffer_p, ioL, MPI_double_precision, ORBC%src(iCom), 1,&
                       MPI_COMM_WORLD, Status, MPIerror )
        call MPI_RECV( buffer_e, ioL, MPI_double_precision, ORBC%src(iCom), 1,&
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

              prim_idx(1:nPrim) = 0
              do jc = 1, numMp(iipr)
                mIndp = listMptrp(iipr) + jc
                jpr   = listMp(mIndp)
                prim_idx(jpr) = mIndp
              enddo

              accum = 0.0_dp
              do jc = 1, extern_orb%num(iio)
                mInd= extern_orb%ptr(iio) + jc
                jo  = extern_orb%lst(mInd)
                ja  = iaorb(jo)
                joa = iphorb(jo)

                accum_s = 0.0_dp
                accum_h = 0.0_dp
                do jpr = lastpr(ja-1) +1, lastpr(ja)
                  mIndp = prim_idx(jpr)
                  if ( mIndp == 0 ) cycle

                  jpra    = iprimit(jpr)
                  cCoef_j = cont_coef(ja, joa, jpra)

                  accum_s = accum_s + cCoef_j * sMat(mIndp)
                  accum_h = accum_h + cCoef_j * hMat(mIndp, iSpin)
                enddo

                accum = accum + accum_h * buffer_p(ioL + jc) &
                              - accum_s * buffer_e(ioL + jc)
              enddo

              call add_deriv( ia, ioa, ipra, 4.0_dp * accum )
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

            buffer_p(ioL+1 : ioL+rowSize) = &
                  pMat(rowStart+1 : rowStart+rowSize, iSpin)
            buffer_e(ioL+1 : ioL+rowSize) = &
                  eMat(rowStart+1 : rowStart+rowSize, iSpin)
            ioL = ioL + rowSize
          enddo
        enddo
        ! We first send the buffer size, then the buffer itself.
        call MPI_SEND( ioL, 1, MPI_INTEGER, ORBC%dst(iCom), 1, MPI_COMM_WORLD,&
                       MPIerror )
        call MPI_SEND( buffer_p, ioL, MPI_double_precision, ORBC%dst(iCom), 1,&
                       MPI_COMM_WORLD, MPIerror )
        call MPI_SEND( buffer_e, ioL, MPI_double_precision, ORBC%dst(iCom), 1,&
                       MPI_COMM_WORLD, MPIerror )
      endif

      indStart = indStart + ORBC%npr(iCom)
    enddo

    call de_alloc( buffer_p, 'buffer_p', 'add_dEda' )
    call de_alloc( buffer_e, 'buffer_e', 'add_dEda' )
    call de_alloc( prim_idx, 'prim_idx', 'add_dEda')

    call timer('add_dEda', 2)
#endif
  end subroutine add_dEda

  subroutine reset_dEda(n_atoms, isa)
    ! This subroutine merely sets all dEda derivatives to zero.
    use atmfuncs      , only : noprims, nofis
    use contract_basis, only : set_deriv
    use precision     , only : dp

    implicit none
    integer, intent(in) :: n_atoms
    integer, intent(in) :: isa(*)

    integer :: is, iatom, iorb, iprim

    call timer('set_dEda', 1)
    do iatom = 1, n_atoms
      is = isa(iatom)

      do iorb = 1, nofis(is)
      do iprim = 1, noprims(is)
        call set_deriv(iatom, iorb, iprim, 0.0_dp)
      enddo
      enddo
    enddo
    call timer('set_dEda', 2)
  end subroutine reset_dEda


  ! Add a term to a preconditioning vector
  subroutine add_precond_linear( maxnM, numM, listMptr, listM, maxnMp, numMp, &
                                 listMptrp, listMp, lastpr, iaorb, iphorb,    &
                                 iprimit, nuo, nAtm, nSpin,  hMat, pMat, sMat,&
                                 eMat, prec_size, precond )
    ! This subroutine adds terms to a linear preconditioner/H0 used mainly in
    ! the LBFGS algorithm for coefficient minimization. In theory, a good
    ! approximation could be the second derivative d^2 E/da^2 keeping the
    ! density and energy density matrices constant (see the above routine):
    !
    !   d2E/(da_iq * da_jr)  = 4 < chi_q | H | chi_r > Pmat_ij -
    !                            < chi_q | chi_r > Emat_ij
    !                        = 4 * ( H_qr * P_ij - S_qr * E_ij )
    !
    ! However, keeping only the diagonal terms of the last part proved to be an
    ! incredibly better option, even more so because it is way easier to
    ! to calculate. Thus, we are only concerned with the following terms:
    !
    !                  H0_iqiq = - S_qq * Emat_ij
    !
    ! In all of the above, chi are the primitive basis functions, Pmat is the
    ! density matrix (Dscf) and Emat is the energy density matrix (Escf).
    ! Note that each node only calculates the terms involving its own local
    ! orbitals, and then we globalize results.
    !
    ! Input:
    !   maxnM              : First dimension of oMat, indicates the
    !                        maximum number of nonzero elements in oMat.
    !   numM(*)            : Number of non-zero elements in row of oMat.
    !   listMptr(*)        : Pointer to start of rows in oMat.
    !   listM(*)           : Column index of oMat.
    !   maxnMp             : First dimension of pMat, indicates the
    !                        maximum number of nonzero elements in pMat.
    !   numMp(*)           : Number of non-zero elements in row of pMat.
    !   listMptrp(*)       : Pointer to start of rows in pMat.
    !   listMp(*)          : Column index of pMat.
    !   lastpr(*)          : Index of the last primitive orbital
    !                        corresponding to a given atom.
    !   iaorb(*)           : Atom index corresponding to a given orbital.
    !   iphorb(*)          : Orbital index corresponding to a given
    !                        orbital within its atom.
    !   iprimit(*)         : Primitive index corresponding to a given
    !                        primitive orbital within its atom.
    !   nuo                : The number of contracted orbitals in unit cell.
    !   nAtm               : Number of atoms in supercell.
    !   nPrim              : Number of primitive orbitals in supercell.
    !   nSpin              : Number of spin components.
    !   hMat(maxnMp,nSpin) : Hamiltonian matrix (primitive).
    !   pMat(maxnM,nSpin)  : Density matrix (contracted).
    !   sMat(maxnMp,nSpin) : Overlap matrix (primitive).
    !   eMat(maxnM,nSpin)  : Energy density matrix (contracted).
    !   prec_size          : Size of the preconditioner H0 vector.
    !
    ! Output:
    !    precond(prec_size): The preconditioner H0 vector itself.
    use alloc         , only : re_alloc, de_alloc
    use contract_basis, only : cont_linear_idx
    use precision     , only : dp
    use parallel      , only : Nodes
#ifdef MPI
    use mpi_siesta    , only : MPI_SEND, MPI_RECV, MPI_STATUS_SIZE, &
                               MPI_COMM_WORLD, MPI_INTEGER, MPI_sum, &
                               MPI_double_precision, MPI_ALLREDUCE
    use parallel      , only : Node
    use parallelsubs  , only : GlobalToLocalPrim, GlobalToLocalOrb
#endif

    implicit none
    integer , intent(in)  :: maxnMp
    integer , intent(in)  :: maxnM
    integer , intent(in)  :: nSpin
    integer , intent(in)  :: nuo
    integer , intent(in)  :: nAtm
    integer , intent(in)  :: iaorb(*)
    integer , intent(in)  :: iphorb(*)
    integer , intent(in)  :: iprimit(*)
    integer , intent(in)  :: lastpr(0:nAtm)
    integer , intent(in)  :: numM(*)
    integer , intent(in)  :: listM(*)
    integer , intent(in)  :: listMptr(*)
    integer , intent(in)  :: numMp(*)
    integer , intent(in)  :: listMp(*)
    integer , intent(in)  :: listMptrp(*)
    real(dp), intent(in)  :: hMat(maxnMp,nSpin)
    real(dp), intent(in)  :: pMat(maxnM ,nSpin)
    real(dp), intent(in)  :: sMat(maxnMp)
    real(dp), intent(in)  :: eMat(maxnM ,nSpin)
    integer , intent(in)  :: prec_size
    real(dp), intent(out) :: precond(prec_size)

    integer  :: ia, io, ioa, ipr, ipra, iSpin,  &
                jc, jo, jpr, jpc, coef_idx, mInd, mIndp
#ifdef MPI
    integer           :: MPIerror, Status(MPI_STATUS_SIZE), iio , ii, iipr,   &
                         ioL, iCom, rowSize, rowStart, indStart, iRcv
    real(dp), pointer :: buffer_p(:), buffer_e(:)
#endif
    call timer('add_precond', 1)

    if ( nodes == 1 ) then
      coef_idx = 0
      ! Serial execution
      do iSpin = 1, nSpin
        ! Loop over all of the orbitals.
        do io = 1, nuo
          ioa = iphorb(io)
          ia  = iaorb(io)

          do ipr = lastpr(ia-1) +1, lastpr(ia)
            do jc = 1, numM(io)
              mInd = listMptr(io) + jc
              jo   = listM(mInd)

              if ( io /= jo ) cycle ! Must be same contracted orbital

              ! Same as before, but we must now check that the
              ! atom id for both the primitive and the orbital
              ! coincide.
              do jpc = 1, numMp(ipr)
                mIndp = listMptrp(ipr) + jpc
                jpr   = listMp(mIndp)

                ! We advance until we find the proper
                ! primitives we need.
                if ( jpr /= ipr ) cycle ! Must be same primitive

                coef_idx = coef_idx +1

                precond(coef_idx) = - eMat(mInd, iSpin) * sMat(mIndp)
                exit
              enddo
            enddo
          enddo
        enddo
      enddo

      call timer('add_precond', 2)
      return
    endif

#ifdef MPI
    nullify( buffer_e, buffer_p ) ! Buffer for send-receive.
    call re_alloc( buffer_p, 1, ORBC%maxmsize * nSpin, &
                   'buffer_p', 'add_precond' )
    call re_alloc( buffer_e, 1, ORBC%maxmsize * nSpin, &
                   'buffer_e', 'add_precond' )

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

          do jc = 1, numM(iio)
            mInd= listMptr(iio) + jc
            jo  = listM(mInd)

            if ( io /= jo ) cycle ! Must be same contracted orbital

            ! Here we cannot loop over lastpr(ja), since the matrices
            ! only contain certain (non-zero) combinations of primitives.
            do jpc = 1, numMp(iipr)
              mIndp = listMptrp(iipr) + jpc
              jpr   = listMp(mIndp)

              if ( jpr /= ipr ) cycle ! Must be same primitive

              coef_idx = cont_linear_idx(ia, ioa, ipra)

              precond(coef_idx) = - eMat(mInd, iSpin) * sMat(mIndp)
              exit
            enddo
            exit
          enddo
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
        call MPI_RECV( buffer_p, ioL, MPI_double_precision, ORBC%src(iCom), 1, &
                       MPI_COMM_WORLD, Status, MPIerror )
        call MPI_RECV( buffer_e, ioL, MPI_double_precision, ORBC%src(iCom), 1, &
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

              do jc = 1, extern_orb%num(iio)
                mInd= extern_orb%ptr(iio) + jc
                jo  = extern_orb%lst(mInd)

                if ( io /= jo ) cycle ! Must be same contracted orbital

                ! Here we cannot loop over lastpr(ja), since the matrices
                ! only contain certain combinations (non-zero) of primitives
                do jpc = 1, numMp(iipr)
                  mIndp = listMptrp(iipr) + jpc
                  jpr   = listMp(mIndp)

                  ! We advance until we find the proper
                  ! primitives we need.
                  if ( jpr /= ipr ) cycle ! Must be same primitive

                  coef_idx = cont_linear_idx(ia, ioa, ipra)


                  precond(coef_idx) = - buffer_e(ioL + jc) * sMat(mIndp)
                  exit
                enddo
                exit
              enddo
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

            buffer_p(ioL+1 : ioL+rowSize) = &
                  pMat(rowStart+1 : rowStart+rowSize, iSpin)
            buffer_e(ioL+1 : ioL+rowSize) = &
                  eMat(rowStart+1 : rowStart+rowSize, iSpin)
            ioL = ioL + rowSize
          enddo
        enddo
        ! We first send the buffer size, then the buffer itself.
        call MPI_SEND( ioL, 1, MPI_INTEGER, ORBC%dst(iCom), 1, MPI_COMM_WORLD, &
                       MPIerror )
        call MPI_SEND( buffer_p, ioL, MPI_double_precision, ORBC%dst(iCom), 1, &
                       MPI_COMM_WORLD, MPIerror )
        call MPI_SEND( buffer_e, ioL, MPI_double_precision, ORBC%dst(iCom), 1, &
                       MPI_COMM_WORLD, MPIerror )
      endif

      indStart = indStart + ORBC%npr(iCom)
    enddo
    call de_alloc( buffer_e , 'buffer_e' , 'add_precond' )
    call de_alloc( buffer_p , 'buffer_p' , 'add_precond' )

    call re_alloc( buffer_p, 1, prec_size, 'buffer_p2', 'add_precond' )
    buffer_p(:) = precond(:)
    call MPI_ALLREDUCE( buffer_p, precond, prec_size, MPI_double_precision, &
                        MPI_sum, MPI_COMM_WORLD, MPIerror )
    call de_alloc( buffer_p, 'buffer_p2', 'add_precond' )

    ! In the preconditioner should be the INVERSE of the hessian,
    ! so we take that into account here. Also, we turn values of zero
    ! to 1 to avoid calculation issues.
    do jc = 1, prec_size
      if ( abs(precond(jc)) < 1D-5 ) then
        precond(jc) = 1.0_dp
      else
        precond(jc) = 0.25_dp / precond(jc)
      endif
    enddo

    call timer('add_precond', 2)
#endif
  end subroutine add_precond_linear
end module m_contract_comm_orb

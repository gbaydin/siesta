!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module contract_dEda
  !! This module handles the communation for those situations where contracted
  !! orbital data is needed for the primitive space or coefficient calculations.
  !! Aside from trivial routines, this module does three things:
  !!  
  !!   * Sets up communication between nodes to pass required data from the
  !!     contracted orbital space (intended for Dscf and Escf matrices).
  !!   * Calculates the coefficient derivatives dEda.
  !!   * Calculates a preconditioner/initial H0 for the LBFGS algorithm that
  !!     minimises contraction coefficients.
  !
  ! This module loans heavily from contract communication, even though the
  ! purpose is entirely different.
  use contract_communicator, only : matrix_comm_t, external_data_t

  implicit none
  public :: setup_dEda_comm     ! Sets up communication arrays.
  public :: destroy_dEda_comm   ! Destroys communication arrays.
  public :: add_dEda            ! Adds energy derivative terms.
  public :: reset_dEda          ! Resets energy derivatives to 0.
  public :: add_precond_linear  ! Calculates preconditioner.

  private
  type(matrix_comm_t)   :: ORBC
    !! Contains communication data regarding contracted orbitals.
  type(external_data_t) :: extern_orb
    !! Contains indices for the received contracted orbital data.

contains

  subroutine destroy_dEda_comm()
    !! Destroys de communicator.
    use contract_communicator, only : destroy_communicator
    implicit none

    call destroy_communicator( ORBC, extern_orb )
  end subroutine destroy_dEda_comm

  subroutine setup_dEda_comm( nAtoms, nPrims, nOrbs, iaprim  , &
                              lasto,  numM  , listM, listMptr )
    ! This routine performs similarily to dscfcomm.
    !!   We first store which orbitals are needed by each node, and thus the
    !! number of orbitals needed in an information exchange between them.
    !!   Then node 0 sets up the communication via schecomm, and distributes
    !! the relevant information to all other nodes.
    !!
    !!   Afterwards, we set up the following information:
    !!
    !!     * The number of orbitals that we already have in this node.
    !!     * The number of orbitals sent/received by each communication.
    !!     * The indices of both of those.
    !!     * The number of elements within each matrix column belonging to
    !!       that orbital, and the total for each communication. The maximum
    !!       between all communications sets the buffer size. This basically
    !!       involves exchanging the information in numh and listhptr.
    !
    ! Input:
    !   nAtoms     : Total number of atoms in unit cell.
    !   nPrims     : Total number of primitives in unit cell.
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
    use contract_communicator, only : setup_communicator

    implicit none
    integer, intent(in) :: nAtoms
      !! Total number of atoms in unit cell.
    integer, intent(in) :: nPrims
      !! Total number of primitives in unit cell.
    integer, intent(in) :: nOrbs
      !! Total number of orbitals in unit cell.
    integer, intent(in) :: iaprim(nPrims)
      !! Atom index corresponding to a given primitive.
    integer, intent(in) :: lasto(0:nAtoms)
      !! Index of the last orbital corresponding to a given atom.
    integer, intent(in) :: numM(*)
      !! Number of non-zero elements in row of a contracted orbital matrix oMat.
    integer, intent(in) :: listM(*)
      !! Pointer to start of rows in oMat.
    integer, intent(in) :: listMptr(*)
      !! Column index of oMat.

    call timer('setup_dEda_comm', 1)
    call setup_communicator( nAtoms, nOrbs, nPrims, iaprim, lasto, numM, &
                             listM, listMptr, 2, ORBC, extern_orb )

    call timer('setup_dEda_comm', 2)
  end subroutine setup_dEda_comm

  subroutine add_dEda( maxnM, numM, listMptr, listM, maxnMp, numMp, listMptrp, &
                       listMp, lastpr, iaorb, iphorb, iprimit, nuo, nAtm,      &
                       nPrim, nSpin, hMat, pMat, sMat, eMat )
    !! Adds terms to the derivative of the energy with respect to
    !! contraction coefficients, according to the equation found in Ozaki, 2003:
    !!
    !!   dE/da_iq = 4 * sum_j ( < chi_q | H | phi_j > Pmat_ij -
    !!                          < chi_q | phi_j > Emat_ij )
    !!
    !! Where chi are the primitive basis and phi the contracted ones, Pmat is the
    !! density matrix (Dscf) and Emat is the energy density matrix (Escf). For
    !! the purposes of this calculation, we also expand the phi_j orbitals in
    !! terms of their basis orbitals chi_r:
    !!
    !!   phi_j = sum_r ( a_jr * chi_r )
    !!
    ! Input:
    !   maxnM             : First dimension of pMat/eMat, indicates the
    !                       maximum number of nonzero elements in pMat/eMat.
    !   numM(*)           : Number of non-zero elements in row of pMat/eMat.
    !   listMptr(*)       : Pointer to start of rows in pMat/eMat.
    !   listM(*)          : Column index of pMat/eMat.
    !   maxnMp            : First dimension of hMat/sMat, indicates the
    !                       maximum number of nonzero elements in hMat/sMat.
    !   numMp(*)          : Number of non-zero elements in row of hMat/sMat.
    !   listMptrp(*)      : Pointer to start of rows in hMat/sMat.
    !   listMp(*)         : Column index of hMat/sMat.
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
      !! First dimension of hMat/sMat, indicates the maximum number of
      !! nonzero elements in hMat/sMat.
    integer , intent(in) :: maxnM
      !! First dimension of pMat/eMat, indicates the maximum number of
      !! non-zero elements in pMat/eMat.
    integer , intent(in) :: nSpin
      !! Number of spin components.
    integer , intent(in) :: nuo
      !! The number of contracted orbitals in unit cell.
    integer , intent(in) :: nAtm
      !! Number of atoms in supercell.
    integer , intent(in) :: nPrim
      !! Number of primitive orbitals in supercell.
    integer , intent(in) :: iaorb(*)
      !! Orbital index corresponding to a given orbital within its atom.
    integer , intent(in) :: iphorb(*)
      !! Atom index corresponding to a given orbital.
    integer , intent(in) :: iprimit(*)
      !! Primitive index corresponding to a given primitive orbital within
      !! its atom.
    integer , intent(in) :: lastpr(0:nAtm)
      !! Index of the last primitive orbital corresponding to a given atom.
    integer , intent(in) :: numM(*)
      !! Number of non-zero elements in row of pMat/eMat.
    integer , intent(in) :: listM(*)
      !! Column index of pMat/eMat.
    integer , intent(in) :: listMptr(*)
      !! Pointer to start of rows in pMat/eMat.
    integer , intent(in) :: numMp(*)
      !! Number of non-zero elements in row of hMat/sMat.
    integer , intent(in) :: listMp(*)
      !! Column index of hMat/sMat.
    integer , intent(in) :: listMptrp(*)
      !! Pointer to start of rows in hMat/sMat.
    real(dp), intent(in) :: hMat(maxnMp,nSpin)
      !! Hamiltonian matrix (primitive).
    real(dp), intent(in) :: pMat(maxnM ,nSpin)
      !! Density matrix (contracted).
    real(dp), intent(in) :: sMat(maxnMp)
      !! Overlap matrix (primitive).
    real(dp), intent(in) :: eMat(maxnM ,nSpin)
      !! Energy density matrix (contracted).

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
      do ioL = 1, ORBC%self_funs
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
    indStart = ORBC%self_funs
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
          do ii = 1, ORBC%nfn(iCom)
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
        iRcv = iRcv + ORBC%nfn(iCom)
      else
        ! Here we just send the data needed by other processes.
        ioL = 0
        do iSpin = 1, nSpin
          do ii = 1, ORBC%nfn(iCom)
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

      indStart = indStart + ORBC%nfn(iCom)
    enddo

    call de_alloc( buffer_p, 'buffer_p', 'add_dEda' )
    call de_alloc( buffer_e, 'buffer_e', 'add_dEda' )
    call de_alloc( prim_idx, 'prim_idx', 'add_dEda')

    call timer('add_dEda', 2)
#endif
  end subroutine add_dEda

  subroutine reset_dEda( n_atoms, isa )
    !! This subroutine merely sets all dEda derivatives to zero.
    use atmfuncs      , only : noprims, nofis
    use contract_basis, only : set_deriv
    use precision     , only : dp

    implicit none
    integer, intent(in) :: n_atoms
      !! The number of atoms in the unit cell.
    integer, intent(in) :: isa(*)
      !! Species index for each atom.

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
    !! This subroutine adds terms to a linear preconditioner/H0 used mainly in
    !! the LBFGS algorithm for coefficient minimization. In theory, a good
    !! approximation could be the second derivative d^2 E/da^2 keeping the
    !! density and energy density matrices constant (see the above routine):
    !!
    !!   d2E/(da_iq * da_jr)  = 4 < chi_q | H | chi_r > Pmat_ij -
    !!                            < chi_q | chi_r > Emat_ij
    !!                        = 4 * ( H_qr * P_ij - S_qr * E_ij )
    !!
    !! However, keeping only the diagonal terms of the last part proved to be an
    !! incredibly better option, even more so because it is way easier to
    !! to calculate. Thus, we are only concerned with the following terms:
    !!
    !!                  H0_iqiq = - S_qq * Emat_ij
    !!
    !! In all of the above, chi are the primitive basis functions, Pmat is the
    !! density matrix (Dscf) and Emat is the energy density matrix (Escf).
    !! Note that each node only calculates the terms involving its own local
    !! orbitals, and then we globalize results.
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
      !! First dimension of hMat/sMat, indicates the maximum number of
      !! nonzero elements in hMat/sMat.
    integer , intent(in)  :: maxnM
      !! First dimension of pMat/eMat, indicates the maximum number of
      !! non-zero elements in pMat/eMat.
    integer , intent(in)  :: nSpin
      !! Number of spin components.
    integer , intent(in)  :: nuo
      !! The number of contracted orbitals in unit cell.
    integer , intent(in)  :: nAtm
      !! Number of atoms in supercell.
    integer , intent(in)  :: nPrim
      !! Number of primitive orbitals in supercell.
    integer , intent(in)  :: iaorb(*)
      !! Orbital index corresponding to a given orbital within its atom.
    integer , intent(in)  :: iphorb(*)
      !! Atom index corresponding to a given orbital.
    integer , intent(in)  :: iprimit(*)
      !! Primitive index corresponding to a given primitive orbital within
      !! its atom.
    integer , intent(in)  :: lastpr(0:nAtm)
      !! Index of the last primitive orbital corresponding to a given atom.
    integer , intent(in)  :: numM(*)
      !! Number of non-zero elements in row of pMat/eMat.
    integer , intent(in)  :: listM(*)
      !! Column index of pMat/eMat.
    integer , intent(in)  :: listMptr(*)
      !! Pointer to start of rows in pMat/eMat.
    integer , intent(in)  :: numMp(*)
      !! Number of non-zero elements in row of hMat/sMat.
    integer , intent(in)  :: listMp(*)
      !! Column index of hMat/sMat.
    integer , intent(in)  :: listMptrp(*)
      !! Pointer to start of rows in hMat/sMat.
    real(dp), intent(in)  :: hMat(maxnMp,nSpin)
      !! Hamiltonian matrix (primitive).
    real(dp), intent(in)  :: pMat(maxnM ,nSpin)
      !! Density matrix (contracted).
    real(dp), intent(in)  :: sMat(maxnMp)
      !! Overlap matrix (primitive).
    real(dp), intent(in)  :: eMat(maxnM ,nSpin)
      !! Energy density matrix (contracted).
    integer , intent(in)  :: prec_size
      !! Size (length) of the linear preconditioner.
    real(dp), intent(out) :: precond(prec_size)
      !! Preconditioner array (diagonal preconditioner).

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
      do ioL = 1, ORBC%self_funs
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
    indStart = ORBC%self_funs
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
          do ii = 1, ORBC%nfn(iCom)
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
        iRcv = iRcv + ORBC%nfn(iCom)
      else
        ! Here we just send the data needed by other processes.
        ioL = 0
        do iSpin = 1, nSpin
          do ii = 1, ORBC%nfn(iCom)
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

      indStart = indStart + ORBC%nfn(iCom)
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

end module contract_dEda

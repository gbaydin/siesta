!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module contract_matrix_m
  ! This module is mainly adapted from meshdscf. The idea here is to
  ! set up communication for matrix size reduction from the primitive
  ! space to the contracted basis space.
  use contract_communicator, only : matrix_comm_t, external_data_t
  implicit none

  public :: setup_contract_matrix   ! Sets up primitive communication.
  public :: destroy_contract_matrix ! Resets and deallocates arrays.
  public :: contract_matrix         ! Contracts a matrix from the
                                    ! primitive to the contracted space.
  private
  ! These are public since they are used by contract_hsparse.
  type(matrix_comm_t)  , public :: PRC
  type(external_data_t), public :: extern_pr

contains
  subroutine destroy_contract_matrix()
    use contract_communicator, only : destroy_communicator
    implicit none

    call destroy_communicator( PRC, extern_pr )
  end subroutine destroy_contract_matrix

  subroutine setup_contract_matrix( nAtoms, nPrims, nOrbs , iaorb     , &
                                    lastpr, numMp , listMp, listMptrp )
    ! Contract a primitive-based matrix into an orbital-based matrix.
    ! Adapted from dscfcomm.
    !
    ! Input:
    !   nAtoms      : Total number of atoms in unit cell.
    !   nPrims      : Total number of primitives in unit cell.
    !   nOrbs       : Total number of orbitals in unit cell.
    !   iaorb(*)    : Atom index corresponding to a given orbital.
    !   lastpr(*)   : Index of the last primitive orbital corresponding
    !                 to a given atom.
    !   numMp(*)    : Number of non-zero elements in row of a
    !                 primitive-based matrix pMat.
    !   listMptrp(*): Pointer to start of rows in pMat.
    !   listMp(*)   : Column index of pMat.
    !
    ! Output:
    !   All outputs are within this module. This routine basically sets all of
    !   the attributes of PRC (containing all of the node-communication related
    !   data) and extern_pr (containing all of the data needed from other nodes).
    use contract_communicator, only : setup_communicator

    implicit none
    integer, intent(in) :: nAtoms
    integer, intent(in) :: nPrims
    integer, intent(in) :: nOrbs
    integer, intent(in) :: iaorb(nOrbs)
    integer, intent(in) :: lastpr(0:nAtoms)
    integer, intent(in) :: numMp(*)
    integer, intent(in) :: listMp(*)
    integer, intent(in) :: listMptrp(*)

    call timer('setup_contract_matrix', 1)
    call setup_communicator( nAtoms, nPrims, nOrbs, iaorb, lastpr, numMp, &
                             listMp, listMptrp, 1, PRC, extern_pr )
    call timer('setup_contract_matrix', 2)

  end subroutine setup_contract_matrix

  subroutine contract_matrix( maxnM,  numM,  listMptr,  listM,      &
                              maxnMp, numMp, listMptrp, listMp,     &
                              lasto, iaorb, iphorb, lastpr, iaprim, &
                              iprimit, nua, nAtm, nPrim, nSpin,     &
                              pMat, oMat, addToMat )
    ! Contract a primitive-based matrix into an orbital-based matrix.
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
    !   lasto(*)          : Index of the last orbital corresponding to
    !                       a given atom.
    !   iaorb(*)          : Atom index corresponding to a given orbital.
    !   iphorb(*)         : Orbital index corresponding to a given
    !                       orbital within its atom.
    !   iaprim(*)         : Atom index corresponding to a given
    !                       primitive orbital.
    !   iprimit(*)        : Primitive index corresponding to a given
    !                       primitive orbital within its atom.
    !   nSpin             : Number of spin components.
    !   pMat(maxnMp,nSpin): Matrix in the primitive-basis space.
    !   addToMat          : Add components to an existing orbital-basis
    !                       matrix instead of just converting from
    !                       primitive-based to orbital-based.
    ! Output:
    !   oMat(maxnM,nSpin) : Matrix in the orbital-basis space.
    use alloc         , only : re_alloc, de_alloc
    use contract_basis, only : cont_coef
    use parallel      , only : Nodes
    use precision     , only : dp
#ifdef MPI
    use mpi_siesta    , only : MPI_SEND, MPI_RECV, MPI_STATUS_SIZE, &
                               MPI_COMM_WORLD, MPI_INTEGER, &
                               MPI_double_precision
    use parallel      , only : Node
    use parallelsubs  , only : GlobalToLocalPrim, GlobalToLocalOrb
#endif

    implicit none
    integer , intent(in)    :: maxnMp
    integer , intent(in)    :: maxnM
    integer , intent(in)    :: nSpin
    integer , intent(in)    :: nua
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
    integer , pointer :: prim_idx(:)
#ifdef MPI
    integer           :: MPIerror, Status(MPI_STATUS_SIZE), iio , ii, iipr, &
                         iprL, iCom, rowSize, rowStart, iRcv, indStart, bufSize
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

    if ( nodes == 1 ) then
      ! Serial execution
      do iSpin = 1, nSpin
        ! Loop over all of the orbitals.
        do ia = 1, nua
          do io = lasto(ia-1) +1, lasto(ia)
            ioa = iphorb(io)

            do ipr = lastpr(ia-1) +1, lastpr(ia)
              ipra    = iprimit(ipr)
              cCoef_i = cont_coef(ia, ioa, ipra)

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
    call re_alloc( buffer, 1, PRC%maxmsize * nSpin, 'buffer', &
                   'contract_matrix' )

    do iSpin = 1, nSpin
      do iprL = 1, PRC%self_funs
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
              accum = accum + cCoef_j * cCoef_i * pMat(mIndp, iSpin)
            enddo

            oMat( mInd, iSpin ) = oMat( mInd, iSpin ) + accum
          enddo
        enddo
      enddo
    enddo

    ! Send/receive the data from/to other processes.
    indStart = PRC%self_funs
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
          do ii = 1, PRC%nfn(iCom)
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

        iRcv = iRcv + PRC%nfn(iCom)
      else
        ! Here we just send the data needed by other processes.
        iprL = 0
        do iSpin = 1, nSpin
          do ii = 1, PRC%nfn(iCom)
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

      indStart = indStart + PRC%nfn(iCom)
    enddo
    call de_alloc( buffer  , 'buffer'  , 'contract_matrix' )
    call de_alloc( prim_idx, 'prim_idx', 'contract_matrix')
    call timer('contract_matrix', 2)
#endif
  end subroutine contract_matrix

end module contract_matrix_m

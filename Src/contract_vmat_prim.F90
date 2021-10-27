!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module vmat_primit_m
  !! This module contains adaptations from vmat and vmatsp for usage in the
  !! primitive space. Both are called from dhscf_prim as part of the regular
  !! grid operations, adding grid density dependent terms to the full
  !! Hamiltonian (in this case, in the primitive space).
  !! Although DirectPhi calculations are possible (i.e. recalculating phi
  !! on the grid at each step) it is not recommended due to performance issues.
  implicit none

  private
  public :: vmat_primit
  public :: vmatsp_primit

contains

  subroutine vmat_primit( no, np, dvol, spin, Vmesh, nvmax, numVs, listVsptr, &
                          listVs, Vmat, nuo, nuotot, iaprim, iprimit, isa )
    !! Adds grid contributions to the Hamiltonian. Normal case.
    ! Input:
    !   no               : Number of primitive basis orbitals (local).
    !   nuo              : Number of primitive basis orbitals in unit cell.
    !   nuotot           : Number of primitive basis orbitals in supercell.
    !   np               : Number of columns in C (local).
    !   dvol             : Volume per mesh point.
    !   spin             : Spin configuration information.
    !   Vmesh(np,nspin)  : Value of the potential at the mesh points.
    !   nvmax            : First dimension of listV and Vs, and maximum
    !                      number of nonzero elements in any row of Vs.
    !   numVs(nuo)       : Number of non-zero elements in a row of Vs.
    !   listVsptr(nuo)   : Pointer to the start of rows in listVs.
    !   listVs(nvmax)    : List of non-zero elements of Vs.
    !   iaprim(*)        : Pointer to atom to which orbital belongs.
    !   iprimit(*)       : Orbital index within each atom.
    !   isa(*)           : Species index of all atoms.
    !
    ! Input/Output:
    !   Vmat(nvmax,nspin): Value of nonzero elements in each row of Vs in
    !                      which the potential matrix elements are summed up.
    !                      In truth, this matrix is the hamiltonian itself.
    use alloc        , only: re_alloc, de_alloc
    use atomlist     , only: indxupr
    use atmfuncs     , only: rcut, all_phi
    use atm_types    , only: nsmax=>nspecies
    use listsc_module, only: LISTSC_PR
    use mesh         , only: dxa, nsp, xdop, xdsp
    use meshdscf_prim, only: matrixMtoO_pr, needdscfl, listdl, numdl, &
                             nrowsdscfl, listdlptr
    use meshphi      , only: directphi, endphtpr, lstphtpr, listp2pr, prim
    use parallel     , only: Nodes, Node
    use parallelsubs , only: GlobalToLocalPrim
    use precision    , only: dp, grid_p
    use t_spin       , only: tSpin
#ifdef MPI
    use mpi_siesta
#endif
#ifdef _OPENMP
    use omp_lib
#endif

    implicit none
    integer     , intent(in)    :: no
      !! Number of primitive basis orbitals (local).
    integer     , intent(in)    :: np
      !! Number of columns in C (local).
    integer     , intent(in)    :: nvmax
      !! First dimension of listV and Vs, and maximum number of nonzero
      !! elements in any row of Vs.
    integer     , intent(in)    :: nuo
      !! Number of primitive basis orbitals in unit cell.
    integer     , intent(in)    :: nuotot
      !! Number of primitive basis orbitals in supercell.
    integer     , intent(in)    :: iaprim(*)
      !! Pointer to atom to which orbital belongs.
    type(tSpin) , intent(in)    :: spin
      !! Spin configuration information.
    integer     , intent(in)    :: iprimit(*)
      !! Orbital index within each atom.
    integer     , intent(in)    :: isa(*)
      !! Species index of all atoms.
    integer     , intent(in)    :: numVs(nuo)
      !! Number of non-zero elements in a row of Vs.
    integer     , intent(in)    :: listVsptr(nuo)
      !! Pointer to the start of rows in listVs.
    integer     , intent(in)    :: listVs(nvmax)
      !! List of non-zero elements of Vs.
    real(grid_p), intent(in)    :: Vmesh(nsp,np,spin%Grid)
      !! Value of the potential at the mesh points.
    real(dp)    , intent(in)    :: dvol
      !! Volume per mesh point.
    real(dp)    , intent(inout), target :: Vmat(nvmax,spin%H)
      !! Value of nonzero elements in each row of Vs in which the potential
      !! matrix elements are summed up. i.e. the Hamiltonian.

    integer, parameter :: minloc = 1000
      !! Minimum buffer size.
    integer, parameter :: maxoa  = 100
      !! Maximum number of orbitals per atom.

    integer  :: i, ia, ic, ii, ijl, il, imp, ind, iop, ip, iphi, io, is, isp,&
                ispin, iu, iul, j, jc, jl, last, lasta, lastop, maxloc,      &
                maxloc2, nc, nlocal, nphiloc, nvmaxl, triang, NTH, TID
    logical  :: ParallelLocal
    real(dp) :: Vij, r2sp, dxsp(3), VClocal(nsp)

    integer, pointer  :: ilc(:), ilocal(:), iorb(:)
    real(dp), pointer :: r2cut(:), phia(:,:)   , DscfL(:,:) , t_DscfL(:,:,:), &
                         Vss(:,:), t_Vss(:,:,:), Vlocal(:,:), Clocal(:,:)
#ifdef _TRACE_
    integer :: MPIerror
#endif

#ifdef DEBUG
    call write_debug( '    PRE vmat' )
#endif

#ifdef _TRACE_
    call MPI_Barrier( MPI_Comm_World, MPIerror )
    call MPItrace_event( 1000, 4 )
#endif

    ! Start time counter
    call timer('vmat_prim',1)

    ! Find atomic cutoff radii
    nullify(r2cut)
    call re_alloc( r2cut, 1, nsmax, 'r2cut', 'vmat' )
    r2cut = 0.0_dp
    do i = 1,nuotot
      ia = iaprim(i)
      is = isa(ia)
      io = iprimit(i)
      r2cut(is) = max( r2cut(is), rcut(is,io)**2 )
    enddo

    ! Set algorithm logical
    ParallelLocal = (Nodes > 1)

    ! Find value of maxloc
    maxloc2 = maxval(endphtpr(1:np)-endphtpr(0:np-1))
    maxloc  = maxloc2 + minloc
    maxloc  = min( maxloc, no )
    triang  = (maxloc+1)*(maxloc+2)/2
    if ( ParallelLocal ) then
      if ( nrowsDscfL > 0 ) then
        nvmaxl = listdlptr(nrowsDscfL) + numdl(nrowsDscfL)
      else
        nvmaxl = 1
      endif
    endif

    ! Allocate local memory
!$OMP parallel default(shared), &
!$OMP&shared(NTH,t_DscfL,t_Vss,spin), &
!$OMP&private(TID,last), &
!$OMP&private(ip,nc,nlocal,ic,imp,i,il,iu,iul,ii,ind,j,ijl,ispin), &
!$OMP&private(lasta,lastop,ia,is,iop,isp,dxsp,r2sp,nphiloc,iphi,jc,jl), &
!$OMP&private(Vij,VClocal,DscfL,Vss,ilocal,ilc,iorb,Vlocal,Clocal,phia)

!$OMP single
#ifdef _OPENMP
    NTH = omp_get_num_threads( )
#else
    NTH = 1
#endif
!$OMP end single ! implicit barrier, IMPORTANT

#ifdef _OPENMP
    TID = omp_get_thread_num( ) + 1
#else
    TID = 1
#endif

    nullify(Clocal,phia,ilocal,ilc,iorb,Vlocal)
!$OMP critical
    ! Perhaps the critical section is not needed,
    ! however it "tells" the OS to allocate per
    ! thread, possibly waiting for each thread to
    ! place the memory in the best position.
    allocate( Clocal(nsp,maxloc2) )
    allocate( ilocal(no) , ilc(maxloc2) , iorb(maxloc) )
    allocate( Vlocal(triang,spin%Grid) )
    if ( DirectPhi ) allocate( phia(maxoa,nsp) )
!$OMP end critical

!$OMP single
    if ( ParallelLocal ) then
      nullify( t_DscfL )
      call re_alloc( t_DscfL, 1, nvmaxl, 1, spin%H, 1, NTH, &
                     'DscfL',  'vmat' )
    else
      if ( NTH > 1 ) then
        nullify( t_Vss )
        call re_alloc( t_Vss, 1, nvmax, 1, spin%H, 2, NTH, &
                       'Vss',  'vmat' )
      endif
    endif
!$OMP end single ! implicit barrier

    if ( ParallelLocal ) then
      DscfL => t_DscfL(1:nvmaxl,:,TID)
      DscfL(1:nvmaxl,:) = 0._dp
    else
      if ( NTH > 1 ) then
        if ( TID == 1 ) then
          Vss => Vmat
        else
          Vss => t_Vss(1:nvmax,:,TID)
          Vss(1:nvmax,:) = 0._dp
        endif
      else
        Vss => Vmat
      endif
    endif

    ! Full initializations done only once
    ilocal(1:no)       = 0
    iorb(1:maxloc)     = 0
    Vlocal(1:triang,:) = 0._dp
    last = 0

    ! Loop over grid points
!$OMP do
    do ip = 1, np
      ! Find number of nonzero orbitals at this point
      nc = endphtpr(ip) - endphtpr(ip-1)

      ! Find new required size of Vlocal
      nlocal = last
      do ic = 1, nc
        imp = endphtpr(ip-1) + ic
        i   = lstphtpr(imp)
        if ( ilocal(i) == 0 ) nlocal = nlocal + 1
      enddo

      ! If overflooded, add Vlocal to Vs and reinitialize it
      if ( (nlocal > maxloc) .and. (last > 0) ) then
        if ( ParallelLocal ) then
          do il = 1, last
            i   = iorb(il)
            iu  = indxupr(i)
            iul = NeedDscfL(iu)
            if ( i == iu ) then
              do ii = 1, numdl(iul)
                ind = listdlptr(iul) + ii
                j   = listdl(ind)
                ijl = idx_ijl(il,ilocal(j))
                do ispin = 1, spin%Grid
                  DscfL(ind,ispin) = DscfL(ind,ispin) + Vlocal(ijl,ispin) * dVol
                enddo
                if ( spin%SO ) then
                  DscfL(ind,7:8) = DscfL(ind,7:8) + Vlocal(ijl,3:4) * dVol
                endif
              enddo
            else
              do ii = 1, numdl(iul)
                ind = listdlptr(iul) + ii
                j   = LISTSC_PR( i, iu, listdl(ind) )
                ijl = idx_ijl(il,ilocal(j))
                do ispin = 1, spin%Grid
                  DscfL(ind,ispin) = DscfL(ind,ispin) + Vlocal(ijl,ispin) * dVol
                enddo
                if ( spin%SO ) then
                  DscfL(ind,7:8) = DscfL(ind,7:8) + Vlocal(ijl,3:4) * dVol
                endif
              enddo
            endif
          enddo
        else
          do il = 1, last
            i  = iorb(il)
            iu = indxupr(i)
            call GlobalToLocalPrim( iu, Node, Nodes, iul )
            if ( i == iu ) then
              do ii = 1, numVs(iul)
                ind = listVsptr(iul) + ii
                j   = listVs(ind)
                ijl = idx_ijl(il,ilocal(j))
                do ispin = 1, spin%Grid
                  Vss(ind,ispin) = Vss(ind,ispin) + Vlocal(ijl,ispin) * dVol
                enddo
                if ( spin%SO ) then
                  Vss(ind,7:8) = Vss(ind,7:8) + Vlocal(ijl,3:4) * dVol
                endif
              enddo
            else
              do ii = 1, numVs(iul)
                ind = listVsptr(iul) + ii
                j   = LISTSC_PR( i, iu, listVs(ind) )
                ijl = idx_ijl(il,ilocal(j))
                do ispin = 1, spin%Grid
                  Vss(ind,ispin) = Vss(ind,ispin) + Vlocal(ijl,ispin) * dVol
                enddo
                if ( spin%SO ) then
                  Vss(ind,7:8) = Vss(ind,7:8) + Vlocal(ijl,3:4) * dVol
                endif
              enddo
            endif
          enddo
        endif
        ! Reset local arrays
        do i = 1, last
          ilocal(iorb(i)) = 0
        enddo
        iorb(1:last) = 0
        ijl = (last+1)*(last+2)/2
        do ispin = 1, spin%Grid
          do i = 1, ijl
            Vlocal(i,ispin) = 0._dp
          enddo
        enddo
        last = 0
      endif

      ! Look for required orbitals not yet in Vlocal
      if ( nlocal > last ) then
        do ic = 1,nc
          imp = endphtpr(ip-1) + ic
          i   = lstphtpr(imp)
          if ( ilocal(i) /= 0 ) cycle

          last = last + 1
          ilocal(i) = last
          iorb(last) = i
        enddo
      endif

      ! Check algorithm
      if ( DirectPhi ) then
        lasta = 0
        lastop = 0
        do ic = 1 , nc
          imp = endphtpr(ip-1) + ic
          i   = lstphtpr(imp)
          il  = ilocal(i)
          ia  = iaprim(i)
          iop = listp2pr(imp)
          ilc(ic) = il

          ! Generate or retrieve phi values
          if ( ia /= lasta .or. iop /= lastop ) then
            lasta  = ia
            lastop = iop
            is = isa(ia)
            do isp = 1,nsp
              dxsp(:) = xdsp(:,isp) + xdop(:,iop) - dxa(:,ia)
              r2sp = sum(dxsp**2)
              if ( r2sp < r2cut(is) ) then
!$OMP critical
                call all_phi( is, +1, dxsp, maxoa, nphiloc, phia(:,isp) )
!$OMP end critical
              else
                phia(:,isp) = 0.0_dp
              endif
            enddo
          endif
          iphi = iprimit(i)
          Clocal(:,ic) = phia(iphi,:)

          do ispin = 1 , spin%Grid
            ! Create VClocal for the first orbital of mesh point
            Vij = 0._dp
            do isp = 1, nsp
              VClocal(isp) = Vmesh(isp,ip,ispin) * Clocal(isp,ic)
              ! This is the jc == ic value
              Vij = Vij + VClocal(isp) * Clocal(isp,ic)
            enddo

            ! ic == jc, hence we simply do
            ijl = idx_ijl(il,ilc(ic))
            Vlocal(ijl,ispin) = Vlocal(ijl,ispin) + Vij

            ! Loop on second orbital of mesh point
            do jc = 1 , ic - 1
              jl = ilc(jc)

              ! Calculate ic * jc
              Vij = 0._dp
              do isp = 1,nsp
                Vij = Vij + VClocal(isp) * Clocal(isp,jc)
              enddo

              ijl = idx_ijl(il,jl)
              if ( il == jl ) then
                Vlocal(ijl,ispin) = Vlocal(ijl,ispin) + Vij * 2._dp
              else
                Vlocal(ijl,ispin) = Vlocal(ijl,ispin) + Vij
              endif
            enddo
          enddo
        enddo
      else
        do ic = 1 , nc
          imp = endphtpr(ip-1) + ic
          il  = ilocal(lstphtpr(imp))
          ilc(ic) = il
          Clocal(:,ic) = prim(:,imp)

          do ispin = 1 , spin%Grid
            ! Create VClocal for the first orbital of mesh point
            Vij = 0._dp

            do isp = 1, nsp
              VClocal(isp) = Vmesh(isp,ip,ispin) * Clocal(isp,ic)
              ! This is the jc == ic value
              Vij = Vij + VClocal(isp) * Clocal(isp,ic)
            enddo

            ! ic == jc, hence we simply do
            ijl = idx_ijl(il,ilc(ic))
            Vlocal(ijl,ispin) = Vlocal(ijl,ispin) + Vij

            ! Loop on second orbital of mesh point
            do jc = 1 , ic - 1
              jl = ilc(jc)

              ! Calculate ic * jc
              Vij = 0._dp
              do isp = 1 , nsp
                Vij = Vij + VClocal(isp) * Clocal(isp,jc)
              enddo

              ijl = idx_ijl(il,jl)
              if ( il == jl ) then
                Vlocal(ijl,ispin) = Vlocal(ijl,ispin) + Vij * 2._dp
              else
                Vlocal(ijl,ispin) = Vlocal(ijl,ispin) + Vij
              endif
            enddo
          enddo
        enddo
      endif
    enddo
!$OMP enddo nowait

!$OMP barrier

    ! Note that this is already performed in parallel!
    ! Add final Vlocal to Vs
    if ( ParallelLocal .and. last > 0 ) then
      do il = 1 , last
        i   = iorb(il)
        iu  = indxupr(i)
        iul = NeedDscfL(iu)
        if ( i == iu ) then
          do ii = 1, numdl(iul)
            ind = listdlptr(iul) + ii
            j   = listdl(ind)
            ijl = idx_ijl(il,ilocal(j))
            do ispin = 1, spin%Grid
              DscfL(ind,ispin) = DscfL(ind,ispin) + Vlocal(ijl,ispin) * dVol
            enddo
            if ( spin%SO ) then
              DscfL(ind,7:8) = DscfL(ind,7:8) + Vlocal(ijl,3:4) * dVol
            endif
          enddo
        else
          do ii = 1, numdl(iul)
            ind = listdlptr(iul) + ii
            j   = LISTSC_PR( i, iu, listdl(ind) )
            ijl = idx_ijl(il,ilocal(j))
            do ispin = 1, spin%Grid
              DscfL(ind,ispin) = DscfL(ind,ispin) + Vlocal(ijl,ispin) * dVol
            enddo
            if ( spin%SO ) then
              DscfL(ind,7:8) = DscfL(ind,7:8) + Vlocal(ijl,3:4) * dVol
            endif
          enddo
        endif
      enddo
    else if ( last > 0 ) then
      do il = 1 , last
        i  = iorb(il)
        iu = indxupr(i)
        if ( i == iu ) then
          do ii = 1, numVs(iu)
            ind = listVsptr(iu)+ii
            j   = listVs(ind)
            ijl = idx_ijl(il,ilocal(j))
            do ispin = 1, spin%Grid
              Vss(ind,ispin) = Vss(ind,ispin) + Vlocal(ijl,ispin) * dVol
            enddo
            if ( spin%SO ) then
              Vss(ind,7:8) = Vss(ind,7:8) + Vlocal(ijl,3:4) * dVol
            endif
          enddo
        else
          do ii = 1, numVs(iu)
            ind = listVsptr(iu)+ii
            j   = LISTSC_PR( i, iu, listVs(ind) )
            ijl = idx_ijl(il,ilocal(j))
            do ispin = 1, spin%Grid
              Vss(ind,ispin) = Vss(ind,ispin) + Vlocal(ijl,ispin) * dVol
            enddo
            if ( spin%SO ) then
              Vss(ind,7:8) = Vss(ind,7:8) + Vlocal(ijl,3:4) * dVol
            endif
          enddo
        endif
      enddo
    endif
!$OMP barrier

    if ( ParallelLocal .and. NTH > 1 ) then
      do ispin = 1 , spin%H
!$OMP do
        do ind = 1, nvmaxl
          do ii = 2, NTH
            t_DscfL(ind,ispin,1) = t_DscfL(ind,ispin,1) + &
                                   t_DscfL(ind,ispin,ii)
          enddo
        enddo
!$OMP enddo nowait
      enddo
!$OMP barrier
    else if ( NTH > 1 ) then
      do ispin = 1 , spin%H
!$OMP do
        do ind = 1, nvmax
          do ii = 2, NTH
            Vmat(ind,ispin) = Vmat(ind,ispin) + t_Vss(ind,ispin,ii)
          enddo
        enddo
!$OMP enddo nowait
      enddo
!$OMP barrier
    endif

    ! Free memory
    deallocate(Clocal,ilocal,ilc,iorb,Vlocal)
    if ( DirectPhi ) deallocate( phia )

!$OMP master
    if ( ParallelLocal ) then
      ! Redistribute Hamiltonian from mesh to orbital based distribution
      DscfL => t_DscfL(1:nvmaxl,1:spin%H,1)
      call matrixMtoO_pr( nvmaxl, nvmax, numVs, listVsptr, nuo, &
                          spin%H, DscfL, Vmat )
      call de_alloc( t_DscfL, 'DscfL', 'vmat' )
    else if ( NTH > 1 ) then
      call de_alloc( t_Vss, 'Vss', 'vmat' )
    endif
!$OMP end master

!$OMP end parallel

    call de_alloc( r2cut, 'r2cut', 'vmat' )

#ifdef _TRACE_
    call MPI_Barrier( MPI_Comm_World, MPIerror )
    call MPItrace_event( 1000, 0 )
#endif

    call timer('vmat_prim',2)

#ifdef DEBUG
    call write_debug( '    POS vmat' )
#endif

  end subroutine vmat_primit

  subroutine vmatsp_primit( no, nml, nmpl, dvol, nspin, Vmesh, nvmax, numVs, &
                            listVsptr, listVs, Vmat, nuo, nuotot, iaprim,    &
                            iprimit, isa, q )
    !! Adds grid contributions to the Hamiltonian. Spiral case. 
    !!
    ! Input:
    !   no               : Number of primitive basis orbitals (local).
    !   nml              : Local number of mesh divisions.
    !   nmpl             : Number of mesh points locally.
    !   nuo              : Number of primitive basis orbitals in unit cell.
    !   nuotot           : Number of primitive basis orbitals in supercell.
    !   np               : Number of columns in C (local).
    !   dvol             : Volume per mesh point.
    !   spin             : Spin configuration information.
    !   Vmesh(np,nspin)  : Value of the potential at the mesh points.
    !   nvmax            : First dimension of listV and Vs, and maximum
    !                      number of nonzero elements in any row of Vs.
    !   numVs(nuo)       : Number of non-zero elements in a row of Vs.
    !   listVsptr(nuo)   : Pointer to the start of rows in listVs.
    !   listVs(nvmax)    : List of non-zero elements of Vs.
    !   iaprim(*)        : Pointer to atom to which orbital belongs.
    !   iprimit(*)       : Orbital index within each atom.
    !   isa(*)           : Species index of all atoms.
    !   q(3)             : Pitch wave vector for the spiral configuration.
    !
    ! Input/Output:
    !   Vmat(nvmax,nspin): Value of nonzero elements in each row of Vs in
    !                      which the potential matrix elements are summed up.
    !                      In truth, this matrix is the hamiltonian itself.
    use alloc        , only : re_alloc, de_alloc
    use atomlist     , only : indxupr
    use atmfuncs     , only : rcut, all_phi
    use atm_types    , only : nsmax=>nspecies
    use listsc_module, only : LISTSC_PR
    use mesh         , only : dxa, nsp, xdop, xdsp, cmesh, meshLim
    use meshdscf_prim, only : matrixMtoO_pr, needdscfl, listdl, numdl, &
                              nrowsdscfl, listdlptr
    use meshphi      , only : directphi, endphtpr, lstphtpr, listp2pr, prim
    use parallel     , only : Nodes
    use precision    , only : dp, grid_p

    implicit none
    integer     , intent(in)    :: no
      !! Number of primitive basis orbitals (local).
    integer     , intent(in)    :: nml(3)
      !! Local number of mesh divisions.
    integer     , intent(in)    :: nmpl
      !! Number of columns in C (local).
    integer     , intent(in)    :: nvmax
      !! First dimension of listV and Vs, and maximum number of nonzero
      !! elements in any row of Vs.
    integer     , intent(in)    :: nuo
      !! Number of primitive basis orbitals in unit cell.
    integer     , intent(in)    :: nuotot
      !! Number of primitive basis orbitals in supercell.
    integer     , intent(in)    :: iaprim(*)
      !! Pointer to atom to which orbital belongs.
    integer     , intent(in)    :: iprimit(*)
      !! Orbital index within each atom.
    integer     , intent(in)    :: isa(*)
      !! Species index of all atoms.
    integer     , intent(in)    :: nspin
      !! Number of spin components.
    integer     , intent(in)    :: numVs(nuo)
      !! Number of non-zero elements in a row of Vs.
    integer     , intent(in)    :: listVsptr(nuo)
      !! Pointer to the start of rows in listVs.
    integer     , intent(in)    :: listVs(nvmax)
      !! List of non-zero elements of Vs.
    real(grid_p), intent(in)    :: Vmesh(nsp,nmpl,nspin)
      !! Value of the potential at the mesh points.
    real(dp)    , intent(in)    :: dvol
      !! Volume per mesh point.
    real(dp)    , intent(in)    :: q(3)
      !! Pitch wave vector for the spiral configuration.
    real(dp)    , intent(inout), target :: Vmat(nvmax,nspin)
      !! Value of nonzero elements in each row of Vs in which the potential
      !! matrix elements are summed up. i.e. the Hamiltonian.

    ! Internal variables and arrays
    integer, parameter :: minloc = 1000
      !! Minimum buffer size for the local copy of Dscf.
    integer, parameter :: maxoa  = 100
      !! Maximum number of orbitals per atom.
    integer, parameter :: nsd = 2
      !! spin-box size.
    integer  :: i, ia, ic, ii, ijl, il, imp, ind, iop, ip, iphi, io, is, isp, &
                ispin, iu, iul, ix, j, jc, jl, triang, last, lasta, lastop,   &
                maxloc, maxloc2, nc, nlocal, nphiloc, nvmaxl, iii(3)
    logical  :: ParallelLocal
    real(dp) :: Vij(4), dxsp(3), r2cut(nsmax), r2sp, xr(3), Rdi, qRdi, cqRdi, &
                sqRdi

    integer , pointer :: ilc(:), ilocal(:), iorb(:)
    real(dp), pointer :: phia(:,:), VClocal(:,:), Clocal(:,:), Vlocal(:,:), &
                         VlocalSp(:,:,:), DscfL(:,:)

    ! Start time counter
    call timer('vmatsp_primit',1)

    ! Find atomic cutoff radiae
    r2cut(:) = 0.0_dp
    do i = 1, nuotot
      ia = iaprim(i)
      is = isa(ia)
      io = iprimit(i)
      r2cut(is) = max( r2cut(is), rcut(is,io)**2 )
    enddo

    ! Set algorithm logical
    ParallelLocal = (Nodes > 1)

    ! Find value of maxloc
    maxloc2 = maxval(endphtpr(1:nmpl) - endphtpr(0:nmpl-1))
    maxloc  = maxloc2 + minloc
    maxloc  = min( maxloc, no )
    triang  = (maxloc+1)*(maxloc+2)/2
    if ( ParallelLocal ) then
      if ( nrowsDscfL > 0 ) then
        nvmaxl = listdlptr(nrowsDscfL) + numdl(nrowsDscfL)
      else
        nvmaxl = 1
      endif
    endif

    ! Allocate local memory
    nullify(ilocal, ilc, iorb, phia, Vlocal, VlocalSp, Clocal, VClocal, DscfL)

    call re_alloc( ilocal, 1, no     , 'ilocal', 'vmatsp_primit' )
    call re_alloc( ilc   , 1, maxloc2, 'ilc'   , 'vmatsp_primit' )
    call re_alloc( iorb  , 0, maxloc , 'iorb'  , 'vmatsp_primit' )

    call re_alloc( Vlocal  , 1, nsd  , 1, triang , 'Vlocal' , 'vmatsp_primit' )

    call re_alloc( Clocal  , 1, nsp  , 1, maxloc2, 'Clocal' , 'vmatsp_primit' )
    call re_alloc( VClocal , 1, nspin, 1, nsp    , 'VClocal', 'vmatsp_primit' )
    call re_alloc( VlocalSp, 1, nsd  , 0, maxloc , 0, maxloc, 'VlocalSp', &
                   'vmatsp_primit' )

    if ( DirectPhi ) &
       call re_alloc(phia, 1, maxoa, 1, nsp, "phia", "vmatsp_primit")
    if ( ParallelLocal ) then
      call re_alloc( DscfL, 1, nvmaxl, 1, nspin, 'DscfL', 'vmatsp_primit' )
      DscfL(1:nvmaxl,1:nspin) = 0.0_dp
    endif

    ! Full initializations done only once
    ilocal(1:no)    = 0
    iorb(0:maxloc)  = 0
    Vlocal(:,:)     = 0.0_dp
    VlocalSp(:,:,:) = 0.0_dp
    last = 0

    ! Loop over (big) grid points
    do ip = 1 , nmpl
      ! Find point coordinates
      call ipack(-1,3,nml,iii,ip)
      ! Correct for processor offset
      iii(:) = iii(:) + meshLim(1,:) - 1
      do ix = 1,3
        xr(ix) = iii(1)*cmesh(ix,1) + iii(2)*cmesh(ix,2) + iii(3)*cmesh(ix,3)
      enddo

      ! Find number of nonzero orbitals at this point
      nc = endphtpr(ip) - endphtpr(ip-1)

      ! Find new required size of Vlocal
      nlocal = last
      do ic = 1,nc
        imp = endphtpr(ip-1) + ic
        i = lstphtpr(imp)
        if ( ilocal(i) == 0 ) nlocal = nlocal + 1
      enddo

      ! If overflooded, add Vlocal to Vs and reinitialize it
      if ( nlocal > maxloc .and. last > 0 ) then
        if ( ParallelLocal ) then

          do il = 1,last
            i   = iorb(il)
            iu  = indxupr(i)
            iul = NeedDscfL(iu)

            if ( i == iu ) then
              do ii = 1, numdl(iul)
                ind = listdlptr(iul) + ii
                j   = listdl(ind)
                jl  = ilocal(j)
                ijl = idx_ijl(il,jl)
                do ispin = 1, nsd
                  DscfL(ind,ispin)   = DscfL(ind,ispin) &
                                     + dVol * Vlocal(ispin,ijl)
                  DscfL(ind,ispin+2) = DscfL(ind,ispin+2) &
                                     + dVol * VlocalSp(ispin,jl,il)
                enddo
              enddo
            else
              do ii = 1, numdl(iul)
                ind = listdlptr(iul) + ii
                j   = LISTSC_PR( i, iu, listdl(ind) )
                jl  = ilocal(j)
                ijl = idx_ijl(il, jl)
                do ispin = 1,nsd
                  DscfL(ind,ispin)   = DscfL(ind,ispin) &
                                     + dVol * Vlocal(ispin,ijl)
                  DscfL(ind,ispin+2) = DscfL(ind,ispin+2) &
                                     + dVol * VlocalSp(ispin,jl,il)
                enddo
              enddo
            endif
          enddo
        else ! ParallelLocal

          do il = 1, last
            i  = iorb(il)
            iu = indxupr(i)

            if ( i == iu ) then ! Nodes == 1
              do ii = 1, numVs(iu)
                ind = listVsptr(iu) + ii
                j   = listVs(ind)
                jl  = ilocal(j)
                ijl = idx_ijl(il, jl)
                do ispin = 1, nsd
                  Vmat(ind,ispin)   = Vmat(ind,ispin) &
                                    + dVol * Vlocal(ispin,ijl)
                  Vmat(ind,ispin+2) = Vmat(ind,ispin+2) &
                                    + dVol * VlocalSp(ispin,jl,il)
                enddo
              enddo
            else
              do ii = 1, numVs(iu)
                ind = listVsptr(iu) + ii
                j   = LISTSC_PR( i, iu, listVs(ind) )
                jl  = ilocal(j)
                ijl = idx_ijl(il, jl)
                do ispin = 1,nsd
                  Vmat(ind,ispin)   = Vmat(ind,ispin) &
                                    + dVol * Vlocal(ispin,ijl)
                  Vmat(ind,ispin+2) = Vmat(ind,ispin+2) &
                                    + dVol * VlocalSp(ispin,jl,il)
                enddo
              enddo
            endif
          enddo
        endif
        ! Reset local arrays
        do i = 1, last
          ilocal(iorb(i)) = 0
          iorb(i) = 0
        enddo
        ijl = (last+1)*(last+2)/2
        Vlocal(1:nsd,1:ijl) = 0.0_dp
        VlocalSp(1:nsd,0:last,0:last) = 0.0_dp
        last = 0
      endif

      !  Look for required orbitals not yet in Vlocal
      if (nlocal > last) then
        do ic = 1, nc
          imp = endphtpr(ip-1) + ic
          i   = lstphtpr(imp)

          if ( ilocal(i) /= 0 ) cycle
          last       = last + 1
          ilocal(i)  = last
          iorb(last) = i
        enddo
      endif

      if ( DirectPhi ) then
        lasta  = 0
        lastop = 0

        !  Generate or retrieve phi values for all orbitals up to nc
        do ic = 1,nc
          imp = endphtpr(ip-1) + ic
          i   = lstphtpr(imp)
          il  = ilocal(i)
          ia  = iaprim(i)
          iop = listp2pr(imp)
          ilc(ic) = il

          if ( ia /= lasta .or. iop /= lastop ) then
            lasta  = ia
            lastop = iop
            is     = isa(ia)
            do isp = 1, nsp
              dxsp(1:3) = xdsp(1:3,isp) + xdop(1:3,iop) - dxa(1:3,ia)
              r2sp = sum(dxsp**2)

              if ( r2sp < r2cut(is) ) then
                call all_phi( is, +1, dxsp, maxoa, nphiloc, phia(:,isp) )
              else
                phia(:,isp) = 0.0_dp
              endif
            enddo
          endif
          iphi = iprimit(i)
          Clocal(:,ic) = phia(iphi,:)
        enddo
      else ! DirectPhi
        !  Generate or retrieve phi values for all orbitals up to nc
        do ic = 1, nc
          imp     = endphtpr(ip-1) + ic
          il      = ilocal(lstphtpr(imp))
          ilc(ic) = il

          Clocal(:,ic) = prim(:,imp)
        enddo

      endif

      ! Loop on first orbital of mesh point
      do ic = 1,nc
        imp = endphtpr(ip-1) + ic
        i   = lstphtpr(imp)
        il  = ilocal(i)
        iu  = indxupr(i)
        ia  = iaprim(i)
        is  = isa(ia)
        iop = listp2pr(imp)

        ! Pre-multiply V and Clocal(,ic)
        do isp = 1,nsp
          ! Calculate spiral phase
          qRdi = 0._dp

          do ix = 1, 3
            Rdi = xr(ix) + xdsp(ix,isp) - xdop(ix,iop) + dxa(ix,ia)
            qRdi = qRdi + q(ix) * Rdi
          enddo
          cqRdi = cos(qRdi)
          sqRdi = sin(qRdi)

          VClocal(1,isp) = Vmesh(isp,ip,1) * Clocal(isp,ic)
          VClocal(2,isp) = Vmesh(isp,ip,2) * Clocal(isp,ic)
          VClocal(3,isp) = (Vmesh(isp,ip,3) * cqRdi - Vmesh(isp,ip,4) * sqRdi) &
                           * Clocal(isp,ic)
          VClocal(4,isp) = (Vmesh(isp,ip,4) * cqRdi + Vmesh(isp,ip,3) * sqRdi) &
                           * Clocal(isp,ic)
        enddo

        ! Loop on second orbital of mesh point (NOT only for jc.le.ic)
        do jc = 1,nc
          jl = ilc(jc)

          ! Loop over sub-points
          Vij(:) = 0.0_dp
          do isp = 1,nsp
            Vij(:) = Vij(:) + VClocal(:,isp) * Clocal(isp,jc)
          enddo
          ijl = idx_ijl(il, jl)

          ! Here we need the spiral contribution for jc > ic
          ! So an explicit check is required
          if ( jc == ic ) then
            Vlocal(1,ijl) = Vlocal(1,ijl) + Vij(1)
            Vlocal(2,ijl) = Vlocal(2,ijl) + Vij(2)
          else if ( jc < ic ) then
            if ( il == jl ) then
              Vlocal(1,ijl) = Vlocal(1,ijl) + 2.0_dp * Vij(1)
              Vlocal(2,ijl) = Vlocal(2,ijl) + 2.0_dp * Vij(2)
            else
              Vlocal(1,ijl) = Vlocal(1,ijl) + Vij(1)
              Vlocal(2,ijl) = Vlocal(2,ijl) + Vij(2)
            endif
          endif

          VlocalSp(1,jl,il) = VlocalSp(1,jl,il) + Vij(3)
          VlocalSp(2,jl,il) = VlocalSp(2,jl,il) + Vij(4)
        enddo
      enddo
    enddo

    ! Add final Vlocal to Vs
    if ( ParallelLocal .and. last > 0 ) then
      do il = 1,last
        i   = iorb(il)
        iu  = indxupr(i)
        iul = NeedDscfL(iu)
        if ( i == iu ) then
          do ii = 1, numdl(iul)
            ind = listdlptr(iul) + ii
            j   = listdl(ind)
            jl  = ilocal(j)
            ijl = idx_ijl(il, jl)
            do ispin = 1, nsd
              DscfL(ind,ispin)   = DscfL(ind,ispin)   &
                                 + dVol * Vlocal(ispin,ijl)
              DscfL(ind,ispin+2) = DscfL(ind,ispin+2) &
                                 + dVol * VlocalSp(ispin,jl,il)
            enddo
          enddo
        else
          do ii = 1, numdl(iul)
            ind = listdlptr(iul)+ii
            j   = LISTSC_PR( i, iu, listdl(ind) )
            jl  = ilocal(j)
            ijl = idx_ijl(il, jl)
            do ispin = 1, nsd
              DscfL(ind,ispin)   = DscfL(ind,ispin) &
                                 + dVol * Vlocal(ispin,ijl)
              DscfL(ind,ispin+2) = DscfL(ind,ispin+2) &
                                 + dVol * VlocalSp(ispin,jl,il)
            enddo
          enddo
        endif
      enddo

    else if ( last > 0 ) then ! ParallelLocal
      do il = 1 , last
        i  = iorb(il)
        iu = indxupr(i)
        if ( i == iu ) then
          do ii = 1, numVs(iu)
            ind = listVsptr(iu) + ii
            j   = listVs(ind)
            jl  = ilocal(j)
            ijl = idx_ijl(il, jl)
            do ispin = 1 , nsd
              Vmat(ind,ispin)   = Vmat(ind,ispin)   &
                                + dVol * Vlocal(ispin,ijl)
              Vmat(ind,ispin+2) = Vmat(ind,ispin+2) &
                                + dVol * VlocalSp(ispin,jl,il)
            enddo
          enddo
        else
          do ii = 1, numVs(iu)
            ind = listVsptr(iu) + ii
            j   = LISTSC_PR( i, iu, listVs(ind) )
            jl  = ilocal(j)
            ijl = idx_ijl(il, jl)
            do ispin = 1,nsd
              Vmat(ind,ispin)   = Vmat(ind,ispin) &
                                + dVol * Vlocal(ispin,ijl)
              Vmat(ind,ispin+2) = Vmat(ind,ispin+2) &
                                + dVol * VlocalSp(ispin,jl,il)
            enddo
          enddo
        endif
      enddo
    endif

    !  Free local memory
    call de_alloc( ilocal  , 'ilocal'  , 'vmatsp_primit' )
    call de_alloc( ilc     , 'ilc'     , 'vmatsp_primit' )
    call de_alloc( iorb    , 'iorb'    , 'vmatsp_primit' )
    call de_alloc( Vlocal  , 'Vlocal'  , 'vmatsp_primit' )
    call de_alloc( VlocalSp, 'VlocalSp', 'vmatsp_primit' )
    call de_alloc( Clocal  , 'Clocal'  , 'vmatsp_primit' )
    call de_alloc( VClocal , 'VClocal' , 'vmatsp_primit' )
    if ( DirectPhi ) then
      call de_alloc( phia, 'phia', 'vmatsp_primit' )
    endif

    if ( ParallelLocal ) then
      ! Redistribute Hamiltonian from mesh to orbital based distribution
      call matrixMtoO_pr( nvmaxl, nvmax, numVs, listVsptr, nuo, nspin, DscfL, &
                          Vmat )
      ! Free memory
      call de_alloc( DscfL, 'DscfL', 'vmatsp_primit' )
    endif

    call timer( 'vmatsp_primit',2 )

  end subroutine vmatsp_primit

  ! In any case will the compiler most likely inline this
  ! small routine. So it should not pose any problem.
  pure function idx_ijl(i,j) result(ij)
    !! Be k = max(i,j) and b = min(i,j), performs:
    !! 
    !! k * (k + 1) / 2 + b + 1
    integer, intent(in) :: i, j
    integer :: ij
    if ( i > j ) then
      ij = i * (i + 1)/2 + j + 1
    else
      ij = j * (j + 1)/2 + i + 1
    endif
  end function idx_ijl
end module vmat_primit_m

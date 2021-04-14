module contract_basis

    use precision, only: dp
    use atm_types, only: species_info
    use class_dSpData1D
    use class_dSpData2D
    implicit none
    private

    ! If we are using a contraction scheme...
    logical, public :: do_contraction = .false.

    ! The contraction coefficients are two-dimensional: (j_orbital, k_primitive)
    ! Should be careful on how this is parallelized.

    type :: atom_contraction_base
      real(dp), dimension(:,:), pointer :: coeffs
    end type atom_contraction_base

    ! A list of contractions for each atom.
    type(atom_contraction_base), dimension(:), pointer, public :: atom_contractions

    integer :: prim_maxnh
    !> Column indices in the CSR matrix (local to MPI Node)
    integer, public, pointer :: prim_listh(:) => null()
    !> Index pointer to `listh` for each row in the CSR matrix, 0-based (local to MPI Node)
    integer, public, pointer :: prim_listhptr(:) => null()
    !> Number of non-zero elements per row in the CSR matrix (local to MPI Node)
    integer, public, pointer :: prim_numh(:) => null()

    type(dSpData1D), public :: prim_S_1D
    type(dSpData2D), public :: prim_H_2D
contains

subroutine contract_orb_size(atom_type)
    implicit none
    type(species_info) :: atom_type

    atom_type%n_primitives = atom_type%n_orbs
    atom_type%n_orbs = num_orbs(atom_type%z)
end subroutine contract_orb_size

! Allocates the contractions array according to the
! atomic species present.
subroutine setup_contractions(atm_species, species) 
    implicit none
    integer           , intent(in) :: atm_species(:)
    type(species_info), intent(in) :: species(:)
    
    integer :: n_atoms
    integer :: iatom
    type(species_info) :: ispec

    n_atoms = size(atm_species,1)
    allocate(atom_contractions(n_atoms))

    do iatom = 1, n_atoms
      ispec = species(atm_species(iatom))
      allocate(atom_contractions(iatom)%coeffs(ispec%n_orbs, &
                                               ispec%n_primitives))
      atom_contractions(iatom) = 0.0_dp
    enddo
end subroutine setup_contractions

! Deallocates the contraction coefficients.
subroutine destroy_contractions()
    implicit none

    if (allocated(atom_contractions)) then
      do iatom = 1, n_atoms
        if (allocated(atom_contractions(iatom)%coeffs)) &
           deallocate(atom_contractions(iatom)%coeffs)
      enddo
      deallocate(atom_contractions)
    endif

    do_contraction = .false.
end subroutine destroy_contractions

! Indicates the number of (contracted) orbitals for a given atom.
! This value is somewhat arbitrary for now, chosen so that we have
! at least some excited state participation in the SCF.
function num_orbs(atom_z) result(n_cont_orbs)
    implicit none
    integer, intent(in)  :: atom_z
    integer, intent(out) :: n_cont_orbs

    select case(atom_z)
    case (1,2)
      ! H-He, valence (s) + 1
      n_cont_orbs = 2
    case (3:20, 31:38, 49:56, 81:88, 113:118)
      ! s and p blocks, valence (s+p) + 2
      n_cont_orbs = 6
    case (21:30, 39:48, 71:80, 103:112)
      ! transition metals, valence (s+d) + 2
      n_cont_orbs = 8
    case (57:70,89:102)
      ! f-block, valence (s+d+f)
      n_cont_orbs = 13
    end select

end function num_orbs

! Originally copied from hsparse. Sets the sizes
! for H and related sparse matrices.
! We first loop over contracted orbitals for a given atom, and then over the
! primitive orbitals of said atom.
subroutine set_contracted_sizes(buffer_, rkbmax, rmax_projectors, ia, isa,     &
                                Node, Nodes, nna, iphorb, lasto, third_centers,&
                                conec, conec_prim, in_kb_orb_u_range, numh,    &
                                listhtmp, prim_listhtmp, maxnkb, knakb, rckb)
  use parallelsubs, only: GlobalToLocalOrb, GlobalToLocalPrim
  use atomlist    , only: lastpr, iprimit
  use atmfuncs    , only: rcut
  use neighbour   , only: jna=>jan, xij, r2ij
  use alloc       , only: re_alloc, de_alloc

  implicit none
  real(dp), intent(in)    :: buffer_, rkbmax(:), rmax_projectors(:)
  integer , intent(in)    :: ia, Node, nna, lasto(:), Nodes(:), iphorb(:), isa(:)
  logical , intent(in)    :: third_centers
  logical , intent(inout) :: conec(:), conec_prim(:), in_kb_orb_u_range(:)
  integer , intent(inout) :: maxnkb, numh(:), listhtmp(:), prim_listhtmp(:), &
                             knakb(:)
  real(dp), intent(inout) :: rckb(:)

  integer  :: io, iio, ioa, iprim, kna, is, ks, jnat, jo, joa, &
              ipra, ka, ja, js, jpra, jprim, iiprim, nnkb, inkb, jb
  real(dp) :: rci, rik, rck, rij, rcj
  real(dp), pointer, dimension(:,:) :: cont_coeff


  ! Loop on orbitals of atom ia

  is = isa(ia)     ! Species
  cont_coeff => atom_contractions(ia)%coeffs 

  do io = lasto(ia-1)+1,lasto(ia)
    call GlobalToLocalOrb(io,Node,Nodes,iio)
    if (iio > 0) then
      ioa = iphorb(io) ! iorb CONTRACTED
  
      do iprim = lastpr(ia-1)+1, lastpr(ia)
        call GlobalToLocalPrim(iprim,Node,Nodes,iiprim)
        if (iiprim > 0) then
          ipra = iprimit(iprim)
          if (cont_coeff(ioa,ipra) < 1D-20) cycle

          ! rcut depende del orbital, es primitivo.
          ! Estaria bueno de almacenar estas cosas para el H normal y el primitivo.
          rci  = rcut(is,ipra) + buffer_

          ! To be used in nlefsm. Mark atoms whose KB
          ! projectors overlap this process's base orbitals
          do kna = 1, nna
            ka = jna(kna)
            rik = sqrt( r2ij(kna) )
            ks = isa(ka)
            if ( rik < (rkbmax(ks) + rci)) then
              in_kb_orb_u_range(ka) = .true.
            endif
          enddo

          ! Create a list of mediating projectors
          nnkb = 0
          if ( third_centers ) then
            do kna = 1, nna
              ka = jna(kna)
              rik = sqrt( r2ij(kna) )
              ks = isa(ka)
              rck = rmax_projectors(ks)
              if ( rci + rck > rik ) then ! Extend projectors
                if ( nnkb ==  maxnkb ) then
                  maxnkb = maxnkb + 10
                  call re_alloc( knakb, 1,maxnkb, 'knakb', &
                                'set_contracted_sizes', .true. )
                  call re_alloc( knakb, 1,maxnkb, 'knakb', &
                                'set_contracted_sizes', .true. )
                end if
            
                nnkb        = nnkb + 1
                knakb(nnkb) = kna
                rckb(nnkb)  = rck
              endif
            enddo
          endif

          ! Find orbitals connected by direct overlap or
          ! through a KB or LDA+U projector
          do jnat = 1, nna
            ja = jna(jnat)
            js = isa(ja)
            rij = sqrt( r2ij(jnat) )

            do jo = lasto(ja-1) +1, lasto(ja)
              !If not yet connected (we only allow one connection, and
              !reserve space for it)
              if ( .not. conect(jo) ) then

                do jprim = lastpr(ja-1), lastpr(ja)
                  if ( .not. conec_prim(jprim) ) then
                    joa = iphorb(jo)
                    jpra = iprimit(jprim)
                    if (cont_coeff(joa,jpra) < 1D-20) cycle
                    
                    rcj = rcut(js,joa) + buffer_

                    ! Find if there is direct overlap
                    if ( rci + rcj > rij ) then
                      conec_prim(jprim) = .true.
                      conect(jo) = .true.
                    else

                    ! Find if jo overlaps with a KB/DFTU projector
                      do inkb = 1,nnkb
                        rck = rckb(inkb)
                        kna = knakb(inkb)
                        rjk = sqrt( (xij(1,kna) - xij(1,jnat))**2 + &
                                    (xij(2,kna) - xij(2,jnat))**2 + &
                                    (xij(3,kna) - xij(3,jnat))**2 )
                        if ( rcj + rck > rjk ) then
                          conec_prim(jprim) = .true.
                          conect(jo) = .true.
                          exit
                        endif
                      enddo
                    endif
                  endif

                  if ( conec_prim(prim) ) then
                    prim_numh(iiprim) = prim_numh(iiprim) +1
                    prim_listhtmp(prim_numh(iiprim)) = jprim
                  endif
                enddo ! End second primitive loop

                if ( conect(jo) ) then
                  numh(iio) = numh(iio) + 1
                  listhtmp(numh(iio)) = jo
                endif

                ! Restore conect array for primitives
                do jb = 1, prim_numh(iiprim)
                  jprim = prim_listhtmp(jb)
                  conect(jprim) = .false.
                enddo

              endif
            enddo
          enddo
        endif
      enddo ! End primitive loop

      !Restore conect array for next orbital io
      do jb = 1,numh(iio)
        jo = listhtmp(jb)
        conect(jo) = .false.
      enddo
    endif
  enddo
end subroutine set_contracted_sizes

subroutine set_contracted_listh(buffer_, rkbmax, ia, Node, nna, lasto, Nodes,   &
                                iphorb, isa, listhptr, third_centers, set_xijo, &
                                conec, conec_prim, in_kb_orb_u_range, folding,  &
                                diagonal_folding, numh, listh, knakb, rckb)
  use parallelsubs, only: GlobalToLocalOrb, GlobalToLocalPrim
  use atomlist    , only: lastpr, iprimit
  use atmfuncs    , only: rcut
  use neighbour   , only: jna=>jan, xij, r2ij
  use alloc       , only: re_alloc, de_alloc

  implicit none
  real(dp), intent(in)    :: buffer_, rkbmax(:)
  integer , intent(in)    :: ia, Node, nna, lasto(:), Nodes(:), iphorb(:), &
                             isa(:), listhptr(:)
  logical , intent(in)    :: third_centers, set_xijo
  logical , intent(inout) :: conec(:), conec_prim(:), in_kb_orb_u_range(:), &
                             folding, diagonal_folding
  integer , intent(inout) :: numh(:), listh(:), knakb(:)
  real(dp), intent(inout) :: rckb(:)

  integer  :: io, iio, ioa, iprim, kna, is, ks, jnat, jo, joa, ind, &
              ipra, ka, ja, js, jpra, jprim, iiprim, nnkb, inkb, jb
  real(dp) :: rci, rik, rck, rij, rcj
  logical  :: connected, prim_connected
  real(dp), pointer, dimension(:,:) :: cont_coeff

  is = isa(ia)
  cont_coeff => atom_contractions(ia)%coeffs 
  do io = lasto(ia-1)+1, lasto(ia)
    call GlobalToLocalOrb(io,Node,Nodes,iio)
    if (iio > 0) then
      numh(iio) = 0    
      ioa = iphorb(io)

      do iprim = lastpr(ia-1)+1, lastpr(ia)
        call GlobalToLocalPrim(iprim,Node,Nodes,iiprim)
        if (iiprim > 0) then
          ipra = iprimit(iprim)
          if (cont_coeff(ioa,ipra) < 1D-20) cycle

          rci = rcut(is,ipra) + buffer_

          ! Find overlaping KB and LDA+U projectors
          nnkb = 0
          if ( third_centers ) then
            do kna = 1, nna
              ka = jna(kna)
              rik = sqrt( r2ij(kna) )
              ks = isa(ka)
              rck = rmax_projectors(ks)
              if ( rci + rck > rik ) then ! Adds projector
                nnkb        = nnkb + 1
                knakb(nnkb) = kna !ESTA
                rckb(nnkb)  = rck !ESTA
              endif
            enddo
          endif
      
          ! Find orbitals connected by direct overlap or
          ! through a KB or LDA+U projector
          do jnat = 1,nna
            ja = jna(jnat)
            js = isa(ja)
            rij = sqrt( r2ij(jnat) )
      
            do jo = lasto(ja-1)+1,lasto(ja)
              joa = iphorb(jo)

              do jprim = lastpr(ja-1), lastpr(ja)
                jpra = iprimit(jprim)
                rcj = rcut(js,jpra) + buffer_

                if (cont_coeff(joa,jpra) < 1D-20) cycle

                ! Check connectivity
                prim_connected = (rci + rcj > rij)
                
                if ( .not. prim_connected ) then
                  ! Find if jo overlaps with a projector
                  ! nnkb is zero if no KB/DFTU projector exists
                  do inkb = 1, nnkb
                    rck = rckb(inkb)
                    kna = knakb(inkb)
                    rjk = sqrt( (xij(1,kna) - xij(1,jnat))**2 + &
                                (xij(2,kna) - xij(2,jnat))**2 + &
                                (xij(3,kna) - xij(3,jnat))**2 )
                    if ( rcj + rck > rjk ) then
                      prim_connected = .true.
                      exit
                    endif
                  enddo
                endif ! .not. connected

                if (prim_connected) then
                  connected = .true.

                  if ( conec_prim(jprim) ) then
                    ! CHECK indxuo if its useful
                  else
                    conec_prim(jprim) = .true.
                    prim_numh(iiprim) = prim_numh(iiprim) +1
                    ind = prim_listhptr(iiprim) + prim_numh(iiprim)
                    prim_listh(ind) = jprim
                  endif                 
                endif
              enddo ! j primitive

              ! Restore conec array for primitives.
              do jb = 1, prim_numh(iiprim)
                jprim = prim_listh(prim_listhptr(iiprim) + jb)
                conec_prim(jprim) = .false.
              enddo

              if (connected) then
                if (conect(jo)) then
                  folding = .true.
                  if (io == indxuo(jo)) diagonal_folding = .true.
                    ! If already connected and using supercell, the
                    ! latter might not be big enough...  We defer
                    ! the decision on whether to kill the program
                    ! to the caller.  Here keep the first instance
                else   
                    conect(jo) = .true.
                    numh(iio) = numh(iio) +1
                    ind = listhptr(iio) + numh(iio)
                    listh(ind) = jo
                    ! We do not need to keep a separate xijo for contractions, since it
                    ! is really atom-based.
                    if (set_xijo) xijo(1:3,ind) = xij(1:3,jnat)
                endif
              endif
            enddo
          enddo
        
          ! Restore conect array for next orbital io
          do jb = 1,numh(iio)
              jo = listh(listhptr(iio) + jb)
              conect(jo) = .false.
          enddo
        endif
      enddo ! primitives

    endif                 ! iio > 0
  enddo                   ! io
end subroutine set_contracted_listh

subroutine set_primitive_maxnh(nprim)
  implicit none
  integer, intent(in) :: nprim

  integer :: tmp_nlh, iprim

  tmp_nlh = 0 
  if (nuo > 0) then
    do iprim = 1, nuo
      tmp_nlh = tmp_nlh + prim_numh(iprim)
    enddo
  endif

  prim_maxnh = tmp_nlh

end subroutine set_primitive_maxnh


end module contract_basis
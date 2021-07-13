module m_contract_ortho
  use precision, only : dp

  public :: orthogonalize_coefficients ! Renormalizes coefficients if needed.
  public :: normalize_coefficients
  public :: set_orthogonalization
  public :: doing_orthog
  public :: destroy_species_overlaps

  logical :: initialized = .false.
  logical :: do_orthogonalization = .false.
  integer :: orthog_method = 1
  integer :: orthog_steps  = 1

  ! Atomic overlaps for a given species, i.e. between orbitals of
  ! the same atom.
  type spec_overlaps_base
  real(dp), allocatable :: S(:,:)
  end type spec_overlaps_base
  type(spec_overlaps_base), allocatable :: species_overlaps(:)

contains
  subroutine set_orthogonalization()
    use fdf, only : fdf_get
    implicit none

    do_orthogonalization = fdf_get( "Basis.Contraction.Orthog", &
                                    do_orthogonalization )
    if ( doing_orthog() ) then
      orthog_method = fdf_get( "Basis.Contraction.Orthog.Method", &
                               orthog_method )
      orthog_steps  = fdf_get( "Basis.Contraction.Orthog.Steps", &
                               orthog_steps )
    endif
  end subroutine set_orthogonalization

  function doing_orthog( step ) result( do_ortho )
    implicit none
    integer, intent(in), optional :: step
    logical :: do_ortho

    if ( present(step) ) then
      do_ortho = ( mod( step, orthog_steps ) == 0 )
    else
      do_ortho = do_orthogonalization
    endif
  end function doing_orthog

  subroutine destroy_species_overlaps()
    implicit none
    integer :: iatom
    if ( allocated(species_overlaps) ) then
      do iatom = 1, size(species_overlaps,1)
        if ( allocated(species_overlaps(iatom)%S) ) &
          deallocate( species_overlaps(iatom)%S )
      enddo
      deallocate( species_overlaps )
    endif
  end subroutine destroy_species_overlaps

  subroutine set_spec_overlap(ispec, ipr, jpr, Sij)
    implicit none
    integer , intent(in) :: ispec, ipr, jpr
    real(dp), intent(in) :: Sij

    species_overlaps(ispec)%S(ipr,jpr) = Sij
    species_overlaps(ispec)%S(jpr,ipr) = Sij
  end subroutine set_spec_overlap

  function spec_S(ispec, ipr, jpr) result(Sij)
    implicit none
    integer , intent(in) :: ispec, ipr, jpr
    real(dp) :: Sij

    Sij = species_overlaps(ispec)%S(ipr,jpr)
  end function spec_S

  subroutine get_species_overlaps()
    use atm_types  , only : nspecies
    use atmfuncs   , only : noprims, orb_gindex
    use m_new_matel, only : new_MATEL
    use precision  , only : dp

    implicit none
    integer  :: ispec, ig, jg, ipr, jpr
    real(dp) :: dst(3), dummy(3), Sij

    allocate( species_overlaps(nspecies) )
    do ispec = 1, nspecies
      allocate( species_overlaps(ispec)%S(noprims(ispec), noprims(ispec)) )
    enddo

    dst = 0.0_dp

    do ispec = 1, nspecies
      do ipr = 1, noprims(ispec)
        ig = orb_gindex(ispec, ipr)
        do jpr = 1, ipr
          jg = orb_gindex(ispec, jpr)
          call new_MATEL( 'S', ig, jg, dst, Sij, dummy )

          ! This sets both Sij and Sji.
          call set_spec_overlap( ispec, ipr, jpr, Sij )
        enddo
      enddo
    enddo
  end subroutine get_species_overlaps

  subroutine orthogonalize_coefficients( n_atoms, isa, normalize )
    implicit none
    integer , intent(in) :: n_atoms
    integer , intent(in) :: isa(*)
    logical , intent(in) :: normalize

    if ( .not. initialized ) then
      call get_species_overlaps()
      initialized = .true.
    endif

    select case ( orthog_method )
    case (1)
      call orthogonalize_coefficients_GS( n_atoms, isa, normalize )
    case (2)
      call orthogonalize_coefficients_Low( n_atoms, isa )
    case default
      call orthogonalize_coefficients_GS( n_atoms, isa, normalize )
    end select
  end subroutine orthogonalize_coefficients

  subroutine orthogonalize_coefficients_GS( n_atoms, isa, normalize )
    ! Otrhogonalize using Gramm-Schmidt method.
    use atmfuncs      , only : nofis, noprims
    use contract_basis, only : cont_coef, set_coef, coef_tol
    use precision     , only : dp

    implicit none
    integer , intent(in) :: n_atoms
    integer , intent(in) :: isa(*)
    logical , intent(in) :: normalize

    integer  :: is, ia, ipr, jpr, ioa, joa
    real(dp) :: Sterm, Unorm, tmp
    real(dp), allocatable :: vectors(:,:), old_vectors(:,:)

    do ia = 1, n_atoms
      is = isa(ia)

      allocate( vectors(nofis(is), noprims(is)) )
      allocate( old_vectors(nofis(is), noprims(is)) )

      do ioa = 1, nofis(is)
      do ipr = 1, noprims(is)
        old_vectors(ioa,ipr) = cont_coef(ia, ioa, ipr)
      enddo
      enddo

      do ioa = 1, nofis(is)
        vectors(ioa,:) = old_vectors(ioa,:)

        if ( ioa < 2 ) cycle
        do joa = 1, ioa -1
          Sterm = 0.0_dp
          Unorm = 0.0_dp
          do ipr = 1, noprims(is)
            tmp = 0.0_dp
            do jpr = 1, noprims(is)
              tmp = tmp + vectors(joa,jpr) * spec_S(is, ipr, jpr)
            enddo
            Sterm = Sterm + old_vectors(ioa,ipr) * tmp
            Unorm = Unorm + vectors(joa,ipr) * tmp
          enddo
          tmp = Sterm / Unorm
          vectors(ioa,:) = vectors(ioa,:) - tmp * vectors(joa,:)
        enddo
      enddo

      do ioa = 1, nofis(is)

        if ( normalize ) then
          Unorm = 0.0_dp
          do ipr = 1, noprims(is)
            do jpr = 1, noprims(is)
              Unorm = Unorm + &
                      vectors(ioa,ipr) * vectors(ioa,jpr) * spec_S(is, ipr, jpr)
            enddo
          enddo
          Unorm = 1.0_dp / sqrt(Unorm)
          vectors(ioa,:) = vectors(ioa,:) * Unorm
        endif

        do ipr = 1, noprims(is)
          if ( abs(vectors(ioa,ipr)) < coef_tol ) vectors(ioa,ipr) = 0.0_dp
          call set_coef( ia, ioa, ipr, vectors(ioa,ipr) )
        enddo
      enddo

      deallocate( vectors, old_vectors )
    enddo
  end subroutine orthogonalize_coefficients_GS

  subroutine orthogonalize_coefficients_Low( n_atoms, isa )
    ! Otrhogonalize using Gramm-Schmidt method.
    use atmfuncs      , only : nofis, noprims
    use contract_basis, only : cont_coef, set_coef, coef_tol
    use precision     , only : dp

    implicit none
    integer , intent(in) :: n_atoms
    integer , intent(in) :: isa(*)

    integer  :: is, ia, ipr, jpr, ioa, joa, lwork, msize, info, ielem
    real(dp) :: Sterm, tmp
    real(dp), allocatable :: vectors(:,:), sinv(:,:), smat(:,:)
    real(dp), allocatable :: work(:), eval(:), tmpM(:,:)

    do ia = 1, n_atoms
      is = isa(ia)
      msize = nofis(is)

      allocate( vectors(msize, noprims(is)) )
      allocate( smat(msize, msize), sinv(msize, msize) )

      ! We copy coefficients to a 2D array for ease of use.
      do ioa = 1, msize
      do ipr = 1, noprims(is)
        vectors(ioa,ipr) = cont_coef(ia, ioa, ipr)
      enddo
      enddo

      ! We calculate overlap matrix (smat) elements.
      do ioa = 1, msize
        do joa = ioa, msize
          Sterm = 0.0_dp

          do ipr = 1, noprims(is)
            tmp = 0.0_dp

            do jpr = 1, noprims(is)
              tmp = tmp + vectors(joa,jpr) * spec_S(is, ipr, jpr)
            enddo
            Sterm = Sterm + vectors(ioa,ipr) * tmp
          enddo

          smat(ioa, joa) = Sterm
          smat(joa, ioa) = Sterm
        enddo
      enddo

      ! Lowdin decomposition of smat
      sinv = smat
      allocate( eval( msize ) )

      if ( allocated(WORK) ) deallocate(WORK)
      allocate( WORK( 1 ) )
      call dsyev( 'V', 'L', msize, smat, msize, eval, WORK, -1, info )

      LWORK = INT( WORK(1) )
      if ( allocated(WORK) ) deallocate(WORK)
      allocate( WORK( LWORK ) )
      call dsyev( 'V', 'L', msize, smat, msize, eval, WORK, LWORK, info )
      deallocate( WORK )

      allocate( tmpM( msize, msize ) )
      ! Here tmpM becomes s^-1/2
      tmpM = 0.0D0
      do ielem = 1, msize
        tmpM(ielem, ielem) = 1.0D0 / sqrt( eval(ielem) )
      enddo

      ! And here we have smat as S^-1/2 and sinv as S^1/2
      tmpM = matmul( tmpM, transpose(smat) )
      smat = matmul( smat, tmpM )
      sinv = matmul( sinv, smat )
      deallocate( eval, tmpM )

      ! We orthogonalize the coefficients as S^-1/2 * coeficient
      vectors = matmul( smat, vectors )

      do ioa = 1, msize
        do ipr = 1, noprims(is)
          if ( abs(vectors(ioa,ipr)) < coef_tol ) vectors(ioa,ipr) = 0.0_dp
          call set_coef( ia, ioa, ipr, vectors(ioa,ipr) )
        enddo
      enddo

      deallocate( vectors, smat, sinv )
    enddo
  end subroutine orthogonalize_coefficients_Low

  subroutine normalize_coefficients( n_atoms, isa )
    use atmfuncs      , only : nofis, noprims
    use contract_basis, only : cont_coef, set_coef, coef_tol
    use precision     , only : dp

    implicit none
    integer , intent(in) :: n_atoms
    integer , intent(in) :: isa(*)

    integer  :: is, ia, ipr, jpr, ioa
    real(dp) :: Unorm
    real(dp), allocatable :: vectors(:,:)


    call get_species_overlaps()
    do ia = 1, n_atoms
      is = isa(ia)

      allocate( vectors(nofis(is), noprims(is)) )

      do ioa = 1, nofis(is)
      do ipr = 1, noprims(is)
        vectors(ioa,ipr) = cont_coef(ia, ioa, ipr)
      enddo
      enddo

      do ioa = 1, nofis(is)
        Unorm = 0.0_dp
        do ipr = 1, noprims(is)
          do jpr = 1, noprims(is)
            Unorm = Unorm + &
                    vectors(ioa,ipr) * vectors(ioa,jpr) * spec_S(is, ipr,jpr)
          enddo
        enddo
        Unorm = 1 / sqrt(Unorm)
        vectors(ioa,:) = vectors(ioa,:) * Unorm

        do ipr = 1, noprims(is)
          if ( abs(vectors(ioa,ipr)) < coef_tol ) vectors(ioa,ipr) = 0.0_dp
          call set_coef( ia, ioa, ipr, vectors(ioa,ipr) )
        enddo
      enddo

      deallocate( vectors )
    enddo
  end subroutine normalize_coefficients


end module m_contract_ortho
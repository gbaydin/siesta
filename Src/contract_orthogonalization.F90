!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module contract_ortho
  !! This module contains routines to orthogonalise contraction coefficients
  !! within each atom, so that each contracted atomic orbital is orthogonal
  !! to each other. Both Gram-Schmidt (default) and Lowding orthogonalisations
  !! are possible.
  !!
  !! These is not used in standard contracted basis calculation but it can be
  !! enabled via the "Basis.Contraction.Orthog T" boolean option.
  !!
  !! Other relevant options are:
  !!   Basis.Contraction.Orthog.Method (1,2):
  !!           Do a Gram-Schmidt (1, default) or Lowding (2) orthogonalisation.
  !!   Basis.Contraction.Orthog.Steps N:
  !!           Orthogonalise only every N contraction minimization steps
  !!           (default 1).
  use precision, only : dp

  implicit none
  public :: set_orthogonalization      ! Reads input variables.

  public :: doing_orthog               ! Checks whether we should orthogonalise
                                       ! in this step.

  public :: orthogonalize_coefficients ! Orthogonalise coefficients.
                                       ! Normalisation is optional in GS method.

  public :: orthog_deinit              ! Deallocates local arrays and resets
                                       ! variables.
  private
  logical :: initialized = .false.
    !! If we already initialized the module.
  logical :: do_orthogonalization = .false.
    !! Whether we are orthogonalizing contraction coefficients.
  integer :: orthog_method = 1
    !! 1 = Gram-Schmidt, 2 = Lowdin.
  integer :: orthog_steps  = 1
    !! Orthogonalise every N contraction-optimization steps.

  type spec_overlaps_t
    !! Structure wrapper for orbital overlaps within an atom.
    real(dp), allocatable :: S(:,:)
      !! Matrix containing the overlaps.
  end type spec_overlaps_t

  type(spec_overlaps_t), allocatable :: species_overlaps(:)
    !! Atomic overlaps for a given species, i.e. between orbitals of
    !! the same atom.

contains
  ! PUBLIC ROUTINES

  subroutine set_orthogonalization()
    !! Sets up orthogonalisation options from the fdf file.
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
    !! We check if we orthogonalise contraction coefficients in this
    !! contraction optimization step.
    implicit none
    integer, intent(in), optional :: step
      !! Current contraction optimization step.
    logical :: do_ortho

    if ( present(step) ) then
      do_ortho = ( mod( step, orthog_steps ) == 0 )
    else
      do_ortho = do_orthogonalization
    endif
  end function doing_orthog

  subroutine orthogonalize_coefficients( n_atoms, isa, normalize )
    !! Calls the normalization routines depending on the method chosen,
    !! defaulting to Gram-Schmidt. In that case, normalization is optional
    !! but usually recommended; thus there is no input option for that.
    implicit none
    integer , intent(in) :: n_atoms
      !! Number of atoms in unit cell.
    integer , intent(in) :: isa(*)
      !! Species index for each atom.
    logical , intent(in) :: normalize
      !! Whether we normalize in addition to orthogonalizing.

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

  subroutine orthog_deinit()
    !! We deallocate the array containing the overlaps
    !! between orbitals of the same atom species.
    implicit none
    integer :: iatom

    if ( .not. doing_orthog() ) return
    if ( allocated(species_overlaps) ) then
      do iatom = 1, size(species_overlaps,1)
        if ( allocated(species_overlaps(iatom)%S) ) &
          deallocate( species_overlaps(iatom)%S )
      enddo
      deallocate( species_overlaps )
    endif
    initialized = .false.
  end subroutine orthog_deinit

  ! PRIVATE ROUTINES
  subroutine set_spec_overlap( ispec, ipr, jpr, Sij )
    !! Stores the overlaps between primitives i and j
    !! within the same atom species.
    implicit none
    integer , intent(in) :: ispec
      !! Species index.
    integer , intent(in) :: ipr
      !! Primitive index i.
    integer , intent(in) :: jpr
      !! Primitive index j.
    real(dp), intent(in) :: Sij
      !! Overlap value between i and j.

    species_overlaps(ispec)%S(ipr,jpr) = Sij
    species_overlaps(ispec)%S(jpr,ipr) = Sij
  end subroutine set_spec_overlap

  function spec_S( ispec, ipr, jpr ) result( Sij )
    !! Returns the value of the stored overlap between
    !! primitives i and j within the same atom species.
    implicit none
    integer , intent(in) :: ispec
      !! Species index.
    integer , intent(in) :: ipr
      !! Primitive index i.
    integer , intent(in) :: jpr
      !! Primitive index j.
    real(dp) :: Sij

    Sij = species_overlaps(ispec)%S(ipr,jpr)
  end function spec_S

  subroutine get_species_overlaps( )
    !! Calculates the overlaps between primitives i and j of a given
    !! atom species, then we store the result via set_spec_overlap.
    use atm_types  , only : nspecies
    use atmfuncs   , only : noprims, orb_gindex
    use matel_mod  , only : new_MATEL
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

  subroutine orthogonalize_coefficients_GS( n_atoms, isa, normalize )
    !! Orthogonalise using Gramm-Schmidt method.
    ! The method itself is as follows:
    !  Given a set of vectors {V}, we want othogonalised/normalised
    !  vectors {U}. We define the projector proj_u(V) as:
    !          proj_u(V) = < U | V > / < U | U > * U
    !
    !  Then, we obtain the orthogonalised vectors as:
    !    U1 = V1
    !    U2 = V2 - proj_u1(V2)
    !    U3 = V3 - proj_u2(V3) - proj_u1(V3)
    !    Un = Vn - sum_k proj_uk(Vn)    with k = 1 => n-1
    !
    !  If we want to normalise them, we just divide each of them by
    !  its norm, i.e. U1' = U1 / || U1 ||
    !
    ! Here, V/U is the vector containing the contraction coefficients
    ! for a given contracted orbital. The results are stored via
    ! set_coef.
    use atmfuncs      , only : nofis, noprims
    use contract_basis, only : cont_coef, set_coef
    use precision     , only : dp

    implicit none
    integer , intent(in) :: n_atoms
      !! Number of atoms in unit cell.
    integer , intent(in) :: isa(*)
      !! Atomic species index.
    logical , intent(in) :: normalize
      !! Whether we should normalize in addition to orthogonalizing.

    integer  :: is, ia, ipr, jpr, ioa, joa
    real(dp) :: Sterm, Unorm, tmp
    real(dp), allocatable :: vectors(:,:), old_vectors(:,:)

    do ia = 1, n_atoms
      is = isa(ia)

      allocate( vectors(nofis(is), noprims(is)) )
      allocate( old_vectors(nofis(is), noprims(is)) )

      ! Here we store the original vectors V
      do ioa = 1, nofis(is)
      do ipr = 1, noprims(is)
        old_vectors(ioa,ipr) = cont_coef(ia, ioa, ipr)
      enddo
      enddo

      do ioa = 1, nofis(is)
        vectors(ioa,:) = old_vectors(ioa,:)

        if ( ioa < 2 ) cycle
        do joa = 1, ioa -1
          ! We first calculate the projectors proj_uk(Vn)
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

          ! And then subtract those projector terms.
          vectors(ioa,:) = vectors(ioa,:) - tmp * vectors(joa,:)
        enddo
      enddo

      do ioa = 1, nofis(is)

        ! We normalise the U vectors if required.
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

        ! And store the coefficient values via set_coef.
        do ipr = 1, noprims(is)
          call set_coef( ia, ioa, ipr, vectors(ioa,ipr) )
        enddo
      enddo

      deallocate( vectors, old_vectors )
    enddo
  end subroutine orthogonalize_coefficients_GS

  subroutine orthogonalize_coefficients_Low( n_atoms, isa )
    !! Orthogonalise using Lowdin method.
    !   For this purpose, we calculate the original overlap matrix
    ! between the contracted orbitals. Then we decompose that
    ! matrix via Lowdin or eigenvalue decomoposition (DSYEV here),
    ! with the purpose of finally obtaining the transformation
    ! matrix S^(-1/2).
    !   We lastly apply this matrix the original vectors V in
    ! order to obtain the new orthogonalised vectors U.
    !
    ! Here, "vectors" is the array containing the contraction
    ! coefficients for a given contracted orbital. The results
    ! are stored via set_coef.
    use atmfuncs      , only : nofis, noprims
    use contract_basis, only : cont_coef, set_coef
    use precision     , only : dp

    implicit none
    integer , intent(in) :: n_atoms
      !! Number of atoms in unit cell.
    integer , intent(in) :: isa(*)
      !! Atomic species index.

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
          call set_coef( ia, ioa, ipr, vectors(ioa,ipr) )
        enddo
      enddo

      deallocate( vectors, smat, sinv )
    enddo
  end subroutine orthogonalize_coefficients_Low

end module contract_ortho

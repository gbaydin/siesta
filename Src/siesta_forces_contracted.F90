! ---
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt .
! See Docs/Contributors.txt for a list of contributors.
! ---
module m_siesta_forces_cont
  implicit none
  private
  public :: siesta_forces_contracted


contains

subroutine siesta_forces_contracted(istep)
  use m_siesta_forces, only: siesta_forces

  implicit none
  integer, intent(in) :: istep


  logical :: adjust_contractions, converged
  integer :: niter, iter

  adjust_contractions = .false.
  ! Add a verification for istep and set the above
  ! variable accordingly.

  ! Early return if we do not need to re-
  ! calculate the contraction coefficients.
  if (.not. adjust_contractions) then
    call siesta_forces(istep)
    return
  endif

  niter = 50
  iter  = 0
  converged = .false.

  call setup_primitive_data(istep)
  do while (iter < niter)
    iter = iter +1

    call siesta_forces(istep)
    ! call setup_primitive_data()                  ! Calculate S and H
    ! call advance_coefficients(H, S, Dmat, EDmat) ! Advances coefficients, and checks convergence.

    if (converged) exit
  enddo

end subroutine siesta_forces_contracted


subroutine setup_primitive_data(istep)
  use atomlist        , only : nopr_u, nopr_s, iprimit, lastpr, lastkb, &
                               iphkb, rmaxo
  use contract_basis  , only : maxnMp, numMp, listMptrp, listMp, prim_S_1D,&
                               prim_H0_1D, prim_H_2D, prim_H_so_off_2D,    &
                               prim_S, prim_H0, prim_H_so_off, &
                               prim_sparse_pattern
  use siesta_geom     , only : scell, nsc, na_s, na_u, xa, isa
  use siesta_options  , only : negl, split_sr_so
  use sparse_matrices , only : block_dist
  use m_hsparse_primit, only : hsparse_primitive
  use m_overlap_primit, only : overlap_primitive
  use m_kinefsm_cont  , only : kinefsm_primitive
  use m_nlefsm_prim   , only : nlefsm_prim, nlefsm_prim_SO_off

  implicit none
  integer, intent(in) :: istep

  character(len=256) :: oname
  logical            :: ill_defined

  ! Here we set up the main matrix indices arrays.
  nullify( numMp, listMp, listMptrp )
  allocate( numMp(nopr_l), listMptrp(nopr_l) )
  call hsparse_primitive( negl, scell, nsc, na_s, isa, xa, &
                          lastkb, iphkb )

  ! Create a primitive sparsity pattern and allocate
  ! all of the necessary matrices.
  write(oname,"(a,i0)") "Primitive sparsity at step ", istep
  call newSparsity( prim_sparse_pattern, nopr_l, nopr_u, maxnMp,
                    numMp, listMptrp, listMp, name = oname )
  deallocate( numMp, listMptrp, listMp )
  call attach( prim_sparse_pattern , n_col = numMp,
               list_ptr = listMptrp, list_col = listMp )

  write(oname,"(a,i0)") "S primitive at step ", istep
  call newdSpData1D( prim_sparse_pattern, block_dist, prim_S_1D,
                     name = oname )
  write(oname,"(a,i0)") "H0 primitive at step ", istep
  call newdSpData1D( prim_sparse_pattern, block_dist, prim_H0_1D,
                     name = oname )

  write(oname,"(a,i0)") "H primitive at step ", istep
  call newdSpData2D( prim_sparse_pattern, spin%H, block_dist,
                     prim_H_2D, name = oname )

  if ( spin%SO_onsite ) then
    ! COMPLETE
  endif

  ! We calculate first the overlap and then H0.
  prim_S    => val( prim_S_1D )
  prim_S(:) = 0.0_dp
  call overlap_primitive( na_u, na_s, isa, scell, xa, rmaxo, nopr_s, iprimit, &
                          lastpr, maxnMp, numMp, listMptrp, listMp, prim_S )

  prim_H0    => val( prim_H0_1D )
  prim_H0(:) = 0.0_dp
  call kinefsm_primitive( na_u, na_s, nopr_s, scell, xa, rmaxo, maxnMp, lastpr,&
                          iprimit, isa, numMp, listMptrp, listMp, prim_H0 )

  if ( .not. spin%SO_offsite ) then
    call nlefsm_prim( scell, na_u, na_s, isa, xa, maxnMp, lastkb, lastpr, &
                      iphKB, iprimit, numMp, listMptrp, listMp, prim_H0 )
  else
    write(oname,"(a,i0)") "H_SO_off primitive at step ", istep
    call newzSpData2D( prim_sparse_pattern, 4, block_dist,
                       prim_H_so_off_2D, name = oname )

    prim_H_so_off => val(prim_H_so_off_2D)
    prim_H_so_off = cmplx(0._dp, 0._dp, dp)
    call nlefsm_prim_SO_off( scell, na_u, na_s, isa, xa, maxnMp, lastkb, &
                             lastpr, iphKB, iprimit, numMp, listMptrp,   &
                             listMp, prim_H0, prim_H_so_off, ill_defined )

    if ( ill_defined ) then
      if ( split_sr_so ) then
        call message("WARNING", &
             "The Enl-Eso split in energies might not be accurate")
      else
        call message("INFO", &
            "The Enl-Eso split in energies would not have been accurate")
      endif
    endif
  endif
end subroutine setup_primitive_data

end module m_siesta_forces_cont
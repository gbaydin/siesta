! ---
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt .
! See Docs/Contributors.txt for a list of contributors.
! ---
module cont_siesta_forces_m
  !! This module contains the main loop for contraction coefficient optimization,
  !! including the reading of some of the relevant input options.

  use precision, only : dp
  implicit none
  private
  public :: siesta_forces_contracted
    ! Analogous to siesta_forces, with added functionalities.

  logical :: print_deriv     = .false.
    !! Prints derivatives in stdout.
  logical :: print_coef      = .false.
    !! Prints contraction coefficients at the beginning and the end
    !! of the contraction optimization.
  logical :: print_all_steps = .false.
    !! Prints contraction coefficients in all of the steps, not just in the
    !! converged ones.
  integer :: max_steps       = 1000
    !! Maximum number of coefficient optimization steps.
  integer :: adjust_every    = 1
    !! Only adjust contraction coefficients every N molecular dynamics steps.

  ! Local/utility variables
  logical :: not_inited  = .true.
    !! Indicates whether we already initialized modules.

  type XC_data_t
    !! Datatype used to store DFT functional information, used when running
    !! with VDW functionals.
    integer                    :: N
      !! The amount of DFT functionals present.
    character(len=20), pointer :: ftype(:)
      !! The type of each functional (LDA/GGA/VDW).
    character(len=20), pointer :: fauth(:)
      !! Functional authors (e.g. PBE).
    real(dp)         , pointer :: wx(:)
      !! Weight for exchange contributions.
    real(dp)         , pointer :: wc(:)
      !! Weight for correlation contributions.
  end type XC_data_t
contains

subroutine siesta_forces_contracted( istep )
  !! Main loop of the contraction coefficient scheme. This routine:
  !!
  !!  * Sets up necessary variables and arrays.
  !!  * Calls primitive initialization routines.
  !!  * Calls optimizer initialization routines.
  !!  * Performs the main contraction coefficient optimization loop.
  !!  * Runs at the end an additional siesta_forces call to
  !!    calculate forces and post-SCF properties.
  use atomlist        , only : iza
  use contract_basis  , only : set_coef_tolerance, &
                               set_contract_iter_count, set_contracted_supercell
  use contract_diis   , only : coef_diis_end, set_coef_diis, do_coef_diis
  use contract_ig     , only : get_initial_guess
  use contract_opt    , only : set_minimizer, reset_minimizer
  use contract_ortho  , only : set_orthogonalization, orthog_deinit
  use fdf             , only : fdf_get
  use m_siesta_forces , only : siesta_forces
  use parallel        , only : SIESTA_worker
  use precision       , only : dp
  use siesta_geom     , only : na_u, isa

  implicit none
  integer, intent(inout) :: istep
    !! Current MD / Geometry optimization step.

  integer         :: jstep
  logical         :: converged, adjust_contractions
  type(XC_data_t) :: XCbackup

  adjust_contractions = .true.
  ! Add a verification for istep and set the above
  ! variable accordingly.

  if (SIESTA_worker) then
    call set_contract_iter_count( 1 )

    if ( not_inited ) then
      ! Decides whether we use DIIS for contraction advancement.
      call set_coef_diis( )
      call set_orthogonalization( )
      call set_coef_tolerance( )
      call set_contracted_supercell( )
      if ( .not. do_coef_diis() ) call set_minimizer( na_u, isa, iza )

      adjust_every = fdf_get( 'Basis.Contraction.AdjustEvery', adjust_every )
      max_steps    = fdf_get( 'Basis.Contraction.MaxSteps'   , max_steps    )
      print_deriv  = fdf_get( 'Basis.Contraction.PrintDerivs', print_deriv  )
      print_coef   = fdf_get( 'Basis.Contraction.PrintCoefs' , print_coef   )
      if ( print_deriv ) print_all_steps = .true.
      print_all_steps = fdf_get( 'Basis.Contraction.PrintAllSteps', &
                                 print_all_steps )

      ! If we are using VDW, we use GGA for the initial guess since
      ! it doesn't really matter.
      call xc_functional_switch( .false., XCbackup )

      if ( fdf_get( 'Basis.Contraction.Restart', .false. ) ) then
        call read_coef_rst( )
      else
        call get_initial_guess( )
      endif
      not_inited = .false.

      call xc_functional_switch( .true., XCbackup )
    else
      call reset_minimizer( )
    endif

    adjust_contractions = ( mod( istep, adjust_every ) == 0 )
    if ( istep == 1 ) adjust_contractions = .true.

    call setup_primitive_data( istep, adjust_contractions )

    ! Early return if we do not need to re-calculate
    ! the contraction coefficients.
    if ( .not. adjust_contractions ) then
      call set_contract_iter_count( 0 )
      call siesta_forces( istep )
      return
    endif

    call write_coef_rst( )
  endif

  converged = .false.
  jstep     = 0
  call xc_functional_switch( .false., XCbackup )
  do while ( jstep < max_steps )
    jstep = jstep +1
    call set_contract_iter_count( jstep )

    if ( SIESTA_worker) then
      call siesta_forces( istep )
      call calculate_dEda( istep, jstep )
      call advance_contractions( jstep, converged, jstep == max_steps )
      call write_coef_rst( )
    endif

    if ( converged ) exit
  enddo
  ! This does nothing when not using DIIS or not orthogonalising.
  call coef_diis_end( )
  call orthog_deinit( )

  ! One last step to accomodate H and D, and to calculate forces.
  call xc_functional_switch( .true., XCbackup )
  call set_contract_iter_count( 0 )
  call siesta_forces( istep )
end subroutine siesta_forces_contracted

subroutine xc_functional_switch( restore, XC_bak )
  !! Exchanges the current functional during coefficient optimizations
  !! if using VDW.
  use alloc, only : re_alloc, de_alloc
  use xcmod, only : getXC, setXC

  implicit none
  logical        , intent(in)    :: restore
    !! Indicates whether we restore the original data or make a backup of
    !! the existing data.
  type(XC_data_t), intent(inout) :: XC_bak
    !! Data structure containing density functional information.

  integer :: ifun
  character(len=20), pointer :: ftype2(:), fauth2(:)

  if ( restore ) then
    call setXC( XC_bak%N, XC_bak%ftype, XC_bak%fauth, XC_bak%wx, XC_bak%wc )

    call de_alloc( XC_bak%ftype, 'ftype', 'xc_functional_switch' )
    call de_alloc( XC_bak%fauth, 'fauth', 'xc_functional_switch' )
    call de_alloc( XC_bak%wx   , 'wx'   , 'xc_functional_switch' )
    call de_alloc( XC_bak%wc   , 'wc'   , 'xc_functional_switch' )
  else
    call getXC( XC_bak%N )

    nullify( XC_bak%ftype, XC_bak%fauth, XC_bak%wx, XC_bak%wc )
    call re_alloc( XC_bak%ftype, 1, XC_bak%N, 'ftype', 'xc_functional_switch' )
    call re_alloc( XC_bak%fauth, 1, XC_bak%N, 'fauth', 'xc_functional_switch' )
    call re_alloc( XC_bak%wx   , 1, XC_bak%N, 'wx'   , 'xc_functional_switch' )
    call re_alloc( XC_bak%wc   , 1, XC_bak%N, 'wc'   , 'xc_functional_switch' )

    call getXC( XC_bak%N, XC_bak%ftype, XC_bak%fauth, XC_bak%wx, XC_bak%wc )

    nullify( ftype2, fauth2 )
    call re_alloc( ftype2, 1, XC_bak%N, 'ftype2', 'xc_functional_switch' )
    call re_alloc( fauth2, 1, XC_bak%N, 'fauth2', 'xc_functional_switch' )

    ftype2(:) = XC_bak%ftype(:)
    fauth2(:) = XC_bak%fauth(:)
    do ifun = 1, XC_bak%N
      if ( XC_bak%ftype(ifun) == 'VDW' ) then
        ftype2(ifun) = 'GGA'
        fauth2(ifun) = 'PBE'
      endif
    enddo

    call setXC( XC_bak%N, ftype2, fauth2, XC_bak%wx, XC_bak%wc )
    call de_alloc( ftype2, 'ftype2', 'xc_functional_switch' )
    call de_alloc( fauth2, 'fauth2', 'xc_functional_switch' )
  endif

end subroutine xc_functional_switch


subroutine setup_primitive_data( istep, adjust_conts )
  !! This subroutine sets up the primitive sizes, sparsity arrays, the
  !! overlap matrix and H0 contribution to the Hamiltonian.
  use atomlist          , only : nopr_u, nopr_s, nopr_l, iprimit, lastpr,  &
                                 lastkb, iphkb, rmaxo, no_u, iaorb,        &
                                 in_kb_orb_u_range, superc, lasto, iphorb, &
                                 iaprim, indxupr
  use class_Sparsity    , only : attach, newSparsity
  use class_dSpData1D   , only : val, newdSpData1D
  use class_dSpData2D   , only : val, newdSpData2D
  use class_zSpData2D   , only : val, newzSpData2D
  use contract_basis    , only : maxnMp, numMp, listMptrp, listMp, prim_S_1D, &
                                 prim_Hvkb_1D, prim_Hkin_1D, prim_H_2D,       &
                                 prim_H_so_off_2D, prim_H_so_off, prim_S,     &
                                 prim_Hvkb, prim_Hkin, prim_sparse_pattern,   &
                                 prim_H_so_on, prim_H_so_on_2D
  use contract_hsparse  , only : hsparse_primitive
  use contract_matrix_m , only : setup_contract_matrix
  use contract_predcoef , only : cont_predcoef
  use contract_ortho    , only : doing_orthog, orthogonalize_coefficients
  use contract_SO       , only : spinorb_prim
  use kinefsm_cont_m    , only : kinefsm_primitive
  use m_spin            , only : spin
  use m_supercell       , only : exact_sc_ag
  use nlefsm_primit_m   , only : nlefsm_prim, nlefsm_prim_SO_off
  use overlap_cont_m    , only : overlap_primitive
  use parallel          , only : Node
  use precision         , only : dp
  use siesta_geom       , only : scell, ucell, nsc, na_s, na_u, xa, isa
  use siesta_options    , only : negl, split_sr_so, use_aux_cell
  use sparse_matrices   , only : block_dist

  implicit none
  integer, intent(in) :: istep
    !! Current MD / Structure optimization step.
  logical, intent(in) :: adjust_conts
    !! Indicates whether we are optimizng the contraction coefficents later.

  character(len=256) :: oname
  logical            :: ill_defined

  call timer('setup_prim_data', 1)

  if ( ( istep > 1 ) .and. adjust_conts ) then
    call cont_predcoef( na_u, isa, lasto, iphorb )
    if ( doing_orthog() ) call orthogonalize_coefficients( na_u, isa, .true. )
    if ( node == 0      ) call print_coeffs( 1 )
  endif

  ! We first need to check whether the supercell has changed due to
  ! variable cell runs.
  if ( use_aux_cell ) call exact_sc_ag( negl, ucell, na_u, isa, xa, nsc )
  call superc(ucell, scell, nsc)

  ! Here we set up the main matrix indices arrays.
  nullify( numMp, listMp, listMptrp )
  allocate( numMp(nopr_l), listMptrp(nopr_l) )
  call hsparse_primitive( negl, scell, nsc, na_s, isa, xa, lastpr, iprimit, &
                          in_kb_orb_u_range )

  ! Create a primitive sparsity pattern and allocate
  ! all of the necessary matrices.
  write(oname,"(a,i0)") "Primitive sparsity at step ", istep
  call newSparsity( prim_sparse_pattern, nopr_l, nopr_u, maxnMp, &
                    numMp, listMptrp, listMp, name = oname )
  deallocate( numMp, listMptrp, listMp )
  call attach( prim_sparse_pattern , n_col = numMp, &
               list_ptr = listMptrp, list_col = listMp )

  write(oname,"(a,i0)") "S primitive at step ", istep
  call newdSpData1D( prim_sparse_pattern, block_dist, prim_S_1D, &
                     name = oname )
  write(oname,"(a,i0)") "Hkin primitive at step ", istep
  call newdSpData1D( prim_sparse_pattern, block_dist, prim_Hkin_1D, &
                     name = oname )
  write(oname,"(a,i0)") "Hvkb primitive at step ", istep
  call newdSpData1D( prim_sparse_pattern, block_dist, prim_Hvkb_1D, &
                     name = oname )

  write(oname,"(a,i0)") "H primitive at step ", istep
  call newdSpData2D( prim_sparse_pattern, spin%H, block_dist, &
                     prim_H_2D, name = oname )

  ! We calculate first the overlap and then H0 components.
  prim_S    => val( prim_S_1D )
  prim_S(:) = 0.0_dp
  call overlap_primitive( na_u, na_s, isa, scell, xa, rmaxo, nopr_s, iprimit, &
                          lastpr, maxnMp, numMp, listMptrp, listMp, prim_S )

  prim_Hkin    => val( prim_Hkin_1D )
  prim_Hkin(:) = 0.0_dp
  call kinefsm_primitive( na_u, na_s, nopr_s, scell, xa, rmaxo, maxnMp, lastpr,&
                          iprimit, isa, numMp, listMptrp, listMp, prim_Hkin )

  prim_Hvkb    => val( prim_Hvkb_1D )
  prim_Hvkb(:) = 0.0_dp
  if ( .not. spin%SO_offsite ) then
    call nlefsm_prim( scell, na_u, na_s, isa, xa, maxnMp, lastkb, lastpr, &
                      iphKB, iprimit, numMp, listMptrp, listMp, prim_Hvkb )
  else
    write(oname,"(a,i0)") "H_SO_off primitive at step ", istep
    call newzSpData2D( prim_sparse_pattern, 4, block_dist, &
                       prim_H_so_off_2D, name = oname )

    prim_H_so_off => val(prim_H_so_off_2D)
    prim_H_so_off = cmplx(0._dp, 0._dp, dp)
    call nlefsm_prim_SO_off( scell, na_u, na_s, isa, xa, maxnMp, lastkb, &
                             lastpr, iphKB, iprimit, numMp, listMptrp,   &
                             listMp, prim_Hvkb, prim_H_so_off, ill_defined )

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

  if ( spin%SO_onsite ) then
    write(oname,"(a,i0)") "H_so_on primitive at step ", istep
    call newdSpData2D( prim_sparse_pattern, spin%H-2, block_dist, &
                       prim_H_so_on_2D, name = oname )

    prim_H_so_on => val( prim_H_so_on_2D )
    prim_H_so_on(:,:) = 0.0_dp
    call spinorb_prim( nopr_u, nopr_l, iaprim, iprimit, isa, indxupr, &
                       maxnMp, numMp, listMptrp, listMp, prim_H_so_on )
  endif

  ! We could now have the following situation: the basis orbitals may not
  ! be orthogonal; as such we need to renormalize the contraction coefficients
  call setup_contract_matrix( na_u  , nopr_u, no_u  , iaorb     , &
                              lastpr, numMp , listMp, listMptrp )

  call timer('setup_prim_data', 2)
end subroutine setup_primitive_data

subroutine calculate_dEda( istep, cont_step )
  !! This subroutine adds SCF terms to the primitive Hamiltonian and
  !! calculates derivatives.
  use atomlist        , only : iaprim, iprimit, iaorb, iphorb, nopr_s,   &
                               nopr_u, nopr_l, no_u, no_l, no_s, lastpr, &
                               lasto, indxua
  use class_dSpData1D , only : val
  use class_dSpData2D , only : val
  use contract_basis  , only : numMp, listMptrp, listMp, maxnMp, &
                               prim_H_2D, prim_H, prim_Hkin,     &
                               prim_Hvkb, prim_S
  use contract_basis_c, only : bcast_derivs, get_total_coefs
  use contract_diis   , only : do_coef_diis
  use contract_dEda   , only : setup_dEda_comm, add_dEda, reset_dEda, &
                               add_precond_linear
  use contract_opt    , only : needs_preconditioner, LinearPrec
  use dftu_prim       , only : hubbard_prim
  use dhscf_primit_m  , only : dhscf_primit_init, dhscf_primit
  use m_ntm           , only : ntm
  use m_spin          , only : spin
  use precision       , only : dp
  use siesta_geom     , only : isa, na_s, na_u, xa, scell
  use siesta_options  , only : mix_charge
  use sparse_matrices , only : listh, listhptr, numh, maxnh, Dscf, Escf

  implicit none
  integer, intent(in) :: istep
    !! Current MD / Structure optimization step.
  integer, intent(in) :: cont_step
    !! Current contraction coefficient optimization step.

  logical :: use_rhog
  integer :: io, ipr

  call timer('calculate_dEda', 1)

  if ( cont_step < 2 ) &
      call dhscf_primit_init( nopr_u, numMp, listMptrp, listMp )

  use_rhog = ( (istep > 1) .and. mix_charge )

  prim_H  => val( prim_H_2D  )
  do ipr = 1, spin%spinor
!$OMP do
    do io = 1, maxnMp
      prim_H(io, ipr) = prim_Hvkb(io) + prim_Hkin(io)
    end do
!$OMP end do nowait
  end do

  call dhscf_primit( spin%Grid, no_s, iaorb, iphorb, no_l, no_u, nopr_s,     &
                     iaprim, iprimit, nopr_l, nopr_u, na_u, na_s, isa, xa,   &
                     ntm, maxnh, numh, listhptr, listh, Dscf, maxnMp, numMp, &
                     listMptrp, listMp, prim_H, use_rhog )

  call hubbard_prim( scell, na_u, na_s, isa, xa, indxua, maxnMp, lastpr,   &
                     iprimit, nopr_l, numMp, listMptrp, listMp, spin%Grid, &
                     prim_H )
  ! We have now constructed the entire primitive Hamiltonian. We can now use
  ! both this, the overlap matrix, the density matrix and the energy density
  ! matrix to construct the coefficient derivatives.
  call reset_dEda(na_u, isa)
  call setup_dEda_comm( na_u , nopr_u, no_u , iaprim   , &
                        lasto, numh  , listh, listhptr )

  ! Calculate the derivatives from: rho * H - Erho * S
  call add_dEda( maxnh,  numh,  listhptr,  listh, maxnMp, numMp, listMptrp,  &
                 listMp, lastpr, iaorb, iphorb, iprimit, no_u, na_s, nopr_s, &
                 spin%spinor, prim_H, Dscf, prim_S, Escf )

  if ( ( .not. do_coef_diis() ) .and. needs_preconditioner() ) then
    call add_precond_linear( maxnh,  numh,  listhptr,  listh, maxnMp, numMp,   &
                             listMptrp, listMp, lastpr, iaorb, iphorb, iprimit,&
                             no_u, na_s, spin%spinor, prim_H, Dscf, prim_S,    &
                             Escf, get_total_coefs(), LinearPrec )
  endif

  call timer('bcast_derivs', 1)
  call bcast_derivs()
  call timer('bcast_derivs', 2)
  call timer('calculate_dEda', 2)
end subroutine calculate_dEda

subroutine advance_contractions( cont_step, isConverged, isLastStep )
  !! This subroutine advances the contraction coefficients using the
  !! calculated derivatives and the optimization routines.
  use atmfuncs        , only : nofis, noprims
  use contract_basis  , only : coef_tol, rms_derivs
  use contract_diis   , only : coef_diis_advance, do_coef_diis
  use contract_opt    , only : advance_coefficients
  use contract_ortho  , only : doing_orthog, orthogonalize_coefficients
  use m_energies      , only : Etot
  use parallel        , only : Node
  use precision       , only : dp
  use siesta_geom     , only : isa, na_u
  use units           , only : eV

  implicit none
  integer, intent(in)    :: cont_step
    !! Current contraction coefficient optimization step.
  logical, intent(in)    :: isLastStep
    !! Check if we are in the last contraction coefficient optimization step.
  logical, intent(inout) :: isConverged
    !! Returns wheter the contraction coefficents are converged or not.

  integer  :: max_deriv_idx(3)
  logical  :: linmin
  real(dp) :: deriv_sum, max_deriv

  call rms_derivs( deriv_sum, max_deriv, max_deriv_idx )

  isConverged = .false.
  linMin      = .false.
  if ( max_deriv < coef_tol ) then
    isConverged = .true.
  else
    if (.not. do_coef_diis() ) then
      call advance_coefficients( na_u, isa, linmin, max_deriv )
    else ! Coefficient DIIS is experimental and not really recommended.
      call coef_diis_advance( )
    endif
    if ( doing_orthog( cont_step ) ) &
      call orthogonalize_coefficients( na_u, isa, .true. )
  endif

  if ( ( node == 0 ) ) then
    write(*,*) ""
    write(*,'(A)') "Basis Contraction Convergence Information "
    if ( linmin .and. .not. isConverged ) then
      write(*,'(1x,A8,I4,3x,A51)') "Step no.", cont_step, &
                  " - LinMin-only step. No descent direction computed."
    else
      write(*,'(1x,A8,I4)') "Step no.", cont_step
    endif
    write(*,'(3x,A14,F14.7,3x,A18,F14.7)') "Energy (eV) = ", Etot / eV, &
                                           "Grad. threshold = ", coef_tol
    write(*,'(3x,A13,1x,F14.7,3x,A13,5x,F14.7)') "Avg. Grad. = ", deriv_sum, &
                                                 "Max. Grad. = ", max_deriv

    if ( max_deriv_idx(1) > 0 ) &
      write(*,'(3x,A9,I5,3x,A9,I2,3x,A11,I3)') "In atom: ", max_deriv_idx(1), &
              "Orbital: ", max_deriv_idx(2), "Primitive :", max_deriv_idx(3)
    if ( isConverged ) then
      write(*,'(1x,A53,I4,A7)') &
        "Contraction coefficients converged successfully after ", cont_step, &
        " steps."
      call print_coeffs(2)
    else if ( isLastStep ) then
      write(*,'(A)') &
        "Contraction coefficients not converged after reaching maximum steps."
      call print_coeffs(2)
    else
      if ( print_all_steps ) call print_coeffs()
    endif
  endif
end subroutine advance_contractions

subroutine print_coeffs( header )
  !! Prints coefficients to output.
  use atmfuncs      , only : nofis, noprims
  use contract_basis, only : cont_deriv, cont_coef
  use siesta_geom   , only : isa, na_u

  implicit none
  integer, intent(in), optional :: header
    !! Indicates the type of header we should print.
  integer :: ia, is, io, ipr, ihead
  character(len=30) :: wfmt

  if ( .not. print_coef ) return

  ihead = 0
  if ( present(header) ) ihead = header
  write(*,*) ""
  select case ( ihead )
  case ( 1 )
    write(*,'(A)') " Starting Contraction Coefficients"
  case ( 2 )
    write(*,'(A)') " Final Contraction Coefficients"
  case default
    write(*,'(A)') " Current Contraction Coefficients"
  end select

  write(*,'(A)') " Atom   Orb.   Primit.   Coefficient "
  wfmt = '(i5,4x,i2,5x,i3,2x,F14.7)'
  do ia = 1, na_u
    is = isa(ia)
    do io = 1, nofis(is)
      do ipr = 1, noprims(is)
        write(*,wfmt) ia, io, ipr, cont_coef( ia, io, ipr )
      enddo
    enddo
  enddo

  ! We never print derivatives before the first step.
  if ( ( .not. print_deriv ) .or. ( ihead /= 0 ) ) return
  write(*,*) ""
  write(*,'(A)') "Current dEda Gradient"
  write(*,'(A)') " Atom   Orb.   Primit.   Derivative "
  wfmt = '(i5,4x,i2,5x,i3,2x,F14.7)'
  do ia = 1, na_u
    is = isa(ia)
    do io = 1, nofis(is)
      do ipr = 1, noprims(is)
        write(*,wfmt) ia, io, ipr, cont_deriv( ia, io, ipr )
      enddo
    enddo
  enddo
end subroutine print_coeffs

subroutine write_coef_rst( )
  !! Writes contraction coefficient restart.
  use atmfuncs      , only : nofis, noprims
  use contract_basis, only : cont_coef
  use m_io          , only : io_assign, io_close
  use siesta_geom   , only : isa, na_u
  implicit none
  integer :: ia, is, io, ipr, funit
  character(len=30) :: wfmt

  call io_assign( funit )
  open( unit = funit, file = 'coef.rst' )

  wfmt = '(F14.7)'
  do ia = 1, na_u
    is = isa(ia)
    do io = 1, nofis(is)
      do ipr = 1, noprims(is)
        write( funit, wfmt ) cont_coef( ia, io, ipr )
      enddo
    enddo
  enddo
  call io_close( funit )
end subroutine write_coef_rst

subroutine read_coef_rst( )
  !! Reads a contraction coefficient restart.
  use atmfuncs      , only : nofis, noprims
  use contract_basis, only : set_coef
  use m_io          , only : io_assign, io_close
  use precision     , only : dp
  use siesta_geom   , only : isa, na_u
  implicit none
  integer  :: ia, is, io, ipr, funit
  real(dp) :: coef

  call io_assign( funit )
  open( unit = funit, file = 'coef.rst' )
  do ia = 1, na_u
    is = isa(ia)
    do io = 1, nofis(is)
      do ipr = 1, noprims(is)
        read( funit, * ) coef
        call set_coef( ia, io, ipr, coef )
      enddo
    enddo
  enddo
  call io_close( funit )
end subroutine read_coef_rst

end module cont_siesta_forces_m

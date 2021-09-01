!
! Copyright (C) 1996-2016       The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
module m_contract_end
  ! This module contains a single subroutines that calls all of the
  ! de-initialisers related with the orbital contraction scheme.
  implicit none
  public :: contractions_end

contains

  subroutine contractions_end()
    use contract_basis     , only : destroy_contractions, doing_contractions
    use contract_basis_c   , only : destroy_contractions_c
    use m_contract_comm    , only : destroy_primitive_comm
    use m_contract_comm_orb, only : destroy_orb_comm
    use m_contract_opt     , only : cont_minimizer_end
    use m_contract_pred    , only : predcoef_finalize
    use meshdscf_prim      , only : resetDscfPointers_pr
    implicit none

    call cont_minimizer_end( )
    call destroy_contractions( )
    call destroy_contractions_c( )
    call destroy_orb_comm( )
    call destroy_primitive_comm( )
    call predcoef_finalize( )
    call resetDscfPointers_pr( )
  end subroutine contractions_end
end module m_contract_end
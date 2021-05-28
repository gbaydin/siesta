!
! Copyright (C) 1996-2016	The SIESTA group
!  This file is distributed under the terms of the
!  GNU General Public License: see COPYING in the top directory
!  or http://www.gnu.org/copyleft/gpl.txt.
! See Docs/Contributors.txt for a list of contributors.
!
      subroutine rhooda( no, np, Datm, rhoatm, iaorb, iphorb, isa )
C ********************************************************************
C Finds the Harris density at the mesh points from the atomic
C occupations.
C Written by P.Ordejon and J.M.Soler. May'95.
C Inverted so that grid points are the outer loop, J.D. Gale, Jan'99
C *********************** InpUT **************************************
C integer no              : Number of basis orbitals
C integer np              : Number of mesh points
C real*8  Datm(no)        : Occupations of basis orbitals in free atom
C integer iaorb(*)        : Pointer to atom to which orbital belongs
C integer iphorb(*)       : Orbital index within each atom
C integer isa(*)          : Species index of all atoms
C *********************** OUTPUT **************************************
C real    rhoatm(nsp,np)  : Harris (sum of atoms) density at mesh points
C *********************************************************************
C
C  Modules
C
      use precision, only: dp, grid_p

      use atmfuncs, only: rcut, phiatm
      use atomlist, only: indxuo, indxupr, iaprim, iprimit
      use mesh,     only: nsp, dxa, xdop, xdsp
      use meshphi
      use contract_basis, only: doing_contractions, rcut_contracted,
     &                          phiatm_contracted
C
      implicit none

      integer, intent(in)       ::    no, np
      integer, intent(in)       ::    iaorb(*), iphorb(*), isa(*)
      real(grid_p), intent(out) ::    rhoatm(nsp,np)
      real(dp), intent(in)      ::    Datm(*)

      real(dp)     :: phip

      integer      ::  i, ip, isp, iu, kn, iop, is, iphi, ia, ix
      real(dp)     ::  Ci, gradCi(3), r2o, r2sp, dxsp(3)

#ifdef DEBUG
      call write_debug( '      Pre rhooda' )
#endif
      if ( .not. doing_contractions() ) then
C  Loop on mesh points
      do ip = 1,np

C  Initialise rhoatm
        do isp = 1, nsp
          rhoatm(isp,ip) = 0.0_grid_p
        enddo

C  Loop on orbitals of mesh point
        do kn = 1+endpht(ip-1), endpht(ip)
          i = lstpht(kn)
          iu = indxuo(i)

          if (DirectPhi) then
C  Generate phi value and loop on subpoints
            iphi = iphorb(i)
            ia = iaorb(i)
            is = isa(ia)
            iop = listp2(kn)
            r2o = rcut(is,iphi)**2

            do isp = 1,nsp
              do ix = 1,3
                dxsp(ix) = xdop(ix,iop) + xdsp(ix,isp) - dxa(ix,ia)
              enddo
              r2sp = dxsp(1)**2 + dxsp(2)**2 + dxsp(3)**2
              if (r2sp.lt.r2o) then
                call phiatm( is, iphi, dxsp, phip, gradCi )
                Ci = phip
                rhoatm(isp,ip) = rhoatm(isp,ip) + Datm(iu) * Ci * Ci
              endif
            enddo
          else
C  Loop on sub-points
            do isp = 1,nsp
              Ci = phi(isp,kn)
              rhoatm(isp,ip) = rhoatm(isp,ip) + Datm(iu) * Ci * Ci
            enddo
          endif
        enddo
      enddo

      else ! i.e., if we are doing contractions.
        do ip = 1, np ! Loop over mesh points
          do isp = 1, nsp
            rhoatm(isp,ip) = 0.0_grid_p
          enddo

          ! Loop on orbitals of mesh point
          do kn = endphtpr(ip-1) +1, endphtpr(ip)
            i  = lstphtpr(kn)
            iu = indxupr(i)

            if ( DirectPhi ) then
              ! Generate phi value and loop on subpoints
              iphi = iprimit(i)
              ia   = iaprim(i)
              is   = isa(ia)
              iop  = listp2pr(kn)
              r2o  = rcut(is,iphi)**2

              do isp = 1,nsp
                do ix = 1,3
                  dxsp(ix) = xdop(ix,iop) + xdsp(ix,isp) - dxa(ix,ia)
                enddo
                r2sp = dxsp(1)**2 + dxsp(2)**2 + dxsp(3)**2

                if ( r2sp < r2o ) then
                  call phiatm( is, iphi, dxsp, phip, gradCi )
                  Ci = phip
                  rhoatm(isp,ip) = rhoatm(isp,ip) + Datm(iu) * Ci * Ci
                endif
              enddo
            else

              ! Loop on sub-points
              do isp = 1, nsp
                Ci = prim(isp,kn)
                rhoatm(isp,ip) = rhoatm(isp,ip) + Datm(iu) * Ci * Ci
              enddo
            endif
          enddo
        enddo
      endif

#ifdef DEBUG
      call write_debug( '      POS rhooda' )
#endif
      end subroutine rhooda

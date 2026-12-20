! Molecular Orbital PACkage (MOPAC)
! Copyright 2021 Virginia Polytechnic Institute and State University
!
! Licensed under the Apache License, Version 2.0 (the "License");
! you may not use this file except in compliance with the License.
! You may obtain a copy of the License at
!
!    http://www.apache.org/licenses/LICENSE-2.0
!
! Unless required by applicable law or agreed to in writing, software
! distributed under the License is distributed on an "AS IS" BASIS,
! WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
! See the License for the specific language governing permissions and
! limitations under the License.

      subroutine jcarin(xparam, step, preci, b, ncol, il, iu)
!-----------------------------------------------
!   M o d u l e s
!-----------------------------------------------
      use molkst_C, only : numat, nvar, ndep, id, l1u, l2u, l3u, l123, &
      natoms
      use common_arrays_C, only : geo, coord, loc, tvec
!***********************************************************************
!-----------------------------------------------
!   I n t e r f a c e   B l o c k s
!-----------------------------------------------
      implicit none
!-----------------------------------------------
!   G l o b a l   P a r a m e t e r s
!-----------------------------------------------

!-----------------------------------------------
!   D u m m y   A r g u m e n t s
!-----------------------------------------------
      integer , intent(out) :: ncol
      integer , intent(in) :: il
      integer , intent(in) :: iu
      double precision , intent(in) :: step
      logical , intent(in) :: preci
      double precision , intent(in) :: xparam(3*natoms)
      double precision , intent(inout) :: b(iu - il + 1,3*numat*l123)
!-----------------------------------------------
!   L o c a l   P a r a m e t e r s
!-----------------------------------------------
!-----------------------------------------------
!   L o c a l   V a r i a b l e s
!-----------------------------------------------
      integer :: ivar, jvar, j, ij, ii, im, jl, kl, j1, j2
      double precision, dimension(:), allocatable :: coold
!-----------------------------------------------
!     JACOBIAN dCARTESIAN/dINTERNAL, WORKED OUT BY FINITE DIFFERENCE.
!  INPUT
!     XPARAM(*) : INTERNAL COORDINATES
!     STEP      : STEP SIZE FOR FINITE DIFFERENCE METHOD
!     PRECI     : .TRUE. IF 2-POINTS FINITE DIFFERENCES TO BE USED,
!                 .FALSE. OTHERWISE.
!  OUTPUT
!     B(NVAR,NCOL) : JACOBIAN, STEP TIME TOO LARGE.
!
!
       ncol = 3*numat*l123
       allocate(coold(3*numat*l123))
!
!     INTERNAL OF CENTRAL POINT
      do ivar = 1, nvar
        geo(loc(2,ivar),loc(1,ivar)) = xparam(ivar)
      end do
!
      if (id == 0) then
!
!        MOLECULAR SYSTEM
!        ----------------
        jvar = 0
        do ivar = il, iu
          jvar = jvar + 1
!        STEP FORWARD
          geo(loc(2,ivar),loc(1,ivar)) = xparam(ivar) + step
          if (ndep /= 0) call symtry
          call gmetry (geo, coord)
          j = 0
          do j1 = 1, numat
            do j2 = 1, 3
              j = j + 1
              b(jvar, j) = coord(j2, j1)
            end do
          end do
          geo(loc(2,ivar),loc(1,ivar)) = xparam(ivar)
        end do
        if (preci) then
          jvar = 0
          do ivar = il, iu
            jvar = jvar + 1
!           STEP BACKWARD
            geo(loc(2,ivar),loc(1,ivar)) = xparam(ivar) - step
            if (ndep /= 0) call symtry
            call gmetry (geo, coord)
            j = 0
            do j1 = 1, numat
              do j2 = 1, 3
                j = j + 1
                b(jvar, j) = b(jvar, j) - coord(j2, j1)
              end do
            end do
            geo(loc(2, ivar), loc(1, ivar)) = xparam(ivar)
          end do
        else
!           CENTRAL POINT
          if (ndep /= 0) call symtry
          call gmetry (geo, coord)
          jvar = 0
          do ivar = il, iu
            jvar = jvar + 1
            j = 0
            do j1 = 1, numat
              do j2 = 1, 3
                j = j + 1
                b(jvar, j) = b(jvar, j) - coord(j2, j1)
              end do
            end do
          end do
        end if
      else
!
!        SOLID STATE
!        -----------
        jvar = 0
        do ivar = il, iu
          jvar = jvar + 1
!        STEP FORWARD
          geo(loc(2,ivar),loc(1,ivar)) = xparam(ivar) + step
          if (ndep /= 0) call symtry
          call gmetry (geo, coord)
          ij = 0
          do ii = 1, numat
            do im = -l1u, l1u
              do jl = -l2u, l2u
                do kl = -l3u, l3u
                  b(jvar,ij+1:3+ij) = coord(:,ii) + tvec(:,1)*im + tvec(:,2)*jl + tvec(:,3)*kl
                  ij = 3 + ij
                end do
              end do
            end do
          end do
          geo(loc(2,ivar),loc(1,ivar)) = xparam(ivar)
        end do
        if (preci) then
          jvar = 0
          do ivar = il, iu
            jvar = jvar + 1
!           STEP BACKWARD
            geo(loc(2,ivar),loc(1,ivar)) = xparam(ivar) - step
            if (ndep /= 0) call symtry
            call gmetry (geo, coord)
            ij = 0
            do ii = 1, numat
              do im = -l1u, l1u
                do jl = -l2u, l2u
                  do kl = -l3u, l3u
                    b(jvar,ij+1:3+ij) = b(jvar,ij+1:3+ij) - &
                    coord(:,ii) - tvec(:,1)*im - tvec(:,2)*jl - tvec(:,3)*kl
                    ij = 3 + ij
                  end do
                end do
              end do
            end do
            geo(loc(2,ivar),loc(1,ivar)) = xparam(ivar)
          end do
        else
!           CENTRAL POINT
          if (ndep /= 0) call symtry
          call gmetry (geo, coord)
          ij = 0
          do ii = 1, numat
            do im = -l1u, l1u
              do jl = -l2u, l2u
                do kl = -l3u, l3u
                  ij = ij + 1
                  coold(3*ij - 2) = coord(1,ii) + tvec(1,1)*im + tvec(1,2)*jl + tvec(1,3)*kl
                  coold(3*ij - 1) = coord(2,ii) + tvec(2,1)*im + tvec(2,2)*jl + tvec(2,3)*kl
                  coold(3*ij - 0) = coord(3,ii) + tvec(3,1)*im + tvec(3,2)*jl + tvec(3,3)*kl
                end do
              end do
            end do
          end do
          jvar = 0
          do ivar = il, iu
            jvar = jvar + 1
            b(jvar,:ncol) = b(jvar,:ncol) - coold(:ncol)
          end do
        end if
      end if
      return
      end subroutine jcarin
      logical function jcarin_sparse (xparam, step, preci, dxyz, gradnt, b)
!
!  Fast path for the loop in DERIV that turns the Cartesian gradient DXYZ into
!  the gradient GRADNT with respect to the optimized variables.  The general
!  path (JCARIN + MXM) builds, for each variable, the change in every
!  Cartesian coordinate (and periodic image) by finite difference.  That costs
!  nvar*3*numat*l123 work and memory traffic, which for a few thousand atoms
!  takes longer than the SCF.
!
!  When every real atom is given in Cartesian coordinates (no internal
!  coordinates, no dummy atoms, no symmetry, no reaction path), moving one
!  Cartesian coordinate of atom a changes only that coordinate of atom a and
!  of its images; every other element of the finite-difference row is exactly
!  zero.  Here only the non-zero elements are formed, with the same arithmetic
!  as JCARIN.  For molecules the result is identical to the general path; for
!  solids the (l123) image terms are summed in column order, so the result can
!  differ from the BLAS sum in the last bit.  Variables of translation vectors
!  still use the general path.
!
!  With PRECISE (central differences) for solids, JCARIN forms each element as
!  (x+step + T.n) - x-step - T.n, which leaves rounding residues of about
!  1.d-14 A in the columns of atoms that did not move; divided by 2*step they
!  add noise to the gradient.  Here the image terms are differenced as
!  (x+step + T.n) - (x-step + T.n), so the unmoved columns are exactly zero and
!  only that noise differs.  (The general path for a large solid is serial and
!  of order N**2: 3.6 hours for 50,000 atoms.)
!
!  Returns .false. (and does nothing) if the fast path does not apply.
!
      use molkst_C, only : numat, nvar, ndep, natoms, id, l1u, l2u, l3u, l123, &
        step_rp => step
      use common_arrays_C, only : labels, na, loc, tvec, coord
      implicit none
      double precision, intent(in) :: xparam(*), step, dxyz(*)
      logical, intent(in) :: preci
      double precision, intent(inout) :: gradnt(*), b(*)
      integer :: i, ivar, a, c, n, im, jl, kl, ncol
      double precision :: xv, xp, xm, p, q, sum
      jcarin_sparse = .false.
      if (ndep /= 0 .or. Abs(step_rp) > 1.d-4) return
      do i = 1, natoms
        if (labels(i) == 99) return
        if (i <= numat) then
          if (labels(i) == 107 .or. na(i) /= 0) return
        else
          if (labels(i) /= 107) return
        end if
      end do
      jcarin_sparse = .true.
      ncol = 3*numat*l123
      do ivar = 1, nvar
        a = loc(1,ivar)
        c = loc(2,ivar)
        if (a > numat) then
          call jcarin (xparam, step, preci, b, ncol, ivar, ivar)
          call mxm (b, 1, dxyz, ncol, gradnt(ivar), 1)
        else if (id == 0) then
          xv = xparam(ivar)
          xp = xv + step
          if (preci) then
            xm = xv - step
            gradnt(ivar) = (xp - xm)*dxyz(3*(a - 1) + c)
          else
            gradnt(ivar) = (xp - xv)*dxyz(3*(a - 1) + c)
          end if
        else
          xv = xparam(ivar)
          xp = xv + step
          if (preci) then
            xm = xv - step
          else
            xm = xv
          end if
          sum = 0.d0
          n = 0
          do im = -l1u, l1u
            do jl = -l2u, l2u
              do kl = -l3u, l3u
                n = n + 1
                p = xp + tvec(c,1)*im + tvec(c,2)*jl + tvec(c,3)*kl
                q = xm + tvec(c,1)*im + tvec(c,2)*jl + tvec(c,3)*kl
                sum = sum + (p - q)*dxyz(3*((a - 1)*l123 + n - 1) + c)
              end do
            end do
          end do
          gradnt(ivar) = sum
        end if
      end do
!
!  JCARIN leaves COORD as it was after its last GMETRY call: with PRECISE that
!  is the geometry with the last variable displaced by -step.
!
      if (preci) then
        if (loc(1,nvar) <= numat) coord(loc(2,nvar), loc(1,nvar)) = xparam(nvar) - step
      end if
      end function jcarin_sparse

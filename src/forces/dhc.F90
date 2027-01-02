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

subroutine dhc (p, pa, pb, xi, nat, if, il, jf, jl, dener, mode, exchange)
!
!  exchange: in solids, 1 if this image of the second atom is the one nearest
!            the first atom, otherwise 0 (with KPOINTS, 1/n for each of n images at
!            the same distance, see KPOINTS_WEIGHTS).  SOLROT puts the exchange ("K") integrals of only that
!            image into the energy, so only that image may contribute them here.
!            MOZYME keeps the older rule (exchange only where W(1) > 4 eV): with the
!            nearest-image rule its finite-difference check gets worse, so the
!            MOZYME far-pair exchange gradient needs its own investigation.
!
    use molkst_C, only : numcal, cutofp, id, uhf, clower, mozyme
    implicit none
    integer, intent (in) :: if, il, jf, jl, mode
    double precision, intent (in) :: exchange
    double precision, intent (out) :: dener
    integer, dimension (2), intent (in) :: nat
    double precision, dimension (*), intent (in) :: p, pa, pb
    double precision, dimension (3, 2), intent (in) :: xi
    logical, save :: ignor1, ignor2, lpoint, cutoff
    integer, save :: icalcn = 0
    double precision, save :: cutof
    integer :: ic
    integer :: i, i1, i2, ia, ii, j, j1, ja, jc, jj, k, kr, linear, ni, nj
    double precision :: ee, enuclr_loc, rij
    integer, dimension (2) :: nfirst_loc, nlast_loc
    double precision, dimension (45) :: e1b = 0.d0, e2a = 0.d0
    double precision, dimension (171) :: f, h
    double precision, dimension (9, 9) :: shmat
    double precision, dimension (2026), save :: w = 0.d0, wk = 0.d0
    ! one copy of the saved state per OpenMP thread (dcart calls dhc in parallel)
!$omp threadprivate (ignor1, ignor2, lpoint, cutoff, icalcn, cutof, w, wk, e1b, e2a)
    double precision, external :: helect
    if (icalcn /= numcal) then
      !
      !  Switch to point charges for separations of more than 14 Angstroms
      !  (This is related to FACT in subroutine REPPD)
      !
      cutof = clower**2
      lpoint = .false.
      icalcn = numcal
      ignor1 = .false.
      ignor2 = .false.
    end if
    rij = (xi(1, 1)-xi(1, 2)) ** 2 + (xi(2, 1)-xi(2, 2)) ** 2 &
         & + (xi(3, 1)-xi(3, 2)) ** 2
    if (mode == 1 .and. id /= 0) then
      ignor1 = (rij > 225.d0)  ! Ignore overlaps involving atoms separated by more than 15 A.
      ignor2 = (rij >(4.d0/3.d0*cutofp)**2)
      if (ignor1 .and. ignor2) then
        dener = 0.d0
        return
      end if
    end if
    if (mode == 2 .and. id /= 0 .and. ignor2 .and. ignor1) then
      dener = 0.d0
      return
    end if
    nfirst_loc(1) = 1
    nlast_loc(1) = il - if + 1
    nfirst_loc(2) = nlast_loc(1) + 1
    nlast_loc(2) = nfirst_loc(2) + jl - jf
    linear = (nlast_loc(2)*(nlast_loc(2)+1)) / 2
    do i = 1, linear
      f(i) = 0.d0
      h(i) = 0.0d00
    end do
    kr = 0
    ia = nfirst_loc(2)
    ic = nlast_loc(2)
    ja = nfirst_loc(1)
    jc = nlast_loc(1)
    j = 1
    i = 2
    nj = nat(1)
    ni = nat(2)
    if ( .not. ignor1) then
      !
      !   Evaluate the one-electron term
      !
      call h1elec (nj, ni, xi(1, 1), xi(1, 2), shmat)
      if (nat(1) == 102 .or. nat(2) == 102) then
        k = (ic*(ic+1)) / 2
        h(1:k) = 0.d0
      else
        j1 = 0
        do j = ia, ic
          jj = j * (j-1) / 2
          j1 = j1 + 1
          i1 = 0
          do i = ja, jc
            jj = jj + 1
            i1 = i1 + 1
            h(jj) = shmat(i1, j1)
            f(jj) = shmat(i1, j1)
          end do
        end do
      end if
    end if
    if ( .not. ignor2) then
      !
      !   Evaluate the two-electron term
      !
      if (id > 0) then
        if (mode == 1) then
          lpoint = (rij > cutof)
        end if
      end if
      if (lpoint) then
        rij = sqrt(rij)
        call point (rij, ni, nj, w, kr, e2a, e1b, enuclr_loc)
      else
        kr = 1
        call rotate (ni, nj, xi(1, 2), xi(1, 1), w, kr, e2a, e1b, &
       & enuclr_loc)
      end if
      if (id /= 0) then
        do i = 1, kr - 1
          wk(i) = w(i)
        end do
        if (mode == 1) then
          if (mozyme) then
            cutoff = (w(1) < 4.d0)
          else
            cutoff = (exchange <= 0.d0)
          end if
        end if
        if (cutoff) then
          do i = 1, kr - 1
            wk(i) = 0.d0
          end do
        else if (.not. mozyme .and. exchange < 1.d0) then
          wk(:kr - 1) = wk(:kr - 1)*exchange
        end if
      end if
      !
      !    * ENUCLR IS SUMMED OVER CORE-CORE REPULSION INTEGRALS.
      !
      i2 = 0
      do i1 = ja, jc
        ii = i1 * (i1-1) / 2 + ja - 1
        do j1 = ja, i1
          ii = ii + 1
          i2 = i2 + 1
          h(ii) = h(ii) + e1b(i2)
          f(ii) = f(ii) + e1b(i2)
        end do
      end do
      i2 = 0
      do i1 = ia, ic
        ii = i1 * (i1-1) / 2 + ia - 1
        do j1 = ia, i1
          ii = ii + 1
          i2 = i2 + 1
          h(ii) = h(ii) + e2a(i2)
          f(ii) = f(ii) + e2a(i2)
        end do
      end do
      i = -2
      call fock2 (f, p, pa, w, w, wk, i, nfirst_loc, nlast_loc, 1)
    else
      enuclr_loc = 0.d0
    end if
    ee = helect (nlast_loc(2), pa, h, f)
    if (uhf) then
      do i = 1, linear
        f(i) = h(i)
      end do
      i = -2
      call fock2 (f, p, pb, w, w, wk, i, nfirst_loc, nlast_loc, 1)
      ee = ee + helect (nlast_loc(2), pb, h, f)
    else
      ee = ee * 2.d0
    end if
    dener = ee + enuclr_loc
end subroutine dhc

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

subroutine fock2z (f, q, qe, wj, wk, ptot2, mode, ione)
    use molkst_C, only: numat, mpack
    use MOZYME_C, only: lijbo, iorbs, kopt
    use common_arrays_C, only: coordinates => coord, p, nat, ifact
    implicit none
    integer, intent (in) :: ione, mode
    double precision :: f(mpack)
    double precision, dimension (numat), intent (out) :: q, qe
    double precision, dimension (*), intent (in) :: wj, wk
    double precision, dimension (numat, 81), intent (out) :: ptot2
      if (lijbo) then
      call fz2n (f, p, iorbs, nat, ifact, q, qe, wj, wk, ptot2, mode, &
           & kopt, ione, coordinates)
    else
      call fz2 (f, p, iorbs, nat, ifact, q, qe, wj, wk, ptot2, mode, &
           & kopt, ione, coordinates)
    end if
end subroutine fock2z
!
subroutine fz2 (f, ptot, iorbs, nat, ifact, q, qe, wj, wk, ptot2, mode, kopt, &
     & ione, coord)
    use molkst_C, only: numat, norbs, mpack, numcal, l_feather, l_ewald, n_omp_blocks
    use cosmo_C, only : useps
    use parameters_C, only: am, dd, ad, tore
    use funcon_C, only: ev, a0
    use MOZYME_C, only : direct, semidr
!$  use omp_lib
    implicit none
   !***********************************************************************
   !
   ! FOCK2 FORMS THE TWO-ELECTRON TWO-CENTER REPULSION PART OF THE FOCK
   ! MATRIX
   ! ON INPUT  PTOT = TOTAL DENSITY MATRIX.
   !           W    = TWO-ELECTRON INTEGRAL MATRIX.
   !
   !  ON OUTPUT F   = PARTIAL FOCK MATRIX
   !***********************************************************************
    integer, intent (in) :: ione, mode
    integer, dimension (numat), intent (in) :: iorbs, kopt, nat
    integer, dimension (norbs), intent (in) :: ifact
    double precision, dimension (numat), intent (inout) :: q, qe
    double precision, dimension (mpack), intent (in) :: ptot
    double precision, dimension (mpack), intent (inout) :: f
    double precision, dimension (*), intent (in) :: wj, wk
    double precision, dimension (3, numat), intent (in) :: coord
    double precision, dimension (numat, 81), intent (inout) :: ptot2
   !
   !.. Local Scalars ..
    logical :: calci, calcj
    integer, save :: icalcn = 0
    integer :: krinc
    integer :: i, i1, iab, ii, iim1, ij, ilim, ired, j, j1, jba, ji, jj, jk, &
   & jred, k, kj, kl, kr, l, li, lii, lij, lj, ljj, lk, m, ni, nj
    double precision :: sum, sumdia, sumoff, ade, aee, da, dx, dy, dz, r, r2, &
   & ri2, ri5, rm, rp, w1, w2, w3, w4, w5, w6, w7, enuc, point, const
    integer, dimension (256), save :: jindex
    double precision, dimension (16) :: pja, pjb
    double precision, dimension (45) :: e1b, e2a
    double precision, dimension (171) :: fdummy
    double precision, dimension (2025) :: wjloc
    ! OpenMP work arrays
    logical, allocatable :: calcia(:)
    integer, allocatable :: krst(:), kren(:), dpos(:)
    double precision, allocatable :: fd(:), fdc(:,:)
    integer :: it, nt, ia, kd, ndiag, ith, ib, nb
    integer :: s_int(3)
    double precision :: s_dbl(10)
    integer, allocatable, save :: cmap(:)
    integer, external :: ijbo
   !
    dx = 0.d0
    dy = 0.d0
    dz = 0.d0
    r2 = 0.d0
    w2 = 0.d0
    w3 = 0.d0
    w4 = 0.d0
    w5 = 0.d0
    w6 = 0.d0
    w7 = 0.d0
    ni = 0
    nj = 0
   !
   !
    if (icalcn /= numcal) then
      icalcn = numcal
      !
      !   SET UP GATHER-SCATTER TYPE ARRAYS FOR USE WITH TWO-ELECTRON
      !   INTEGRALS.  JINDEX ARE THE INDICES OF THE J-INTEGRALS FOR ATOM I
      !               JJNDEX ARE THE INDICES OF THE J-INTEGRALS FOR ATOM J
      !
      m = 0
      do i = 1, 4
        do j = 1, 4
          ij = Min (i, j)
          ji = i + j - ij
          do k = 1, 4
            do l = 1, 4
              m = m + 1
              kl = Min (k, l)
              lk = k + l - kl
              jindex(m) = (ifact(ji)+ij) * 10 + ifact(lk) + kl - 10
            end do
          end do
        end do
      end do
    end if
   !
   !  Put P(A,A) density into array PTOT2
   !
    call chrge_for_MOZYME (ptot, qe)
   !
   !   MODE=1:   ADD TO EXISTING FOCK MATRIX
   !   MODE=0:   CALCULATE FOCK MATRIX STARTING WITH H MATRIX
   !   MODE=-1:  REMOVE TERMS FROM FULL FOCK MATRIX.
   !
    if (mode ==-1) then
      f(1:mpack) = -f(1:mpack)
    end if
    l = 0
    do ii = 1, numat
      q(ii) = tore(nat(ii)) - qe(ii)
      i = ijbo (ii, ii)
      iab = iorbs(ii)
      m = 0
      do j = 1, iab
        do k = 1, iab
          m = m + 1
          jk = Min (j, k)
          kj = k + j - jk
          ptot2(ii, m) = ptot(i+ (kj*(kj-1))/2+jk)
        end do
      end do
    end do

   !
    !
    !  OpenMP: atom pairs (ii, jj<ii) are shared out by ii.  The (ii, jj)
    !  block of F is written only by iteration ii; contributions to the
    !  diagonal blocks of ii and jj go into a thread-private copy fd and are
    !  summed (in fixed thread order) at the end.  fd holds only the diagonal
    !  blocks: element f(m) of a diagonal block is fd(cmap(m)); each atom's
    !  block stays contiguous, so fd(cmap(m)) can be passed as a block.  calci and the start of
    !  each atom's integrals in wj (kr, when integrals are stored) are worked
    !  out first, serially, exactly as the serial loop advanced them.
    !
    allocate (calcia(numat), krst(numat+1), kren(numat))
    ndiag = 0
    do ia = 1, numat
      ndiag = ndiag + (iorbs(ia)*(iorbs(ia)+1))/2
    end do
    allocate (dpos(Max(ndiag,1)))
    if (allocated(cmap)) then
      if (size(cmap) < mpack) deallocate (cmap)
    end if
    if (.not. allocated(cmap)) allocate (cmap(mpack))
    kd = 0
    do ia = 1, numat
      i = ijbo (ia, ia)
      do j = 1, (iorbs(ia)*(iorbs(ia)+1))/2
        kd = kd + 1
        dpos(kd) = i + j
        cmap(i + j) = kd
      end do
    end do
    kr = 0
    ired = 1
    do ii = 1, numat
      calci = (kopt(ired) == ii)
      if (calci .and. ired < numat) then
        ired = ired + 1
      end if
      !
      !
        if (mode == 0) then
          calci = .true.
        end if
      calcia(ii) = calci
      krst(ii) = kr
      iab = iorbs(ii)
      if (iab /= 0 .and. .not. direct) then
        do jj = 1, ii - ione
          jba = iorbs(jj)
          if (ijbo(ii, jj) >= 0) then
            if (iab > 5 .or. jba > 5) then
              kr = kr + (iab*(iab+1)) / 2 * (jba*(jba+1)) / 2
            else if (iab >= 3 .and. jba >= 3) then
              kr = kr + 100
            else if (iab >= 3 .and. jba == 1) then
              kr = kr + 10
            else if (jba >= 3 .and. iab == 1) then
              kr = kr + 10
            else if (iab == 1 .and. jba == 1) then
              kr = kr + 1
            end if
          else if (iorbs(ii)*iorbs(jj) > 0) then
            if (.not. semidr) kr = kr + 1
            if (ijbo(ii, jj) == -2 .and. .not. semidr) then
              if (iorbs(ii) > 1) then
                if (iorbs(jj) > 1) then
                  kr = kr + 6
                else
                  kr = kr + 3
                end if
              else if (iorbs(jj) > 1) then
                kr = kr + 3
              end if
            end if
          end if
        end do
        kr = kr + ((iab*(iab+1))/2) ** 2
      end if
    end do
    krst(numat+1) = kr
    krinc = 0
    nb = Min(n_omp_blocks, Max(numat, 1))
    !  values that each block starts from (they were firstprivate per thread)
    s_dbl = (/dx, dy, dz, r2, w2, w3, w4, w5, w6, w7/)
    s_int = (/ni, nj, krinc/)
    allocate (fdc(Max(ndiag,1), nb))
!$omp parallel default(shared) &
!$omp   private(calci, calcj, i, i1, iab, ii, iim1, ij, ilim, j, j1, jba) &
!$omp   private(ji, jj, jk, jred, k, kj, kl, kr, l, li, lii, lij) &
!$omp   private(lj, ljj, lk, m, sum, sumdia, sumoff, ade, aee, da, r, ri2) &
!$omp   private(ri5, rm, rp, w1, enuc, point, const, pja, pjb, e1b, e2a, fdummy) &
!$omp   private(wjloc, fd, ia, kd, ith) &
!$omp   firstprivate(dx, dy, dz, r2, w2, w3, w4, w5, w6, w7, ni, nj, krinc)
    allocate (fd(Max(ndiag,1)))
    fdummy = 0.d0   ! jab_for_MOZYME's unused second output; was SAVEd = 0 before threading
    !  The atoms are dealt out to n_omp_blocks blocks (atom ii to block mod(ii-1, nb)+1), a
    !  number that does not depend on the number of threads.  Each block is done by one
    !  thread, in atom order, into its own copy of the diagonal blocks, and the copies are
    !  added in block order, so F is the same, bit for bit, for any number of threads.
!$omp do schedule(dynamic, 1)
    do ib = 1, nb
      if (ib == 1) then     ! the first block starts from F itself
        do kd = 1, ndiag
          fd(kd) = f(dpos(kd))
        end do
      else
        fd = 0.d0
      end if
      dx = s_dbl(1); dy = s_dbl(2); dz = s_dbl(3); r2 = s_dbl(4); w2 = s_dbl(5)
      w3 = s_dbl(6); w4 = s_dbl(7); w5 = s_dbl(8); w6 = s_dbl(9); w7 = s_dbl(10)
      ni = s_int(1); nj = s_int(2); krinc = s_int(3)
    do ii = ib, numat, nb
      calci = calcia(ii)
      kr = krst(ii)
        iab = iorbs(ii)
        if (iab /= 0) then
          jred = 1
          iim1 = ii - ione
          do jj = 1, iim1
            calcj = (kopt(jred) == jj)
            if (calcj .and. jred < numat) then
              jred = jred + 1
            end if
            jba = iorbs(jj)
            if (ijbo(ii, jj) >= 0) then
              if (direct .and. (calci .or. calcj)) then
                call rotate(nat(ii), nat(jj), coord(1, ii), coord(1, jj), wjloc, kr, e1b, e2a, enuc)
              end if
               !
              if (iab > 5 .or. jba > 5) then
                if ( .not. (calci .or. calcj)) then
                  if ( .not. direct) then
                    kr = kr + (iab*(iab+1)) / 2 * (jba*(jba+1)) / 2
                  end if
                else
                  !
                  !   Use MNDOD specific code
                  !
                  i = ijbo (ii, ii) + 1
                  j = ijbo (jj, jj) + 1
                  ij = ijbo (ii, jj) + 1
                     !
                  if (direct) then
                    call focd2z (iab, jba, fd(cmap(i)), fd(cmap(j)), f(ij), ptot(i), &
                   & ptot(j), ptot(ij), wjloc, wjloc, i == j, krinc)
                  else
                    call focd2z (iab, jba, fd(cmap(i)), fd(cmap(j)), f(ij), ptot(i), &
                   & ptot(j), ptot(ij), wj(kr+1), wk(kr+1), i == j, kr)
                  end if
                end if
              else if (iab >= 3 .and. jba >= 3) then
                !
                !                         HEAVY-ATOM  - HEAVY-ATOM
                !
                !   EXTRACT COULOMB TERMS
                !
                if (calci .or. calcj) then
                  do i = 1, 16
                    pja(i) = ptot2(ii, i)
                    pjb(i) = ptot2(jj, i)
                  end do
                  !
                  !  COULOMB TERMS
                  !
                  if (ii == jj) then
                    if (direct) then
                      call jab_for_MOZYME (1, 1, pja, pjb, wjloc, fd(cmap(ijbo(ii, ii)+1)), &
                     & fdummy)
                    else
                       call jab_for_MOZYME (1, 1, pja, pjb, wj(kr+1), fd(cmap(ijbo(ii, ii)+1)), &
                     & fdummy)
                    end if
                  else if (direct) then
                    call jab_for_MOZYME (1, 1, pja, pjb, wjloc, fd(cmap(ijbo(ii, ii)+1)), &
                   & fd(cmap(ijbo(jj, jj)+1)))
                  else
                    call jab_for_MOZYME (1, 1, pja, pjb, wj(kr+1), fd(cmap(ijbo(ii, ii)+1)), &
                   & fd(cmap(ijbo(jj, jj)+1)))
                  end if
                  !
                  !  EXCHANGE TERMS
                  !
                  !  EXTRACT INTERSECTION OF ATOMS II AND JJ IN THE SPIN
                  !  DENSITY MATRIX
                  !
                  l = ijbo (ii, jj) + 1
                  if (ii /= jj) then

                    if (direct) then
                      call kab_for_MOZYME (0, 0, ptot(l), wjloc, f(l))
                    else
                      call kab_for_MOZYME (0, 0, ptot(l), wk(kr+1), f(l))
                    end if
                  end if
                end if

                if ( .not. direct) then
                  kr = kr + 100
                end if

              else if (iab >= 3 .and. jba == 1) then
                if (calci .or. calcj) then
                  !
                  !                         LIGHT-ATOM  - HEAVY-ATOM
                  !
                  !   COULOMB TERMS
                  !
                  sumdia = 0.d0
                  sumoff = 0.d0
                  l = ijbo (ii, jj)
                  lj = ijbo (jj, jj) + 1
                  li = ijbo (ii, ii)
                  k = 0


                  if (direct) then


                    do i = 1, 4
                      do j = 1, i - 1
                        li = li + 1
                        k = k + 1
                        fd(cmap(li)) = fd(cmap(li)) + ptot(lj) * wjloc(k)
                        sumoff = sumoff + ptot(li) * wjloc(k)
                      end do
                      li = li + 1
                      k = k + 1
                      fd(cmap(li)) = fd(cmap(li)) + ptot(lj) * wjloc(k)
                      sumdia = sumdia + ptot(li) * wjloc(k)
                    end do
                    fd(cmap(lj)) = fd(cmap(lj)) + sumoff * 2.d0 + sumdia
                    !
                    !  EXCHANGE TERMS
                    !
                    !  EXTRACT INTERSECTION OF ATOMS II AND JJ IN THE SPIN
                    !  DENSITY MATRIX
                    !
                    l = ijbo (ii, jj)
                    k = 0
                    do i = 1, 4
                      sum = 0.d0
                      do j = 1, 4
                        k = k + 1
                        sum = sum + ptot(l+j) * wjloc(jindex(k))
                      end do
                      f(l+i) = f(l+i) - sum * 0.5d0
                    end do
                  else
                        !
                    do i = 1, 4
                      do j = 1, i - 1
                        li = li + 1
                        k = k + 1
                        fd(cmap(li)) = fd(cmap(li)) + ptot(lj) * wj(kr+k)
                        sumoff = sumoff + ptot(li) * wj(kr+k)
                      end do
                      li = li + 1
                      k = k + 1
                      fd(cmap(li)) = fd(cmap(li)) + ptot(lj) * wj(kr+k)
                      sumdia = sumdia + ptot(li) * wj(kr+k)
                    end do
                    fd(cmap(lj)) = fd(cmap(lj)) + sumoff * 2.d0 + sumdia
                    !
                    !  EXCHANGE TERMS
                    !
                    !  EXTRACT INTERSECTION OF ATOMS II AND JJ IN THE SPIN
                    !  DENSITY MATRIX
                    !
                    l = ijbo (ii, jj)
                    k = 0
                    do i = 1, 4
                      sum = 0.d0
                      do j = 1, 4
                        k = k + 1
                        sum = sum + ptot(l+j) * wk(kr+jindex(k))
                      end do
                      f(l+i) = f(l+i) - sum * 0.5d0
                    end do
                  end if
                end if


                if ( .not. direct) then
                  kr = kr + 10
                end if


              else if (jba >= 3 .and. iab == 1) then
                if (calci .or. calcj) then
                  !
                  !                         HEAVY-ATOM - LIGHT-ATOM
                  !
                  !   COULOMB TERMS
                  !
                  sumdia = 0.d0
                  sumoff = 0.d0
                  l = ijbo (ii, jj)
                  lj = ijbo (jj, jj)
                  li = ijbo (ii, ii) + 1
                  k = 0

                  if (direct) then

                    do i = 1, 4
                      do j = 1, i - 1
                        k = k + 1
                        lj = lj + 1
                        fd(cmap(lj)) = fd(cmap(lj)) + ptot(li) * wjloc(k)
                        sumoff = sumoff + ptot(lj) * wjloc(k)
                      end do
                      lj = lj + 1
                      k = k + 1
                      fd(cmap(lj)) = fd(cmap(lj)) + ptot(li) * wjloc(k)
                      sumdia = sumdia + ptot(lj) * wjloc(k)
                    end do !
                    fd(cmap(li)) = fd(cmap(li)) + sumoff * 2.d0 + sumdia
                    !
                    !  EXCHANGE TERMS
                    !
                    !  EXTRACT INTERSECTION OF ATOMS II AND JJ IN THE SPIN
                    !  DENSITY MATRIX
                    !
                    l = ijbo (ii, jj)
                    k = 0
                    do i = 1, 4
                      sum = 0.d0
                      do j = 1, 4
                        k = k + 1
                        sum = sum + ptot(l+j) * wjloc(jindex(k))
                      end do
                      f(l+i) = f(l+i) - sum * 0.5d0
                    end do
                  else


                    do i = 1, 4
                      do j = 1, i - 1
                        k = k + 1
                        lj = lj + 1
                        fd(cmap(lj)) = fd(cmap(lj)) + ptot(li) * wj(kr+k)
                        sumoff = sumoff + ptot(lj) * wj(kr+k)
                      end do
                      lj = lj + 1
                      k = k + 1
                      fd(cmap(lj)) = fd(cmap(lj)) + ptot(li) * wj(kr+k)
                      sumdia = sumdia + ptot(lj) * wj(kr+k)
                    end do
                    fd(cmap(li)) = fd(cmap(li)) + sumoff * 2.d0 + sumdia
                    !
                    !  EXCHANGE TERMS
                    !
                    !  EXTRACT INTERSECTION OF ATOMS II AND JJ IN THE SPIN
                    !  DENSITY MATRIX
                    !
                    l = ijbo (ii, jj)
                    k = 0
                    do i = 1, 4
                      sum = 0.d0
                      do j = 1, 4
                        k = k + 1
                        sum = sum + ptot(l+j) * wk(kr+jindex(k))
                      end do
                      f(l+i) = f(l+i) - sum * 0.5d0
                    end do
                  end if
                end if

                if ( .not. direct) then
                  kr = kr + 10
                end if

              else if (iab == 1 .and. jba == 1) then
                if (calci .or. calcj) then
                  !
                  !                         LIGHT-ATOM - LIGHT-ATOM
                  !
                  lii = ijbo (ii, ii) + 1
                  lij = ijbo (ii, jj) + 1
                  ljj = ijbo (jj, jj) + 1
                     !
                  if (direct) then
                        !
                    fd(cmap(lii)) = fd(cmap(lii)) + ptot (ljj) * wjloc (1)
                    if (ii /= jj) then
                      fd(cmap(ljj)) = fd(cmap(ljj)) + ptot(lii) * wjloc(1)
                      f(lij) = f(lij) - ptot(lij) * wjloc(1) * 0.5d0
                    end if
                  else

                    fd(cmap(lii)) = fd(cmap(lii)) + ptot(ljj) * wj(kr+1)
                    if (ii /= jj) then
                      fd(cmap(ljj)) = fd(cmap(ljj)) + ptot(lii) * wj(kr+1)
                      f(lij) = f(lij) - ptot(lij) * wk(kr+1) * 0.5d0
                    end if
                  end if
                end if
                if ( .not. direct) then
                  kr = kr + 1
                end if
              end if
            else
              !
              !   Use point-charge approximation
              !
              i1 = ijbo (ii, ii)
              j1 = ijbo (jj, jj)

              if (iorbs(ii)*iorbs(jj) > 0 .and. .not. l_ewald) then  ! EWALD: no short-range term beyond CUTOF2

                if (calci .or. calcj) then

                  if (semidr) then
                    dx = coord(1, ii) - coord(1, jj)
                    dy = coord(2, ii) - coord(2, jj)
                    dz = coord(3, ii) - coord(3, jj)

                    r2 = dx * dx + dy * dy + dz * dz

                    ni = nat(ii)
                    nj = nat(jj)

                    aee = 0.5d0 / am(ni) + 0.5d0 / am(nj)
                    w1 = ev / Sqrt (r2/(a0**2)+aee**2)
                    if (l_feather .or. l_ewald) then
                      call to_point(sqrt(r2), point, const)
                      w1 = w1*const + (1.d0 - const)*point
                    end if
                  else
                    w1 = wj(kr+1)
                  end if
                  !
                  !   MONOPOLE
                  !

                  do i = 1, iorbs(ii)
                    i1 = i1 + i
                    fd(cmap(i1)) = fd(cmap(i1)) + qe(jj) * w1
                  end do
                  do j = 1, iorbs(jj)
                    j1 = j1 + j
                    fd(cmap(j1)) = fd(cmap(j1)) + qe(ii) * w1
                  end do
                  i1 = ijbo (ii, ii)
                  j1 = ijbo (jj, jj)
                end if

                if ( .not. semidr) then
                  kr = kr + 1
                end if
                  !
                if (ijbo(ii, jj) ==-2) then
                  !
                  !   DIPOLE, IF NEEDED
                  !
                  if ((calci .or. calcj) .and. semidr) then
                    r = Sqrt (r2)
                    dx = dx / r
                    dy = dy / r
                    dz = dz / r
                    if (Abs (dz) > 0.99999999d0) then
                      dz = Sign (1.d0, dz)
                    end if

                    if (iorbs(ii) > 1) then
                      da = dd(ni)
                      ade = 0.5d0 / ad(ni) + 0.5d0 / am(nj)
                      rp = Sqrt ((r/a0+da)**2+ade**2)
                      rm = Sqrt ((r/a0-da)**2+ade**2)
                      ri2 = ev * (0.5d0/rp-0.5d0/rm)
                      if (l_feather .or. l_ewald) then
                        call to_point(r, point, const)
                        ri2 = ri2*const
                      end if

                      w5 = ri2 * dx
                      w6 = ri2 * dy
                      w7 = ri2 * dz
                    end if

                    if (iorbs(jj) > 1) then

                      da = dd(nj)
                      ade = 0.5d0 / am(ni) + 0.5d0 / ad(nj)
                      rp = Sqrt ((r/a0+da)**2+ade**2)
                      rm = Sqrt ((r/a0-da)**2+ade**2)
                      ri5 = -ev * (0.5d0/rp-0.5d0/rm)
                      if (l_feather .or. l_ewald) then
                        call to_point(r, point, const)
                        ri5 = ri5*const
                      end if

                      w2 = ri5 * dx
                      w3 = ri5 * dy
                      w4 = ri5 * dz
                    end if
                  end if

                  if (iorbs(ii) > 1) then
                    if (iorbs(jj) > 1) then
                      if (calci .or. calcj) then
                        if ( .not. semidr) then
                          w2 = wj(kr+1)
                          w3 = wj(kr+2)
                          w4 = wj(kr+3)
                          w5 = wj(kr+4)
                          w6 = wj(kr+5)
                          w7 = wj(kr+6)
                        end if

                        fd(cmap(j1+2)) = fd(cmap(j1+2)) + qe(ii) * w2
                        fd(cmap(j1+4)) = fd(cmap(j1+4)) + qe(ii) * w3
                        fd(cmap(j1+7)) = fd(cmap(j1+7)) + qe(ii) * w4
                        fd(cmap(i1+2)) = fd(cmap(i1+2)) + qe(jj) * w5
                        fd(cmap(i1+4)) = fd(cmap(i1+4)) + qe(jj) * w6
                        fd(cmap(i1+7)) = fd(cmap(i1+7)) + qe(jj) * w7

                        fd(cmap(j1 +1)) = fd(cmap(j1 +1)) + ptot(i1+2) * w5 *2
                        fd(cmap(j1 +3)) = fd(cmap(j1 +3)) + ptot(i1+2) * w5 *2
                        fd(cmap(j1 +6)) = fd(cmap(j1 +6)) + ptot(i1+2) * w5 *2
                        fd(cmap(j1+10)) = fd(cmap(j1+10)) + ptot(i1+2) * w5 *2

                        fd(cmap(j1 +1)) = fd(cmap(j1 +1)) + ptot(i1+4) * w6 *2
                        fd(cmap(j1 +3)) = fd(cmap(j1 +3)) + ptot(i1+4) * w6 *2
                        fd(cmap(j1 +6)) = fd(cmap(j1 +6)) + ptot(i1+4) * w6 *2
                        fd(cmap(j1+10)) = fd(cmap(j1+10)) + ptot(i1+4) * w6 *2

                        fd(cmap(j1 +1)) = fd(cmap(j1 +1)) + ptot(i1+7) * w7 *2
                        fd(cmap(j1 +3)) = fd(cmap(j1 +3)) + ptot(i1+7) * w7 *2
                        fd(cmap(j1 +6)) = fd(cmap(j1 +6)) + ptot(i1+7) * w7 *2
                        fd(cmap(j1+10)) = fd(cmap(j1+10)) + ptot(i1+7) * w7 *2

                        fd(cmap(i1 +1)) = fd(cmap(i1 +1)) + ptot(j1+2) * w2 *2
                        fd(cmap(i1 +3)) = fd(cmap(i1 +3)) + ptot(j1+2) * w2 *2
                        fd(cmap(i1 +6)) = fd(cmap(i1 +6)) + ptot(j1+2) * w2 *2
                        fd(cmap(i1+10)) = fd(cmap(i1+10)) + ptot(j1+2) * w2 *2

                        fd(cmap(i1 +1)) = fd(cmap(i1 +1)) + ptot(j1+4) * w3 *2
                        fd(cmap(i1 +3)) = fd(cmap(i1 +3)) + ptot(j1+4) * w3 *2
                        fd(cmap(i1 +6)) = fd(cmap(i1 +6)) + ptot(j1+4) * w3 *2
                        fd(cmap(i1+10)) = fd(cmap(i1+10)) + ptot(j1+4) * w3 *2

                        fd(cmap(i1 +1)) = fd(cmap(i1 +1)) + ptot(j1+7) * w4 *2
                        fd(cmap(i1 +3)) = fd(cmap(i1 +3)) + ptot(j1+7) * w4 *2
                        fd(cmap(i1 +6)) = fd(cmap(i1 +6)) + ptot(j1+7) * w4 *2
                        fd(cmap(i1+10)) = fd(cmap(i1+10)) + ptot(j1+7) * w4 *2
                      end if

                      if ( .not. semidr) then
                        kr = kr + 6
                      end if
                    else
                      if (calci .or. calcj) then
                        if ( .not. semidr) then
                          w5 = wj(kr+1)
                          w6 = wj(kr+2)
                          w7 = wj(kr+3)
                        end if
                        fd(cmap(i1+2)) = fd(cmap(i1+2)) + qe(jj) * w5
                        fd(cmap(i1+4)) = fd(cmap(i1+4)) + qe(jj) * w6
                        fd(cmap(i1+7)) = fd(cmap(i1+7)) + qe(jj) * w7

                        fd(cmap(j1 +1)) = fd(cmap(j1 +1)) + ptot(i1+2) * w5 *2

                        fd(cmap(j1 +1)) = fd(cmap(j1 +1)) + ptot(i1+4) * w6 *2

                        fd(cmap(j1 +1)) = fd(cmap(j1 +1)) + ptot(i1+7) * w7 *2
                      end if
                      if ( .not. semidr) then
                        kr = kr + 3
                      end if
                    end if
                  else if (iorbs(jj) > 1) then
                    if (calci .or. calcj) then
                      if ( .not. semidr) then
                        w2 = wj(kr+1)
                        w3 = wj(kr+2)
                        w4 = wj(kr+3)
                      end if
                      fd(cmap(j1+2)) = fd(cmap(j1+2)) + qe(ii) * w2
                      fd(cmap(j1+4)) = fd(cmap(j1+4)) + qe(ii) * w3
                      fd(cmap(j1+7)) = fd(cmap(j1+7)) + qe(ii) * w4

                      fd(cmap(i1 +1)) = fd(cmap(i1 +1)) + ptot(j1+2) * w2 *2

                      fd(cmap(i1 +1)) = fd(cmap(i1 +1)) + ptot(j1+4) * w3 *2

                      fd(cmap(i1 +1)) = fd(cmap(i1 +1)) + ptot(j1+7) * w4 *2
                    end if
                    if ( .not. semidr) then
                      kr = kr + 3
                    end if
                  end if
                end if
              end if
            end if
          end do
          if (.not. direct) then
            i = ijbo (ii, ii) + 1
            ilim = (iab*(iab+1)) / 2
            call fock1_for_MOZYME (fd(cmap(i)), ptot(i), wj(kr+1), kr, iab, ilim)
          end if
        end if
      kren(ii) = kr
    end do
      fdc(1:ndiag, ib) = fd(1:ndiag)
    end do
!$omp end do
    deallocate (fd)
!$omp do schedule(static)
    do kd = 1, ndiag
      sum = fdc(kd, 1)
      do ia = 2, nb
        sum = sum + fdc(kd, ia)
      end do
      f(dpos(kd)) = sum
    end do
!$omp end do
!$omp end parallel
    if (.not. direct) then
      do ii = 1, numat
        if (iorbs(ii) /= 0 .and. kren(ii) /= krst(ii+1)) then
          write (0, *) " FOCK2Z OpenMP: integral offset mismatch at atom", ii, kren(ii), krst(ii+1)
          call mopend ("Internal error in OpenMP Fock build (integral offsets)")
        end if
      end do
    end if
    deallocate (calcia, krst, kren, dpos, fdc)



    if (direct) then
      kr = 0
      ired = 1
      do ii = 1, numat
        iab = iorbs(ii)
          if (iab /= 0) then
            i = ijbo (ii, ii) + 1
            ilim = (iab*(iab+1)) / 2
            call fock1_for_MOZYME (f(i), ptot(i), wj(kr+1), kr, iab, ilim)
          end if
      end do
    end if

   !
    if (mode ==-1) then
      f(:) = -f(:)
    end if
    if (l_ewald .and. mode == 0) call ewald_fock_MOZYME(f, qe)
    if (useps) then
  !    call addfck_for_MOZYME(f, ptot, iatsp, phinet, qscnet, qdenet, &
  !   & ipiden, gden, qscat)
    end if
end subroutine fz2
!
subroutine fz2n (f, ptot, iorbs, nat, ifact, q, qe, wj, wk, ptot2, mode, &
     & kopt, ione, coord)
    use molkst_C, only: numat, norbs, mpack, numcal, l_feather, l_ewald, n_omp_blocks
    use MOZYME_C, only : sp_ptr, sp_j, sp_v, sp_diag, pl_ptr, pl_j, pl_ij, &
       & direct, semidr
    use parameters_C, only: am, dd, ad, tore
    use cosmo_C, only: useps
    use funcon_C, only: ev, a0
   ! use permanent_arrays, only: iatsp, ipiden, phinet, &
   !      & qdenet, qscnet, gden, qscat

     use linear_cosmo, only: addfckz

!$  use omp_lib
    implicit none
   !***********************************************************************
   !
   ! FOCK2 FORMS THE TWO-ELECTRON TWO-CENTER REPULSION PART OF THE FOCK
   ! MATRIX
   ! ON INPUT  PTOT = TOTAL DENSITY MATRIX.
   !           W    = TWO-ELECTRON INTEGRAL MATRIX.
   !
   !  ON OUTPUT F   = PARTIAL FOCK MATRIX
   !***********************************************************************
    integer, intent (in) :: ione, mode
    integer, dimension (numat), intent (in) :: iorbs, kopt, nat
    integer, dimension (norbs), intent (in) :: ifact
    double precision, dimension (numat), intent (inout) :: q, qe
    double precision, dimension (mpack), intent (in) :: ptot
    double precision, dimension (mpack), intent (inout) :: f
    double precision, dimension (*), intent (in) :: wj, wk
    double precision, dimension (3, numat), intent (in) :: coord
    double precision, dimension (numat, 81), intent (inout) :: ptot2
   !
   !.. Local Scalars ..
    logical :: calci, calcj
    integer, save :: icalcn = 0
    integer :: krinc
    integer :: i, i1, iab, ii, iim1, ij, ilim, ired, j, j1, jba, ji, jj, jk, &
   & jred, k, kj, kl, kr, l, li, lii, lij, lj, ljj, lk, m, ni, nj
    double precision :: sum, sumdia, sumoff, ade, aee, da, dx, dy, dz, r, r2, &
   & ri2, ri5, rm, rp, w1, w2, w3, w4, w5, w6, w7, enuc, rij, point, const
    integer, dimension (256), save :: jindex
    double precision, dimension (16) :: pja, pjb
    double precision, dimension (45) :: e1b, e2a
    double precision, dimension (171) :: fdummy
    double precision, dimension (2025) :: wjloc
    ! OpenMP work arrays
    logical, allocatable :: calcia(:), calcjr(:)
    ! Pair lists: jx runs over the partners of atom ii, jj = the partner, kij = ijbo(ii, jj)
    logical :: far
    integer :: jx, njx, npl, kij
    !  Row ii of nijbo (sparse, MOZYME_C) copied into a work array, -1 elsewhere
    integer, allocatable :: wrow(:), wrt(:)
    integer :: lastr, lastt
    integer, allocatable :: krst(:), kren(:), dpos(:)
    double precision, allocatable :: fd(:), fdc(:,:)
    integer :: it, nt, ia, kd, ndiag, ith, ib, nb
    integer :: s_int(3)
    double precision :: s_dbl(10)
    integer, allocatable, save :: cmap(:)
   !
    dx = 0.d0
    dy = 0.d0
    dz = 0.d0
    r2 = 0.d0
    w2 = 0.d0
    w3 = 0.d0
    w4 = 0.d0
    w5 = 0.d0
    w6 = 0.d0
    w7 = 0.d0
    ni = 0
    nj = 0
   !
    if (icalcn /= numcal) then
      icalcn = numcal
      !
      !   SET UP GATHER-SCATTER TYPE ARRAYS FOR USE WITH TWO-ELECTRON
      !   INTEGRALS.  JINDEX ARE THE INDICES OF THE J-INTEGRALS FOR ATOM I
      !               JJNDEX ARE THE INDICES OF THE J-INTEGRALS FOR ATOM J
      !
      m = 0
      do i = 1, 4
        do j = 1, 4
          ij = Min (i, j)
          ji = i + j - ij
          do k = 1, 4
            do l = 1, 4
              m = m + 1
              kl = Min (k, l)
              lk = k + l - kl
              jindex(m) = (ifact(ji)+ij) * 10 + ifact(lk) + kl - 10
            end do
          end do
        end do
      end do
    end if
   !
   !  Put P(A,A) density into array PTOT2
   !
    call chrge_for_MOZYME (ptot, qe)
   !
   !   MODE=1:   ADD TO EXISTING FOCK MATRIX
   !   MODE=0:   CALCULATE FOCK MATRIX STARTING WITH H MATRIX
   !   MODE=-1:  REMOVE TERMS FROM FULL FOCK MATRIX.
   !
    if (mode ==-1) then
      f(1:mpack) = -f(1:mpack)
    end if
    l = 0
    do ii = 1, numat
      q(ii) = tore(nat(ii)) - qe(ii)
      i = sp_diag(ii)
      iab = iorbs(ii)
      m = 0
      do j = 1, iab
        do k = 1, iab
          m = m + 1
          jk = Min (j, k)
          kj = k + j - jk
          ptot2(ii, m) = ptot(i+ (kj*(kj-1))/2+jk)
        end do
      end do
    end do
    !
    !  OpenMP: atom pairs (ii, jj<ii) are shared out by ii.  The (ii, jj)
    !  block of F is written only by iteration ii; contributions to the
    !  diagonal blocks of ii and jj go into a thread-private copy fd and are
    !  summed (in fixed thread order) at the end.  fd holds only the diagonal
    !  blocks: element f(m) of a diagonal block is fd(cmap(m)); each atom's
    !  block stays contiguous, so fd(cmap(m)) can be passed as a block.  calci and the start of
    !  each atom's integrals in wj (kr, when integrals are stored) are worked
    !  out first, serially, exactly as the serial loop advanced them.
    !
    allocate (calcia(numat), calcjr(numat), krst(numat+1), kren(numat))
    !
    !  far: pairs beyond CUTOF2 (ijbo < 0) contribute point-charge (and, for ijbo = -2,
    !  dipole) terms, so every pair jj < ii must be visited.  When they contribute nothing
    !  (EWALD: far = .not. l_ewald), only the pairs in the lists, ijbo >= 0, are visited,
    !  in the same order.
    !
    far = .not. l_ewald
    ndiag = 0
    do ia = 1, numat
      ndiag = ndiag + (iorbs(ia)*(iorbs(ia)+1))/2
    end do
    allocate (dpos(Max(ndiag,1)))
    if (allocated(cmap)) then
      if (size(cmap) < mpack) deallocate (cmap)
    end if
    if (.not. allocated(cmap)) allocate (cmap(mpack))
    kd = 0
    do ia = 1, numat
      i = sp_diag(ia)
      do j = 1, (iorbs(ia)*(iorbs(ia)+1))/2
        kd = kd + 1
        dpos(kd) = i + j
        cmap(i + j) = kd
      end do
    end do
    kr = 0
    ired = 1
    allocate (wrow(numat))
    wrow = -1
    lastr = 0
    do ii = 1, numat
      calci = (kopt(ired) == ii)
      if (calci .and. ired < numat) then
        ired = ired + 1
      end if
      !  calcj for atom jj in the pair loop below is this same sequence: calcjr(jj)
      calcjr(ii) = calci
        if (mode == 0) then
          calci = .true.
        end if
      calcia(ii) = calci
      krst(ii) = kr
      !  row ii of nijbo in wrow (MOZYME_C), for the loop over every jj below
      if (.not. direct .and. .not. semidr) then
        if (lastr > 0) then
          do kd = sp_ptr(lastr), sp_ptr(lastr+1) - 1
            wrow(sp_j(kd)) = -1
          end do
        end if
        do kd = sp_ptr(ii), sp_ptr(ii+1) - 1
          wrow(sp_j(kd)) = sp_v(kd)
        end do
        lastr = ii
      end if
      iab = iorbs(ii)
      if (iab /= 0 .and. .not. direct) then
        !
        !  With semidr, pairs with ijbo < 0 have no stored integrals: only the
        !  listed pairs (and ii itself when ione = 0) move kr.
        !
        npl = pl_ptr(ii+1) - pl_ptr(ii)
        if (semidr) then
          njx = npl + 1 - ione
        else
          njx = ii - ione
        end if
        do jx = 1, njx
          if (.not. semidr) then
            jj = jx
            kij = wrow(jj)
          else if (jx <= npl) then
            jj = pl_j(pl_ptr(ii) + jx - 1)
            kij = pl_ij(pl_ptr(ii) + jx - 1)
          else
            jj = ii
            kij = sp_diag(ii)
          end if
          jba = iorbs(jj)
          if (kij >= 0) then
            if (iab > 5 .or. jba > 5) then
              kr = kr + (iab*(iab+1)) / 2 * (jba*(jba+1)) / 2
            else if (iab >= 3 .and. jba >= 3) then
              kr = kr + 100
            else if (iab >= 3 .and. jba == 1) then
              kr = kr + 10
            else if (jba >= 3 .and. iab == 1) then
              kr = kr + 10
            else if (iab == 1 .and. jba == 1) then
              kr = kr + 1
            end if
          else if (iorbs(ii)*iorbs(jj) > 0) then
            if (.not. semidr) kr = kr + 1
            if (kij == -2 .and. .not. semidr) then
              if (iorbs(ii) > 1) then
                if (iorbs(jj) > 1) then
                  kr = kr + 6
                else
                  kr = kr + 3
                end if
              else if (iorbs(jj) > 1) then
                kr = kr + 3
              end if
            end if
          end if
        end do
        kr = kr + ((iab*(iab+1))/2) ** 2
      end if
    end do
    krst(numat+1) = kr
    deallocate (wrow)
    krinc = 0
    nb = Min(n_omp_blocks, Max(numat, 1))
    !  values that each block starts from (they were firstprivate per thread)
    s_dbl = (/dx, dy, dz, r2, w2, w3, w4, w5, w6, w7/)
    s_int = (/ni, nj, krinc/)
    allocate (fdc(Max(ndiag,1), nb))
!$omp parallel default(shared) &
!$omp   private(calci, calcj, i, i1, iab, ii, iim1, ij, ilim, j, j1, jba) &
!$omp   private(ji, jj, jk, jred, k, kj, kl, kr, l, li, lii, lij) &
!$omp   private(lj, ljj, lk, m, sum, sumdia, sumoff, ade, aee, da, r, ri2) &
!$omp   private(ri5, rm, rp, w1, enuc, point, const, pja, pjb, e1b, e2a, fdummy) &
!$omp   private(wjloc, fd, ia, kd, ith, rij, jx, njx, npl, kij, wrt, lastt) &
!$omp   firstprivate(dx, dy, dz, r2, w2, w3, w4, w5, w6, w7, ni, nj, krinc)
    allocate (fd(Max(ndiag,1)))
    allocate (wrt(numat))
    wrt = -1
    lastt = 0
    fdummy = 0.d0   ! jab_for_MOZYME's unused second output; was SAVEd = 0 before threading
    !  The atoms are dealt out to n_omp_blocks blocks (atom ii to block mod(ii-1, nb)+1), a
    !  number that does not depend on the number of threads.  Each block is done by one
    !  thread, in atom order, into its own copy of the diagonal blocks, and the copies are
    !  added in block order, so F is the same, bit for bit, for any number of threads.
!$omp do schedule(dynamic, 1)
    do ib = 1, nb
      if (ib == 1) then     ! the first block starts from F itself
        do kd = 1, ndiag
          fd(kd) = f(dpos(kd))
        end do
      else
        fd = 0.d0
      end if
      dx = s_dbl(1); dy = s_dbl(2); dz = s_dbl(3); r2 = s_dbl(4); w2 = s_dbl(5)
      w3 = s_dbl(6); w4 = s_dbl(7); w5 = s_dbl(8); w6 = s_dbl(9); w7 = s_dbl(10)
      ni = s_int(1); nj = s_int(2); krinc = s_int(3)
    do ii = ib, numat, nb
      calci = calcia(ii)
      kr = krst(ii)
      !  row ii of nijbo in wrt (MOZYME_C), for the loop over every jj below
      if (far) then
        if (lastt > 0) then
          do kl = sp_ptr(lastt), sp_ptr(lastt+1) - 1
            wrt(sp_j(kl)) = -1
          end do
        end if
        do kl = sp_ptr(ii), sp_ptr(ii+1) - 1
          wrt(sp_j(kl)) = sp_v(kl)
        end do
        lastt = ii
      end if
        iab = iorbs(ii)
        if (iab /= 0) then
          iim1 = ii - ione
          npl = pl_ptr(ii+1) - pl_ptr(ii)
          if (far) then
            njx = iim1
          else
            njx = npl + 1 - ione
          end if
          do jx = 1, njx
            if (far) then
              jj = jx
              kij = wrt(jj)   ! = nijbo(ii, jj), row ii (wrt)
            else if (jx <= npl) then
              jj = pl_j(pl_ptr(ii) + jx - 1)
              kij = pl_ij(pl_ptr(ii) + jx - 1)
            else
              jj = ii
              kij = sp_diag(ii)
            end if
            calcj = calcjr(jj)
            jba = iorbs(jj)
            if (kij >= 0) then
              if (direct .and. (calci .or. calcj)) then
                call rotate(nat(ii), nat(jj), coord(1, ii), coord(1, jj), wjloc, kr, e1b, e2a, enuc)
              end if
               !
              if (iab > 5 .or. jba > 5) then
                if ( .not. (calci .or. calcj)) then
                  if ( .not. direct) then
                    kr = kr + (iab*(iab+1)) / 2 * (jba*(jba+1)) / 2
                  end if
                else
                  !
                  !   Use "d"-orbital specific code
                  !
                  i = sp_diag(ii) + 1
                  j = sp_diag(jj) + 1
                  ij = kij + 1
                     !
                  if (direct) then
                    call focd2z (iab, jba, fd(cmap(i)), fd(cmap(j)), f(ij), ptot(i), &
                   & ptot(j), ptot(ij), wjloc, wjloc, i == j, krinc)
                  else
                    call focd2z (iab, jba, fd(cmap(i)), fd(cmap(j)), f(ij), ptot(i), &
                   & ptot(j), ptot(ij), wj(kr+1), wk(kr+1), i == j, kr)
                  end if
                end if
              else if (iab >= 3 .and. jba >= 3) then
                !
                !                         HEAVY-ATOM  - HEAVY-ATOM
                !
                !   EXTRACT COULOMB TERMS
                !
                if (calci .or. calcj) then
                  do i = 1, 16
                    pja(i) = ptot2(ii, i)
                    pjb(i) = ptot2(jj, i)
                  end do
                  !
                  !  COULOMB TERMS
                  !
                  if (ii == jj) then
                    if (direct) then
                      call jab_for_MOZYME (1, 1, pja, pjb, wjloc, fd(cmap(sp_diag(ii)+1)), &
                     & fdummy)
                    else
                       call jab_for_MOZYME (1, 1, pja, pjb, wj(kr+1), fd(cmap(sp_diag(ii)+1)), &
                     & fdummy)
                    end if
                  else if (direct) then
                    call jab_for_MOZYME (1, 1, pja, pjb, wjloc, fd(cmap(sp_diag(ii)+1)), &
                   & fd(cmap(sp_diag(jj)+1)))
                  else
                     call jab_for_MOZYME (1, 1, pja, pjb, wj(kr+1), fd(cmap(sp_diag(ii)+1)), &
                   & fd(cmap(sp_diag(jj)+1)))
                  end if
                  !
                  !  EXCHANGE TERMS
                  !
                  !  EXTRACT INTERSECTION OF ATOMS II AND JJ IN THE SPIN
                  !  DENSITY MATRIX
                  !
                  l = kij + 1
                  if (ii /= jj) then

                    if (direct) then
                      call kab_for_MOZYME (0, 0, ptot(l), wjloc, f(l))
                    else
                      call kab_for_MOZYME (0, 0, ptot(l), wk(kr+1), f(l))
                    end if
                  end if
                end if

                if ( .not. direct) then
                  kr = kr + 100
                end if

              else if (iab >= 3 .and. jba == 1) then
                if (calci .or. calcj) then
                  !
                  !                         LIGHT-ATOM  - HEAVY-ATOM
                  !
                  !   COULOMB TERMS
                  !
                  sumdia = 0.d0
                  sumoff = 0.d0
                  l = kij
                  lj = sp_diag(jj) + 1
                  li = sp_diag(ii)
                  k = 0


                  if (direct) then


                    do i = 1, 4
                      do j = 1, i - 1
                        li = li + 1
                        k = k + 1
                        fd(cmap(li)) = fd(cmap(li)) + ptot(lj) * wjloc(k)
                        sumoff = sumoff + ptot(li) * wjloc(k)
                      end do
                      li = li + 1
                      k = k + 1
                      fd(cmap(li)) = fd(cmap(li)) + ptot(lj) * wjloc(k)
                      sumdia = sumdia + ptot(li) * wjloc(k)
                    end do
                    fd(cmap(lj)) = fd(cmap(lj)) + sumoff * 2.d0 + sumdia
                    !
                    !  EXCHANGE TERMS
                    !
                    !  EXTRACT INTERSECTION OF ATOMS II AND JJ IN THE SPIN
                    !  DENSITY MATRIX
                    !
                    l = kij
                    k = 0
                    do i = 1, 4
                      sum = 0.d0
                      do j = 1, 4
                        k = k + 1
                        sum = sum + ptot(l+j) * wjloc(jindex(k))
                      end do
                      f(l+i) = f(l+i) - sum * 0.5d0
                    end do
                  else
                        !
                    do i = 1, 4
                      do j = 1, i - 1
                        li = li + 1
                        k = k + 1
                        fd(cmap(li)) = fd(cmap(li)) + ptot(lj) * wj(kr+k)
                        sumoff = sumoff + ptot(li) * wj(kr+k)
                      end do
                      li = li + 1
                      k = k + 1
                      fd(cmap(li)) = fd(cmap(li)) + ptot(lj) * wj(kr+k)
                      sumdia = sumdia + ptot(li) * wj(kr+k)
                    end do
                    fd(cmap(lj)) = fd(cmap(lj)) + sumoff * 2.d0 + sumdia
                    !
                    !  EXCHANGE TERMS
                    !
                    !  EXTRACT INTERSECTION OF ATOMS II AND JJ IN THE SPIN
                    !  DENSITY MATRIX
                    !
                    l = kij
                    k = 0
                    do i = 1, 4
                      sum = 0.d0
                      do j = 1, 4
                        k = k + 1
                        sum = sum + ptot(l+j) * wk(kr+jindex(k))
                      end do
                      f(l+i) = f(l+i) - sum * 0.5d0
                    end do
                  end if
                end if


                if ( .not. direct) then
                  kr = kr + 10
                end if


              else if (jba >= 3 .and. iab == 1) then
                if (calci .or. calcj) then
                  !
                  !                         HEAVY-ATOM - LIGHT-ATOM
                  !
                  !   COULOMB TERMS
                  !
                  sumdia = 0.d0
                  sumoff = 0.d0
                  l = kij
                  lj = sp_diag(jj)
                  li = sp_diag(ii) + 1
                  k = 0

                  if (direct) then

                    do i = 1, 4
                      do j = 1, i - 1
                        k = k + 1
                        lj = lj + 1
                        fd(cmap(lj)) = fd(cmap(lj)) + ptot(li) * wjloc(k)
                        sumoff = sumoff + ptot(lj) * wjloc(k)
                      end do
                      lj = lj + 1
                      k = k + 1
                      fd(cmap(lj)) = fd(cmap(lj)) + ptot(li) * wjloc(k)
                      sumdia = sumdia + ptot(lj) * wjloc(k)
                    end do !
                    fd(cmap(li)) = fd(cmap(li)) + sumoff * 2.d0 + sumdia
                    !
                    !  EXCHANGE TERMS
                    !
                    !  EXTRACT INTERSECTION OF ATOMS II AND JJ IN THE SPIN
                    !  DENSITY MATRIX
                    !
                    l = kij
                    k = 0
                    do i = 1, 4
                      sum = 0.d0
                      do j = 1, 4
                        k = k + 1
                        sum = sum + ptot(l+j) * wjloc(jindex(k))
                      end do
                      f(l+i) = f(l+i) - sum * 0.5d0
                    end do
                  else
                    do i = 1, 4
                      do j = 1, i - 1
                        k = k + 1
                        lj = lj + 1
                        fd(cmap(lj)) = fd(cmap(lj)) + ptot(li) * wj(kr+k)
                        sumoff = sumoff + ptot(lj) * wj(kr+k)
                      end do
                      lj = lj + 1
                      k = k + 1
                      fd(cmap(lj)) = fd(cmap(lj)) + ptot(li) * wj(kr+k)
                      sumdia = sumdia + ptot(lj) * wj(kr+k)
                    end do
                    fd(cmap(li)) = fd(cmap(li)) + sumoff * 2.d0 + sumdia
                    !
                    !  EXCHANGE TERMS
                    !
                    !  EXTRACT INTERSECTION OF ATOMS II AND JJ IN THE SPIN
                    !  DENSITY MATRIX
                    !
                    l = kij
                    k = 0
                    do i = 1, 4
                      sum = 0.d0
                      do j = 1, 4
                        k = k + 1
                        sum = sum + ptot(l+j) * wk(kr+jindex(k))
                      end do
                      f(l+i) = f(l+i) - sum * 0.5d0
                    end do
                  end if
                end if

                if ( .not. direct) then
                  kr = kr + 10
                end if

              else if (iab == 1 .and. jba == 1) then
                if (calci .or. calcj) then
                  !
                  !                         LIGHT-ATOM - LIGHT-ATOM
                  !
                  lii = sp_diag(ii) + 1
                  lij = kij + 1
                  ljj = sp_diag(jj) + 1
                     !
                  if (direct) then
                        !
                    fd(cmap(lii)) = fd(cmap(lii)) + ptot (ljj) * wjloc (1)!
                    if (ii /= jj) then
                      fd(cmap(ljj)) = fd(cmap(ljj)) + ptot(lii) * wjloc(1)
                      f(lij) = f(lij) - ptot(lij) * wjloc(1) * 0.5d0
                    end if
                  else

                    fd(cmap(lii)) = fd(cmap(lii)) + ptot(ljj) * wj(kr+1)
                    if (ii /= jj) then
                      fd(cmap(ljj)) = fd(cmap(ljj)) + ptot(lii) * wj(kr+1)
                      f(lij) = f(lij) - ptot(lij) * wk(kr+1) * 0.5d0
                    end if
                  end if
                end if
                if ( .not. direct) then
                  kr = kr + 1
                end if
              end if
            else
              !
              !   Use point-charge approximation
              !
              i1 = sp_diag(ii)
              j1 = sp_diag(jj)

              if (iorbs(ii)*iorbs(jj) > 0 .and. .not. l_ewald) then  ! EWALD: no short-range term beyond CUTOF2

                if (calci .or. calcj) then

                  if (semidr) then
                    dx = coord(1, ii) - coord(1, jj)
                    dy = coord(2, ii) - coord(2, jj)
                    dz = coord(3, ii) - coord(3, jj)

                    r2 = dx * dx + dy * dy + dz * dz
                    ni = nat(ii)
                    nj = nat(jj)
                    aee = 0.5d0 / am(ni) + 0.5d0 / am(nj)
                    if (l_feather .or. l_ewald) then
                      rij = sqrt(r2)
                      call to_point(rij, point, const)
                      w1 = ev / Sqrt (r2/(a0**2)+aee**2)
                      w1 = w1*const + (1.d0 - const)*point
                    else
                      w1 = ev / Sqrt (r2/(a0**2)+aee**2)
                    end if
                  else
                    w1 = wj(kr+1)
                  end if
                  !
                  !   MONOPOLE
                  !
                  do i = 1, iorbs(ii)
                    i1 = i1 + i
                    fd(cmap(i1)) = fd(cmap(i1)) + qe(jj) * w1
                  end do
                  do j = 1, iorbs(jj)
                    j1 = j1 + j
                    fd(cmap(j1)) = fd(cmap(j1)) + qe(ii) * w1
                  end do
                  i1 = sp_diag(ii)
                  j1 = sp_diag(jj)
                end if

                if ( .not. semidr) then
                  kr = kr + 1
                end if
                  !
                if (kij ==-2) then
                  !
                  !   DIPOLE, IF NEEDED
                  !
                  if ((calci .or. calcj) .and. semidr) then
                    r = Sqrt (r2)
                    dx = dx / r
                    dy = dy / r
                    dz = dz / r
                    if (Abs (dz) > 0.99999999d0) then
                      dz = Sign (1.d0, dz)
                    end if

                    if (iorbs(ii) > 1) then

                      da = dd(ni)
                      ade = 0.5d0 / ad(ni) + 0.5d0 / am(nj)
                      rp = Sqrt ((r/a0+da)**2+ade**2)
                      rm = Sqrt ((r/a0-da)**2+ade**2)
                      ri2 = ev * (0.5d0/rp-0.5d0/rm)
                      if (l_feather .or. l_ewald) then
                        call to_point(r, point, const)
                        ri2 = ri2*const
                      end if

                      w5 = ri2 * dx
                      w6 = ri2 * dy
                      w7 = ri2 * dz
                    end if

                    if (iorbs(jj) > 1) then

                      da = dd(nj)
                      ade = 0.5d0 / am(ni) + 0.5d0 / ad(nj)
                      rp = Sqrt ((r/a0+da)**2+ade**2)
                      rm = Sqrt ((r/a0-da)**2+ade**2)
                      ri5 = -ev * (0.5d0/rp-0.5d0/rm)
                      if (l_feather .or. l_ewald) then
                        call to_point(r, point, const)
                        ri5 = ri5*const
                      end if
                      w2 = ri5 * dx
                      w3 = ri5 * dy
                      w4 = ri5 * dz
                    end if
                  end if

                  if (iorbs(ii) > 1) then
                    if (iorbs(jj) > 1) then
                      if (calci .or. calcj) then
                        if ( .not. semidr) then
                          w2 = wj(kr+1)
                          w3 = wj(kr+2)
                          w4 = wj(kr+3)
                          w5 = wj(kr+4)
                          w6 = wj(kr+5)
                          w7 = wj(kr+6)
                        end if
                        fd(cmap(j1+2)) = fd(cmap(j1+2)) + qe(ii) * w2
                        fd(cmap(j1+4)) = fd(cmap(j1+4)) + qe(ii) * w3
                        fd(cmap(j1+7)) = fd(cmap(j1+7)) + qe(ii) * w4
                        fd(cmap(i1+2)) = fd(cmap(i1+2)) + qe(jj) * w5
                        fd(cmap(i1+4)) = fd(cmap(i1+4)) + qe(jj) * w6
                        fd(cmap(i1+7)) = fd(cmap(i1+7)) + qe(jj) * w7

                        fd(cmap(j1 +1)) = fd(cmap(j1 +1)) + ptot(i1+2) * w5 *2
                        fd(cmap(j1 +3)) = fd(cmap(j1 +3)) + ptot(i1+2) * w5 *2
                        fd(cmap(j1 +6)) = fd(cmap(j1 +6)) + ptot(i1+2) * w5 *2
                        fd(cmap(j1+10)) = fd(cmap(j1+10)) + ptot(i1+2) * w5 *2

                        fd(cmap(j1 +1)) = fd(cmap(j1 +1)) + ptot(i1+4) * w6 *2
                        fd(cmap(j1 +3)) = fd(cmap(j1 +3)) + ptot(i1+4) * w6 *2
                        fd(cmap(j1 +6)) = fd(cmap(j1 +6)) + ptot(i1+4) * w6 *2
                        fd(cmap(j1+10)) = fd(cmap(j1+10)) + ptot(i1+4) * w6 *2

                        fd(cmap(j1 +1)) = fd(cmap(j1 +1)) + ptot(i1+7) * w7 *2
                        fd(cmap(j1 +3)) = fd(cmap(j1 +3)) + ptot(i1+7) * w7 *2
                        fd(cmap(j1 +6)) = fd(cmap(j1 +6)) + ptot(i1+7) * w7 *2
                        fd(cmap(j1+10)) = fd(cmap(j1+10)) + ptot(i1+7) * w7 *2

                        fd(cmap(i1 +1)) = fd(cmap(i1 +1)) + ptot(j1+2) * w2 *2
                        fd(cmap(i1 +3)) = fd(cmap(i1 +3)) + ptot(j1+2) * w2 *2
                        fd(cmap(i1 +6)) = fd(cmap(i1 +6)) + ptot(j1+2) * w2 *2
                        fd(cmap(i1+10)) = fd(cmap(i1+10)) + ptot(j1+2) * w2 *2

                        fd(cmap(i1 +1)) = fd(cmap(i1 +1)) + ptot(j1+4) * w3 *2
                        fd(cmap(i1 +3)) = fd(cmap(i1 +3)) + ptot(j1+4) * w3 *2
                        fd(cmap(i1 +6)) = fd(cmap(i1 +6)) + ptot(j1+4) * w3 *2
                        fd(cmap(i1+10)) = fd(cmap(i1+10)) + ptot(j1+4) * w3 *2

                        fd(cmap(i1 +1)) = fd(cmap(i1 +1)) + ptot(j1+7) * w4 *2
                        fd(cmap(i1 +3)) = fd(cmap(i1 +3)) + ptot(j1+7) * w4 *2
                        fd(cmap(i1 +6)) = fd(cmap(i1 +6)) + ptot(j1+7) * w4 *2
                        fd(cmap(i1+10)) = fd(cmap(i1+10)) + ptot(j1+7) * w4 *2
                      end if

                      if ( .not. semidr) then
                        kr = kr + 6
                      end if
                    else
                      if (calci .or. calcj) then
                        if ( .not. semidr) then
                          w5 = wj(kr+1)
                          w6 = wj(kr+2)
                          w7 = wj(kr+3)
                        end if
                        fd(cmap(i1+2)) = fd(cmap(i1+2)) + qe(jj) * w5
                        fd(cmap(i1+4)) = fd(cmap(i1+4)) + qe(jj) * w6
                        fd(cmap(i1+7)) = fd(cmap(i1+7)) + qe(jj) * w7

                        fd(cmap(j1 +1)) = fd(cmap(j1 +1)) + ptot(i1+2) * w5 *2

                        fd(cmap(j1 +1)) = fd(cmap(j1 +1)) + ptot(i1+4) * w6 *2

                        fd(cmap(j1 +1)) = fd(cmap(j1 +1)) + ptot(i1+7) * w7 *2
                      end if
                      if ( .not. semidr) then
                        kr = kr + 3
                      end if
                    end if
                  else if (iorbs(jj) > 1) then
                    if (calci .or. calcj) then
                      if ( .not. semidr) then
                        w2 = wj(kr+1)
                        w3 = wj(kr+2)
                        w4 = wj(kr+3)
                      end if
                      fd(cmap(j1+2)) = fd(cmap(j1+2)) + qe(ii) * w2
                      fd(cmap(j1+4)) = fd(cmap(j1+4)) + qe(ii) * w3
                      fd(cmap(j1+7)) = fd(cmap(j1+7)) + qe(ii) * w4

                      fd(cmap(i1 +1)) = fd(cmap(i1 +1)) + ptot(j1+2) * w2 *2

                      fd(cmap(i1 +1)) = fd(cmap(i1 +1)) + ptot(j1+4) * w3 *2

                      fd(cmap(i1 +1)) = fd(cmap(i1 +1)) + ptot(j1+7) * w4 *2
                    end if
                    if ( .not. semidr) then
                      kr = kr + 3
                    end if
                  end if
                end if
              end if
            end if
          end do
          if (.not. direct) then
            i = sp_diag(ii) + 1
            ilim = (iab*(iab+1)) / 2
            call fock1_for_MOZYME (fd(cmap(i)), ptot(i), wj(kr+1), kr, iab, ilim)
          end if
        end if
      kren(ii) = kr
    end do
      fdc(1:ndiag, ib) = fd(1:ndiag)
    end do
!$omp end do
    deallocate (fd, wrt)
!$omp do schedule(static)
    do kd = 1, ndiag
      sum = fdc(kd, 1)
      do ia = 2, nb
        sum = sum + fdc(kd, ia)
      end do
      f(dpos(kd)) = sum
    end do
!$omp end do
!$omp end parallel
    if (.not. direct) then
      do ii = 1, numat
        if (iorbs(ii) /= 0 .and. kren(ii) /= krst(ii+1)) then
          write (0, *) " FOCK2Z OpenMP: integral offset mismatch at atom", ii, kren(ii), krst(ii+1)
          call mopend ("Internal error in OpenMP Fock build (integral offsets)")
        end if
      end do
    end if
    deallocate (calcia, calcjr, krst, kren, dpos, fdc)
    if (direct) then
      kr = 0
      ired = 1
      do ii = 1, numat
          iab = iorbs(ii)
          if (iab /= 0) then
            i = sp_diag(ii) + 1
            ilim = (iab*(iab+1)) / 2
            call fock1_for_MOZYME (f(i), ptot(i), wj(kr+1), kr, iab, ilim)
          end if
      end do
    end if
   !
    if (mode == -1) f = -f
    if (l_ewald .and. mode == 0) call ewald_fock_MOZYME(f, qe)
   ! The following routine adds the dielectric correction to F.
    if (useps .and. mode == 0) call addfckz()
end subroutine fz2n
subroutine focd2z (iab, jba, fii, fjj, fij, pii, pjj, pij, wj, wk, &
     & diagonal, kr)
   !
   !.. Implicit Declarations ..
    implicit none
   !
   !.. Formal Arguments ..
    logical, intent (in) :: diagonal
    integer, intent (in) :: iab, jba
    integer, intent (inout) :: kr
    double precision, dimension ((iab*(iab+1))/2*(jba*(jba+1))/2), &
         & intent (in) :: wj, wk
    double precision, dimension ((iab*(iab+1))/2), intent (in) :: pii
    double precision, dimension ((iab*(iab+1))/2), intent (inout) :: fii
    double precision, dimension ((jba*(jba+1))/2), intent (in) :: pjj
    double precision, dimension ((jba*(jba+1))/2), intent (inout) :: fjj
    double precision, dimension (iab*jba), intent (in) :: pij
    double precision, dimension (iab*jba), intent (inout) :: fij
!.
    integer :: i, ij, ik, il, j, jk, jl, k, ka, kc, kl, l, loop
    double precision :: a, aa, bb
   !***********************************************************************
   !
   ! FOCKD2 FORMS THE TWO-ELECTRON TWO-CENTER REPULSION PART OF THE FOCK
   ! MATRIX
   ! ON INPUT  PTOT = TOTAL DENSITY MATRIX.
   !           P    = ALPHA OR BETA DENSITY MATRIX.
   !           W    = TWO-ELECTRON INTEGRAL MATRIX.
   !
   !  ON OUTPUT F   = PARTIAL FOCK MATRIX
   !***********************************************************************
    loop = 0
    do i = 1, iab
      ka = (i*(i-1)) / 2
      aa = 2.0d00
      do j = 1, i
        if (i == j) then
          aa = 1.0d00
        end if
        ij = ka + j
        do k = 1, jba
          kc = (k*(k-1)) / 2
          bb = 2.0d00
          do l = 1, k
            if (k == l) then
              bb = 1.0d00
            end if
            kl = kc + l
            loop = loop + 1
            a = wj(loop)
            fii(ij) = fii(ij) + bb * a * pjj(kl)
            if ( .not. diagonal) then
              fjj(kl) = fjj(kl) + aa * a * pii(ij)
              a = wk(loop) * aa * bb * 0.125d0
              ik = (i-1) * jba + k
              il = (i-1) * jba + l
              jk = (j-1) * jba + k
              jl = (j-1) * jba + l
              fij(ik) = fij(ik) - a * pij(jl)
              fij(il) = fij(il) - a * pij(jk)
              fij(jk) = fij(jk) - a * pij(il)
              fij(jl) = fij(jl) - a * pij(ik)
            end if
          end do
        end do
      end do
    end do
    kr = kr + loop
end subroutine focd2z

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

module ewald_C
!
!  Ewald summation of the Coulomb interaction between point charges in a
!  three-dimensional periodic cell (plain Ewald, no FFT).
!
!  For charges q_A at positions r_A in a cell whose lattice vectors are the
!  columns of h (tvec in MOPAC), the energy is
!
!     E = 1/2 sum_A sum_B q_A q_B Phi_AB
!
!     Phi_AB = sum_n' erfc(alpha |d|)/|d|                   d = r_B + h n - r_A
!            + (4 pi/V) sum_(k /= 0) exp(-k^2/(4 alpha^2))/k^2 cos(k.(r_B - r_A))
!            - delta_AB 2 alpha/sqrt(pi)
!            - pi/(V alpha^2)                               (neutralizing background)
!
!  where the prime excludes n = 0 when A = B.  Phi is the potential of a
!  periodic lattice of unit charges, so Phi does not depend on alpha.
!
!  Units: Angstrom and electron charges; energies are returned in e^2/Angstrom
!  and potentials in e/Angstrom.  Multiply by ev*a0 (14.3996 eV Angstrom)
!  for eV.
!
!  Use:
!     call ewald_setup(n, xyz, h, tol, rcut, alpha)    once per geometry
!     call ewald_potential(n, q, v)                    v_A = sum_B Phi_AB q_B
!     call ewald_energy_gradient(n, xyz, q, e, g, dedh) energy, dE/dr_A, dE/dh
!                                                       (dE/dh at fixed Cartesian r)
!
  implicit none
  private
  public :: ewald_setup, ewald_potential, ewald_energy_gradient, ewald_cleanup
  public :: ew_alpha, ew_rcut, ew_kcut, ew_nk, ew_npair, ew_volume, ew_tol, ew_rsr2
!
!  ew_tol  tolerance of the Ewald sums (keyword EWALD=n)
!  ew_rsr2 square of the cutoff for the short-range (NDDO minus point-charge) terms
!
  double precision, save :: ew_alpha = 0.d0, ew_rcut = 0.d0, ew_kcut = 0.d0, &
    ew_volume = 0.d0, ew_tol = 1.d-8, ew_rsr2 = 9.9d0**2
  integer, save :: ew_nk = 0, ew_npair = 0
  double precision, save :: h_save(3,3), hinv(3,3)
  integer, save :: mmax(3)
!
!  k-vectors in a half space (k and -k are counted together)
!
  integer, allocatable, save :: kint(:,:)
  double precision, allocatable, save :: kvec(:,:), kfac(:)
!
!  Real-space pair list: unordered pairs (i <= j), w = sum over images of erfc(alpha d)/d
!
  integer, allocatable, save :: pi_list(:), pj_list(:)
  double precision, allocatable, save :: w_list(:)
!
!  The pairs are stored by rows: those of atom a (a <= b) are pstart(a) .. pstart(a+1)-1.
!  lo_ip(lo_start(x) .. lo_start(x+1)-1) are the pairs (a, x) with a < x, in increasing
!  order, so that each atom's real-space potential can be summed on its own, in the
!  order of the serial sum over the pair list.
!
  integer, allocatable, save :: pstart(:), lo_start(:), lo_ip(:)
!
!  Phase factors exp(2 pi i m s_A(j)) for m = 0..mmax(j), j = 1..3
!
  complex(kind(1.d0)), allocatable, save :: eik1(:,:), eik2(:,:), eik3(:,:)
!
  double precision, parameter :: pi = 3.14159265358979323846d0
  double precision, parameter :: twopi = 2.d0*pi
!
contains
!
  subroutine ewald_cleanup()
    if (allocated(kint)) deallocate(kint)
    if (allocated(kvec)) deallocate(kvec)
    if (allocated(kfac)) deallocate(kfac)
    if (allocated(pi_list)) deallocate(pi_list)
    if (allocated(pj_list)) deallocate(pj_list)
    if (allocated(w_list)) deallocate(w_list)
    if (allocated(pstart)) deallocate(pstart)
    if (allocated(lo_start)) deallocate(lo_start)
    if (allocated(lo_ip)) deallocate(lo_ip)
    if (allocated(eik1)) deallocate(eik1)
    if (allocated(eik2)) deallocate(eik2)
    if (allocated(eik3)) deallocate(eik3)
    ew_nk = 0
    ew_npair = 0
  end subroutine ewald_cleanup
!
  subroutine invert3(h, hi, det)
    double precision, intent(in) :: h(3,3)
    double precision, intent(out) :: hi(3,3), det
    hi(1,1) = h(2,2)*h(3,3) - h(2,3)*h(3,2)
    hi(1,2) = h(1,3)*h(3,2) - h(1,2)*h(3,3)
    hi(1,3) = h(1,2)*h(2,3) - h(1,3)*h(2,2)
    hi(2,1) = h(2,3)*h(3,1) - h(2,1)*h(3,3)
    hi(2,2) = h(1,1)*h(3,3) - h(1,3)*h(3,1)
    hi(2,3) = h(1,3)*h(2,1) - h(1,1)*h(2,3)
    hi(3,1) = h(2,1)*h(3,2) - h(2,2)*h(3,1)
    hi(3,2) = h(1,2)*h(3,1) - h(1,1)*h(3,2)
    hi(3,3) = h(1,1)*h(2,2) - h(1,2)*h(2,1)
    det = h(1,1)*hi(1,1) + h(1,2)*hi(2,1) + h(1,3)*hi(3,1)
    hi = hi/det
  end subroutine invert3
!
  subroutine ewald_setup(n, xyz, h, tol, rcut_in, alpha_in)
!
!  n        number of charges
!  xyz      Cartesian positions (Angstrom)
!  h        lattice vectors as columns (Angstrom)
!  tol      target relative accuracy of the real- and reciprocal-space terms
!           (erfc(alpha rcut) and exp(-kcut^2/(4 alpha^2)) are about tol)
!  rcut_in  real-space cutoff; <= 0 means choose from the cell and n
!  alpha_in Ewald exponent; <= 0 means choose from rcut
!
    integer, intent(in) :: n
    double precision, intent(in) :: xyz(3,n), h(3,3), tol, rcut_in, alpha_in
    double precision :: det, eta, s, bnorm(3), anorm(3), kk(3), k2
    integer :: m1, m2, m3, nk, j, a
    complex(kind(1.d0)), allocatable :: etmp(:)
    eta = sqrt(-log(tol))
    ew_tol = tol
    h_save = h
    call invert3(h, hinv, det)
    ew_volume = abs(det)
    do j = 1, 3
      bnorm(j) = sqrt(hinv(j,1)**2 + hinv(j,2)**2 + hinv(j,3)**2)  ! 1/(distance between lattice planes)
      anorm(j) = sqrt(h(1,j)**2 + h(2,j)**2 + h(3,j)**2)
    end do
!
!  Choice of alpha.  The real-space work grows as rcut^3 and the reciprocal-space
!  work as kcut^3 V, kcut = 2 alpha eta.  The optimum (Perram, Petersen, de Leeuw)
!  is alpha = sqrt(pi) (c n/V^2)^(1/6); c weighs the cost of a reciprocal-space
!  term against a real-space term.  rcut is kept between 8 and 14 Angstrom.
!
    if (alpha_in > 0.d0) then
      ew_alpha = alpha_in
      ew_rcut = eta/ew_alpha
      if (rcut_in > 0.d0) ew_rcut = rcut_in
    else if (rcut_in > 0.d0) then
      ew_rcut = rcut_in
      ew_alpha = eta/ew_rcut
    else
      ew_alpha = sqrt(pi)*(3.d0*dble(n)/ew_volume**2)**(1.d0/6.d0)
      ew_rcut = eta/ew_alpha
      ew_rcut = min(max(ew_rcut, 8.d0), 14.d0)
      ew_alpha = eta/ew_rcut
    end if
    ew_kcut = 2.d0*ew_alpha*eta
!
!  Reciprocal lattice: k = 2 pi (m1 b1 + m2 b2 + m3 b3), b_j = row j of h^-1.
!  |m_j| <= kcut |a_j|/(2 pi)
!
    do j = 1, 3
      mmax(j) = int(ew_kcut*anorm(j)/twopi) + 1
    end do
    if (allocated(kint)) deallocate(kint, kvec, kfac)
    nk = 0
    do m1 = 0, mmax(1)
      do m2 = -mmax(2), mmax(2)
        do m3 = -mmax(3), mmax(3)
          if (m1 == 0 .and. (m2 < 0 .or. (m2 == 0 .and. m3 <= 0))) cycle
          kk = twopi*(m1*hinv(1,:) + m2*hinv(2,:) + m3*hinv(3,:))
          k2 = kk(1)**2 + kk(2)**2 + kk(3)**2
          if (k2 > ew_kcut**2) cycle
          nk = nk + 1
        end do
      end do
    end do
    ew_nk = nk
    allocate(kint(3,nk), kvec(3,nk), kfac(nk))
    nk = 0
    do m1 = 0, mmax(1)
      do m2 = -mmax(2), mmax(2)
        do m3 = -mmax(3), mmax(3)
          if (m1 == 0 .and. (m2 < 0 .or. (m2 == 0 .and. m3 <= 0))) cycle
          kk = twopi*(m1*hinv(1,:) + m2*hinv(2,:) + m3*hinv(3,:))
          k2 = kk(1)**2 + kk(2)**2 + kk(3)**2
          if (k2 > ew_kcut**2) cycle
          nk = nk + 1
          kint(:,nk) = (/m1, m2, m3/)
          kvec(:,nk) = kk
!         half space: factor 2 * 4 pi/V
          kfac(nk) = 8.d0*pi/ew_volume*exp(-k2/(4.d0*ew_alpha**2))/k2
        end do
      end do
    end do
!
!  Phase factors for the current positions
!
    if (allocated(eik1)) deallocate(eik1, eik2, eik3)
    allocate(eik1(n, -mmax(1):mmax(1)), eik2(n, -mmax(2):mmax(2)), eik3(n, -mmax(3):mmax(3)))
!$omp parallel default(shared) private(a, s, etmp)
    allocate(etmp(-maxval(mmax):maxval(mmax)))
!$omp do schedule(static)
    do a = 1, n
      s = twopi*(hinv(1,1)*xyz(1,a) + hinv(1,2)*xyz(2,a) + hinv(1,3)*xyz(3,a))
      call phases(etmp(-mmax(1):mmax(1)), mmax(1), s)
      eik1(a,:) = etmp(-mmax(1):mmax(1))
      s = twopi*(hinv(2,1)*xyz(1,a) + hinv(2,2)*xyz(2,a) + hinv(2,3)*xyz(3,a))
      call phases(etmp(-mmax(2):mmax(2)), mmax(2), s)
      eik2(a,:) = etmp(-mmax(2):mmax(2))
      s = twopi*(hinv(3,1)*xyz(1,a) + hinv(3,2)*xyz(2,a) + hinv(3,3)*xyz(3,a))
      call phases(etmp(-mmax(3):mmax(3)), mmax(3), s)
      eik3(a,:) = etmp(-mmax(3):mmax(3))
    end do
!$omp end do
    deallocate(etmp)
!$omp end parallel
!
!  Real-space pair list
!
    call build_pairs(n, xyz, bnorm)
  end subroutine ewald_setup
!
  subroutine phases(e, m, s)
    integer, intent(in) :: m
    complex(kind(1.d0)), intent(inout) :: e(-m:)
    double precision, intent(in) :: s
    integer :: i
    e(0) = (1.d0, 0.d0)
    do i = 1, m
      e(i) = cmplx(cos(i*s), sin(i*s), kind(1.d0))
      e(-i) = conjg(e(i))
    end do
  end subroutine phases
!
  subroutine bin_setup(n, xyz, bnorm, nb, dmax, ibin, frac)
!
!  Assign atoms to bins in fractional coordinates.  Bins along j have width
!  1/nb(j) in fractional units; two atoms whose bins differ by more than
!  dmax(j) bins along j are farther apart than rcut in every image.
!
    integer, intent(in) :: n
    double precision, intent(in) :: xyz(3,n), bnorm(3)
    integer, intent(out) :: nb(3), dmax(3), ibin(3,n)
    double precision, intent(out) :: frac(3,n)
    integer :: j, a
    do j = 1, 3
!     a bin is at least rcut/2 wide (in plane spacing), and at most 50 bins
      nb(j) = max(1, min(50, int(2.d0/(ew_rcut*bnorm(j)))))
      dmax(j) = int(ew_rcut*bnorm(j)*nb(j)) + 1
    end do
    do a = 1, n
      do j = 1, 3
        frac(j,a) = hinv(j,1)*xyz(1,a) + hinv(j,2)*xyz(2,a) + hinv(j,3)*xyz(3,a)
        frac(j,a) = frac(j,a) - floor(frac(j,a))
        ibin(j,a) = min(nb(j) - 1, int(frac(j,a)*nb(j)))
      end do
    end do
  end subroutine bin_setup
!
  subroutine bin_lists(n, nb, ibin, head, next)
    integer, intent(in) :: n, nb(3), ibin(3,n)
    integer, intent(out) :: head(0:nb(1)-1, 0:nb(2)-1, 0:nb(3)-1), next(n)
    integer :: a
    head = 0
    do a = n, 1, -1
      next(a) = head(ibin(1,a), ibin(2,a), ibin(3,a))
      head(ibin(1,a), ibin(2,a), ibin(3,a)) = a
    end do
  end subroutine bin_lists
!
  integer function ew_block(n, nt)
!
!  Atoms per block in the reciprocal-space sums: small enough for a block's phase
!  factors to stay in cache, and at least about four blocks per thread.  The results do
!  not depend on it.
!
    integer, intent(in) :: n, nt
    ew_block = max(32, min(512, n/(4*max(nt, 1))))
  end function ew_block
!
  subroutine scan_row(a, n, nb, dmax, ibin, frac, head, next, rc2, want_w, hit, touched, acc, ntouch)
!
!  Partners b >= a of atom a closer than rcut in some image, in the order the bins are
!  visited; with want_w, acc(b) is the sum over images of erfc(alpha r)/r.  hit and acc
!  must be clear on entry; the caller clears them for the touched atoms.
!
    integer, intent(in) :: a, n, nb(3), dmax(3), ibin(3,n), head(0:nb(1)-1, 0:nb(2)-1, 0:nb(3)-1), &
      next(n)
    double precision, intent(in) :: frac(3,n), rc2
    logical, intent(in) :: want_w
    logical, intent(inout) :: hit(n)
    integer, intent(inout) :: touched(n)
    double precision, intent(inout) :: acc(n)
    integer, intent(out) :: ntouch
    integer :: b, d1, d2, d3, c1, c2, c3, s1, s2, s3
    double precision :: ds(3), dv(3), r2, r
    ntouch = 0
    do d1 = -dmax(1), dmax(1)
      c1 = ibin(1,a) + d1
      s1 = floor(dble(c1)/nb(1))
      c1 = c1 - s1*nb(1)
      do d2 = -dmax(2), dmax(2)
        c2 = ibin(2,a) + d2
        s2 = floor(dble(c2)/nb(2))
        c2 = c2 - s2*nb(2)
        do d3 = -dmax(3), dmax(3)
          c3 = ibin(3,a) + d3
          s3 = floor(dble(c3)/nb(3))
          c3 = c3 - s3*nb(3)
          b = head(c1, c2, c3)
          do while (b /= 0)
            if (b >= a) then
!             fractional separation, image shift (s1,s2,s3)
              ds = frac(:,b) + (/dble(s1), dble(s2), dble(s3)/) - frac(:,a)
              dv = h_save(:,1)*ds(1) + h_save(:,2)*ds(2) + h_save(:,3)*ds(3)
              r2 = dv(1)**2 + dv(2)**2 + dv(3)**2
              if (r2 < rc2 .and. r2 > 1.d-12) then
                if (.not. hit(b)) then
                  hit(b) = .true.
                  ntouch = ntouch + 1
                  touched(ntouch) = b
                end if
                if (want_w) then
                  r = sqrt(r2)
                  acc(b) = acc(b) + erfc(ew_alpha*r)/r
                end if
              end if
            end if
            b = next(b)
          end do
        end do
      end do
    end do
  end subroutine scan_row
!
  subroutine build_pairs(n, xyz, bnorm)
!
!  Real-space pair list, by rows of atoms.  Pass 1 counts each atom's partners, pass 2
!  stores them at the row offsets, so the list is the same whatever the number of
!  threads.  Then the transposed index of the pairs below the diagonal (lo_ip).
!
!$  use omp_lib
    integer, intent(in) :: n
    double precision, intent(in) :: xyz(3,n), bnorm(3)
    integer :: nb(3), dmax(3), a, b, npair, ntouch, i, ip, nt, nthr, ith, ab, ae, x, t, c, sc
    integer, allocatable :: ibin(:,:), head(:,:,:), next(:), touched(:), cnt(:), cntt(:,:)
    double precision, allocatable :: frac(:,:), acc(:)
    double precision :: rc2
    logical, allocatable :: hit(:)
    allocate(ibin(3,n), frac(3,n), next(n), cnt(n))
    call bin_setup(n, xyz, bnorm, nb, dmax, ibin, frac)
    allocate(head(0:nb(1)-1, 0:nb(2)-1, 0:nb(3)-1))
    call bin_lists(n, nb, ibin, head, next)
    rc2 = ew_rcut**2
    if (allocated(pi_list)) deallocate(pi_list, pj_list, w_list)
    if (allocated(pstart)) deallocate(pstart)
    if (allocated(lo_start)) deallocate(lo_start)
    if (allocated(lo_ip)) deallocate(lo_ip)
    allocate(pstart(n + 1), lo_start(n + 1))
    nt = 1
!$  if (.not. omp_in_parallel()) nt = omp_get_max_threads()
    nthr = 1
!$omp parallel num_threads(nt) if (nt > 1) default(shared) &
!$omp   private(a, b, i, ip, ntouch, hit, touched, acc, ith, ab, ae, x, t, c, sc)
    allocate(hit(n), touched(n), acc(n))
    hit = .false.
    acc = 0.d0
!$omp do schedule(dynamic, 16)
    do a = 1, n
      call scan_row(a, n, nb, dmax, ibin, frac, head, next, rc2, .false., hit, touched, acc, ntouch)
      cnt(a) = ntouch
      do i = 1, ntouch
        hit(touched(i)) = .false.
      end do
    end do
!$omp end do
!$omp single
    pstart(1) = 1
    do a = 1, n
      pstart(a + 1) = pstart(a) + cnt(a)
    end do
    npair = pstart(n + 1) - 1
    ew_npair = npair
    allocate(pi_list(npair), pj_list(npair), w_list(npair))
!$  nthr = omp_get_num_threads()
    allocate(cntt(n, nthr))
!$omp end single
!$omp do schedule(dynamic, 16)
    do a = 1, n
      call scan_row(a, n, nb, dmax, ibin, frac, head, next, rc2, .true., hit, touched, acc, ntouch)
      ip = pstart(a) - 1
      do i = 1, ntouch
        b = touched(i)
        ip = ip + 1
        pi_list(ip) = a
        pj_list(ip) = b
        w_list(ip) = acc(b)
        acc(b) = 0.d0
        hit(b) = .false.
      end do
    end do
!$omp end do
    deallocate(hit, touched, acc)
!
!  Transposed index: each thread counts, then stores, the pairs (a, x), a < x, of a
!  contiguous range of rows a; the rows of x are filled thread by thread, so in
!  increasing order of the pair.
!
    ith = 1
!$  ith = omp_get_thread_num() + 1
    ab = 1 + ((ith - 1)*n)/nthr
    ae = (ith*n)/nthr
    cntt(:,ith) = 0
    do ip = pstart(ab), pstart(ae + 1) - 1
      x = pj_list(ip)
      if (pi_list(ip) < x) cntt(x,ith) = cntt(x,ith) + 1
    end do
!$omp barrier
!$omp do schedule(static)
    do x = 1, n
      sc = 0
      do t = 1, nthr
        c = cntt(x,t)
        cntt(x,t) = sc
        sc = sc + c
      end do
      lo_start(x + 1) = sc
    end do
!$omp end do
!$omp single
    lo_start(1) = 1
    do x = 1, n
      lo_start(x + 1) = lo_start(x) + lo_start(x + 1)
    end do
    allocate(lo_ip(max(1, lo_start(n + 1) - 1)))
!$omp end single
    do ip = pstart(ab), pstart(ae + 1) - 1
      x = pj_list(ip)
      if (pi_list(ip) < x) then
        lo_ip(lo_start(x) + cntt(x,ith)) = ip
        cntt(x,ith) = cntt(x,ith) + 1
      end if
    end do
!$omp end parallel
    deallocate(ibin, frac, next, cnt, head, cntt)
  end subroutine build_pairs
!
  subroutine structure_factors(n, q, nt, sk)
!
!  S(k) = sum_A q_A exp(i k.r_A) for all k.  The atoms are taken in blocks, in order;
!  within a block the k are shared out over the threads.  Each S(k) is summed over the
!  atoms in order, as in the serial sum.  Four k with the same (m1, m2) are summed
!  together, in separate accumulators, so that the additions overlap.
!
    integer, intent(in) :: n, nt
    double precision, intent(in) :: q(n)
    complex(kind(1.d0)), intent(out) :: sk(ew_nk)
    integer :: nblk, ib, a0, a1, a, i, k, k0, k1, ig, ng, m12(2), bs, m3a, m3b, m3c, m3d
    logical :: same
    complex(kind(1.d0)) :: s, s1, s2, s3, s4, tt
    complex(kind(1.d0)), allocatable :: t12b(:)
    bs = max(ew_block(n, nt), min(n, 1024))
    nblk = (n + bs - 1)/bs
    ng = (ew_nk + 3)/4
    sk = (0.d0, 0.d0)
!$omp parallel num_threads(nt) if (nt > 1) default(shared) &
!$omp   private(ib, a0, a1, a, i, k, k0, k1, ig, m12, same, m3a, m3b, m3c, m3d, s, s1, s2, s3, s4, tt, t12b)
    allocate(t12b(bs))
    do ib = 1, nblk
      a0 = (ib - 1)*bs + 1
      a1 = min(n, ib*bs)
      m12 = huge(1)
!$omp do schedule(static)
      do ig = 1, ng
        k0 = 4*(ig - 1) + 1
        k1 = min(ew_nk, k0 + 3)
        same = (k1 - k0 == 3)
        if (same) same = all(kint(1,k0+1:k1) == kint(1,k0)) .and. all(kint(2,k0+1:k1) == kint(2,k0))
        if (same) then
!         k runs over m3 fastest, so eik1*eik2 is reused along m3 (same rounding as the triple product)
          if (kint(1,k0) /= m12(1) .or. kint(2,k0) /= m12(2)) then
            m12 = kint(1:2,k0)
            t12b(1:a1-a0+1) = eik1(a0:a1,m12(1))*eik2(a0:a1,m12(2))
          end if
          m3a = kint(3,k0)
          m3b = kint(3,k0+1)
          m3c = kint(3,k0+2)
          m3d = kint(3,k0+3)
          s1 = sk(k0)
          s2 = sk(k0+1)
          s3 = sk(k0+2)
          s4 = sk(k0+3)
          do a = a0, a1
            i = a - a0 + 1
            tt = t12b(i)
            s1 = s1 + q(a)*(tt*eik3(a,m3a))
            s2 = s2 + q(a)*(tt*eik3(a,m3b))
            s3 = s3 + q(a)*(tt*eik3(a,m3c))
            s4 = s4 + q(a)*(tt*eik3(a,m3d))
          end do
          sk(k0) = s1
          sk(k0+1) = s2
          sk(k0+2) = s3
          sk(k0+3) = s4
        else
          do k = k0, k1
            if (kint(1,k) /= m12(1) .or. kint(2,k) /= m12(2)) then
              m12 = kint(1:2,k)
              t12b(1:a1-a0+1) = eik1(a0:a1,m12(1))*eik2(a0:a1,m12(2))
            end if
            s = sk(k)
            do a = a0, a1
              s = s + q(a)*(t12b(a-a0+1)*eik3(a,kint(3,k)))
            end do
            sk(k) = s
          end do
        end if
      end do
!$omp end do
    end do
    deallocate(t12b)
!$omp end parallel
  end subroutine structure_factors
!
  subroutine ewald_potential(n, q, v)
!
!  v_A = sum_B Phi_AB q_B for the geometry given to ewald_setup
!
!  Real space: each atom's potential is summed over its own pairs (lo_ip, then its row),
!  in the order of the serial sum over the pair list.  Reciprocal space: the structure
!  factors first, then the potentials in blocks of atoms, each atom summed over k in
!  order.  The result is the serial sum whatever the number of threads.
!
!$  use omp_lib
    integer, intent(in) :: n
    double precision, intent(in) :: q(n)
    double precision, intent(out) :: v(n)
    integer :: ip, b, x, j, k, nt, nblk, ib, a0, a1, i, m12(2), bs, m3
    double precision :: qtot, sacc, sr, si, kf
    complex(kind(1.d0)) :: t
    complex(kind(1.d0)), allocatable :: sk(:), t12b(:)
    double precision, allocatable :: vb(:)
    nt = 1
!$  if (.not. omp_in_parallel()) nt = omp_get_max_threads()
!$omp parallel do num_threads(nt) if (nt > 1) default(shared) schedule(dynamic, 64) &
!$omp   private(x, sacc, j, ip, b)
    do x = 1, n
      sacc = 0.d0
      do j = lo_start(x), lo_start(x + 1) - 1
        ip = lo_ip(j)
        sacc = sacc + w_list(ip)*q(pi_list(ip))
      end do
      do ip = pstart(x), pstart(x + 1) - 1
        b = pj_list(ip)
        if (b == x) then
          sacc = sacc + w_list(ip)*q(x)
        else
          sacc = sacc + w_list(ip)*q(b)
        end if
      end do
      v(x) = sacc
    end do
!$omp end parallel do
    qtot = sum(q)
    v = v - 2.d0*ew_alpha/sqrt(pi)*q - pi/(ew_volume*ew_alpha**2)*qtot
    if (ew_nk == 0) return
    allocate(sk(ew_nk))
    call structure_factors(n, q, nt, sk)
    bs = ew_block(n, nt)
    nblk = (n + bs - 1)/bs
!$omp parallel num_threads(nt) if (nt > 1) default(shared) &
!$omp   private(ib, a0, a1, i, k, m12, m3, t12b, vb, sr, si, kf, t)
    allocate(t12b(bs), vb(bs))
!$omp do schedule(dynamic, 1)
    do ib = 1, nblk
      a0 = (ib - 1)*bs + 1
      a1 = min(n, ib*bs)
      vb(1:a1-a0+1) = v(a0:a1)
      m12 = huge(1)
      do k = 1, ew_nk
        if (kint(1,k) /= m12(1) .or. kint(2,k) /= m12(2)) then
          m12 = kint(1:2,k)
          t12b(1:a1-a0+1) = eik1(a0:a1,m12(1))*eik2(a0:a1,m12(2))
        end if
        m3 = kint(3,k)
        sr = dble(sk(k))
        si = aimag(sk(k))
        kf = kfac(k)
        do i = 1, a1 - a0 + 1
          t = t12b(i)*eik3(a0+i-1,m3)
!         Re(conj(t) S)
          vb(i) = vb(i) + kf*(dble(t)*sr + aimag(t)*si)
        end do
      end do
      v(a0:a1) = vb(1:a1-a0+1)
    end do
!$omp end do
    deallocate(t12b, vb)
!$omp end parallel
    deallocate(sk)
  end subroutine ewald_potential
!
  subroutine ewald_energy_gradient(n, xyz, q, e, g, dedh)
!
!  e     = 1/2 sum q_A q_B Phi_AB
!  g     = dE/dr_A (Cartesian, at fixed lattice)
!  dedh  = dE/dh(c,k), derivative with respect to component c of lattice vector k,
!          at fixed Cartesian positions of the atoms in the central cell
!
!  Real space: each atom sums over its own ordered triples (A, B, n).  The triple
!  (B, A, -n) gives the opposite force, so dE/dr_A is twice the sum over A's own
!  triples; e and the strain derivative are summed per atom, then over the atoms in
!  order.  Reciprocal space as in ewald_potential.  The results do not depend on the
!  number of threads.
!
!$  use omp_lib
    integer, intent(in) :: n
    double precision, intent(in) :: xyz(3,n), q(n)
    double precision, intent(out) :: e, g(3,n), dedh(3,3)
    integer :: nb(3), dmax(3), a, b, d1, d2, d3, c1, c2, c3, s1, s2, s3, k, i, j, &
      nt, nblk, ib, a0, a1, m12(2), bs, m3
    integer, allocatable :: ibin(:,:), head(:,:,:), next(:)
    double precision, allocatable :: frac(:,:), ex(:), wvx(:,:,:), gb(:,:)
    double precision :: dv(3), ds(3), r2, r, rc2, f, fp, c, bnorm(3), wv(3,3), &
      qtot, k2, ek, sk2, det, hi(3,3), ga(3), ea, gsum(3), wva(3,3), sr, si, kf
    complex(kind(1.d0)) :: t
    complex(kind(1.d0)), allocatable :: sk(:), t12b(:)
    nt = 1
!$  if (.not. omp_in_parallel()) nt = omp_get_max_threads()
    do j = 1, 3
      bnorm(j) = sqrt(hinv(j,1)**2 + hinv(j,2)**2 + hinv(j,3)**2)
    end do
!
!  Real space
!
    allocate(ibin(3,n), frac(3,n), next(n), ex(n), wvx(3,3,n))
    call bin_setup(n, xyz, bnorm, nb, dmax, ibin, frac)
    allocate(head(0:nb(1)-1, 0:nb(2)-1, 0:nb(3)-1))
    call bin_lists(n, nb, ibin, head, next)
    rc2 = ew_rcut**2
!$omp parallel do num_threads(nt) if (nt > 1) default(shared) schedule(dynamic, 16) &
!$omp   private(a, b, d1, d2, d3, c1, c2, c3, s1, s2, s3, ds, dv, r2, r, f, fp, c, ga, ea, gsum, wva, i)
    do a = 1, n
      ea = 0.d0
      gsum = 0.d0
      wva = 0.d0
      do d1 = -dmax(1), dmax(1)
        c1 = ibin(1,a) + d1
        s1 = floor(dble(c1)/nb(1))
        c1 = c1 - s1*nb(1)
        do d2 = -dmax(2), dmax(2)
          c2 = ibin(2,a) + d2
          s2 = floor(dble(c2)/nb(2))
          c2 = c2 - s2*nb(2)
          do d3 = -dmax(3), dmax(3)
            c3 = ibin(3,a) + d3
            s3 = floor(dble(c3)/nb(3))
            c3 = c3 - s3*nb(3)
            b = head(c1, c2, c3)
            do while (b /= 0)
              ds = frac(:,b) + (/dble(s1), dble(s2), dble(s3)/) - frac(:,a)
              dv = h_save(:,1)*ds(1) + h_save(:,2)*ds(2) + h_save(:,3)*ds(3)
              r2 = dv(1)**2 + dv(2)**2 + dv(3)**2
              if (r2 < rc2 .and. r2 > 1.d-12) then
                r = sqrt(r2)
                f = erfc(ew_alpha*r)/r
                fp = -f/r - 2.d0*ew_alpha/sqrt(pi)*exp(-(ew_alpha*r)**2)/r
                c = 0.5d0*q(a)*q(b)
                ea = ea + c*f
!               d = r_B - r_A + image;  dE/dd = c fp d/r
                ga = c*fp*dv/r
                gsum = gsum + ga
                do i = 1, 3
                  wva(:,i) = wva(:,i) + ga*dv(i)
                end do
              end if
              b = next(b)
            end do
          end do
        end do
      end do
      ex(a) = ea
      g(:,a) = -2.d0*gsum
      wvx(:,:,a) = wva
    end do
!$omp end parallel do
    e = 0.d0
    wv = 0.d0
    do a = 1, n
      e = e + ex(a)
      wv = wv + wvx(:,:,a)
    end do
    deallocate(ibin, frac, next, head, ex, wvx)
!
!  Self and background
!
    qtot = sum(q)
    e = e - ew_alpha/sqrt(pi)*sum(q*q)
    ek = -pi/(2.d0*ew_volume*ew_alpha**2)*qtot**2
    e = e + ek
    do i = 1, 3
      wv(i,i) = wv(i,i) - ek      ! E_bg ~ 1/V
    end do
!
!  Reciprocal space: structure factors; energy and strain derivative over k in order;
!  forces in blocks of atoms, each atom summed over k in order.
!
    if (ew_nk > 0) then
      allocate(sk(ew_nk))
      call structure_factors(n, q, nt, sk)
      do k = 1, ew_nk
        sk2 = dble(sk(k))**2 + aimag(sk(k))**2
        ek = 0.5d0*kfac(k)*sk2
        e = e + ek
        k2 = kvec(1,k)**2 + kvec(2,k)**2 + kvec(3,k)**2
        c = 2.d0*(1.d0/(4.d0*ew_alpha**2) + 1.d0/k2)
        do i = 1, 3
          wv(i,i) = wv(i,i) - ek
          wv(:,i) = wv(:,i) + ek*c*kvec(:,k)*kvec(i,k)
        end do
      end do
      bs = ew_block(n, nt)
      nblk = (n + bs - 1)/bs
!$omp parallel num_threads(nt) if (nt > 1) default(shared) &
!$omp   private(ib, a0, a1, i, k, m12, m3, t12b, gb, sr, si, kf, t, c)
      allocate(t12b(bs), gb(3,bs))
!$omp do schedule(dynamic, 1)
      do ib = 1, nblk
        a0 = (ib - 1)*bs + 1
        a1 = min(n, ib*bs)
        gb(:,1:a1-a0+1) = g(:,a0:a1)
        m12 = huge(1)
        do k = 1, ew_nk
          if (kint(1,k) /= m12(1) .or. kint(2,k) /= m12(2)) then
            m12 = kint(1:2,k)
            t12b(1:a1-a0+1) = eik1(a0:a1,m12(1))*eik2(a0:a1,m12(2))
          end if
          m3 = kint(3,k)
          sr = dble(sk(k))
          si = aimag(sk(k))
          kf = kfac(k)
!         dE/dr_A = -kfac q_A k [sin(k.r_A) Re S - cos(k.r_A) Im S]
          do i = 1, a1 - a0 + 1
            t = t12b(i)*eik3(a0+i-1,m3)
            c = -kf*q(a0+i-1)*(aimag(t)*sr - dble(t)*si)
            gb(:,i) = gb(:,i) + c*kvec(:,k)
          end do
        end do
        g(:,a0:a1) = gb(:,1:a1-a0+1)
      end do
!$omp end do
      deallocate(t12b, gb)
!$omp end parallel
      deallocate(sk)
    end if
!
!  wv(a,b) = dE/d(eps_ab) for an affine strain (atoms move with the cell).
!  dE/dh at fixed r = (W - sum_A g_A r_A^T) h^-T
!
    do i = 1, 3
      do j = 1, 3
        wv(i,j) = wv(i,j) - sum(g(i,:)*xyz(j,:))
      end do
    end do
    call invert3(h_save, hi, det)
!   dedh = wv * hi^T ... (h^-T)(j,k) = hi(k,j)
    do i = 1, 3
      do k = 1, 3
        dedh(i,k) = sum(wv(i,:)*hi(k,:))
      end do
    end do
  end subroutine ewald_energy_gradient
!
end module ewald_C

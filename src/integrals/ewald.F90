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
    allocate(etmp(-maxval(mmax):maxval(mmax)))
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
    deallocate(etmp)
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
  subroutine build_pairs(n, xyz, bnorm)
    integer, intent(in) :: n
    double precision, intent(in) :: xyz(3,n), bnorm(3)
    integer :: nb(3), dmax(3), a, b, d1, d2, d3, c1, c2, c3, s1, s2, s3, npair, &
      ntouch, pass, i
    integer, allocatable :: ibin(:,:), head(:,:,:), next(:), touched(:)
    double precision, allocatable :: frac(:,:), acc(:)
    double precision :: dv(3), ds(3), r2, r, rc2
    logical, allocatable :: hit(:)
    allocate(ibin(3,n), frac(3,n), next(n), acc(n), hit(n), touched(n))
    call bin_setup(n, xyz, bnorm, nb, dmax, ibin, frac)
    allocate(head(0:nb(1)-1, 0:nb(2)-1, 0:nb(3)-1))
    call bin_lists(n, nb, ibin, head, next)
    rc2 = ew_rcut**2
    acc = 0.d0
    hit = .false.
    if (allocated(pi_list)) deallocate(pi_list, pj_list, w_list)
!
!  Pass 1 counts the pairs, pass 2 stores them
!
    do pass = 1, 2
      npair = 0
      do a = 1, n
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
!                 fractional separation, image shift (s1,s2,s3)
                  ds = frac(:,b) + (/dble(s1), dble(s2), dble(s3)/) - frac(:,a)
                  dv = h_save(:,1)*ds(1) + h_save(:,2)*ds(2) + h_save(:,3)*ds(3)
                  r2 = dv(1)**2 + dv(2)**2 + dv(3)**2
                  if (r2 < rc2 .and. r2 > 1.d-12) then
                    r = sqrt(r2)
                    if (.not. hit(b)) then
                      hit(b) = .true.
                      ntouch = ntouch + 1
                      touched(ntouch) = b
                    end if
                    acc(b) = acc(b) + erfc(ew_alpha*r)/r
                  end if
                end if
                b = next(b)
              end do
            end do
          end do
        end do
        do i = 1, ntouch
          b = touched(i)
          npair = npair + 1
          if (pass == 2) then
            pi_list(npair) = a
            pj_list(npair) = b
            w_list(npair) = acc(b)
          end if
          acc(b) = 0.d0
          hit(b) = .false.
        end do
      end do
      if (pass == 1) then
        ew_npair = npair
        allocate(pi_list(npair), pj_list(npair), w_list(npair))
      end if
    end do
    deallocate(ibin, frac, next, acc, hit, touched, head)
  end subroutine build_pairs
!
  subroutine ewald_potential(n, q, v)
!
!  v_A = sum_B Phi_AB q_B for the geometry given to ewald_setup
!
!  The reciprocal-space sum, O(n n_k), is shared out over the OpenMP threads in
!  contiguous blocks of k.  Each thread sums into its own copy of v; the first copy
!  starts from v, and the copies are added in thread order, so the result does not
!  depend on the scheduling and with one thread is the serial sum.
!
!$  use omp_lib
    integer, intent(in) :: n
    double precision, intent(in) :: q(n)
    double precision, intent(out) :: v(n)
    integer :: ip, a, b, k, nt, ith, it, m12(2)
    double precision :: qtot
    complex(kind(1.d0)) :: s
    complex(kind(1.d0)), allocatable :: t(:), t12(:)
    double precision, allocatable :: vt(:,:)
    v = 0.d0
    do ip = 1, ew_npair
      a = pi_list(ip)
      b = pj_list(ip)
      if (a == b) then
        v(a) = v(a) + w_list(ip)*q(a)
      else
        v(a) = v(a) + w_list(ip)*q(b)
        v(b) = v(b) + w_list(ip)*q(a)
      end if
    end do
    qtot = sum(q)
    v = v - 2.d0*ew_alpha/sqrt(pi)*q - pi/(ew_volume*ew_alpha**2)*qtot
    nt = 1
!$  if (.not. omp_in_parallel()) nt = omp_get_max_threads()
    allocate(vt(n, nt))
!$omp parallel num_threads(nt) default(shared) private(ith, k, s, t, t12, m12)
    ith = 1
!$  ith = omp_get_thread_num() + 1
    allocate(t(n), t12(n))
    if (ith == 1) then
      vt(:,1) = v
    else
      vt(:,ith) = 0.d0
    end if
    m12 = huge(1)
!$omp do schedule(static)
    do k = 1, ew_nk
!     k runs over m3 fastest, so eik1*eik2 is reused along m3 (same rounding as the triple product)
      if (kint(1,k) /= m12(1) .or. kint(2,k) /= m12(2)) then
        m12 = kint(1:2,k)
        t12 = eik1(:,m12(1))*eik2(:,m12(2))
      end if
      t = t12*eik3(:,kint(3,k))
      s = sum(q*t)
!     Re(conj(t) s)
      vt(:,ith) = vt(:,ith) + kfac(k)*(dble(t)*dble(s) + aimag(t)*aimag(s))
    end do
!$omp end do
    deallocate(t, t12)
!$omp end parallel
    v = vt(:,1)
    do it = 2, nt
      v = v + vt(:,it)
    end do
    deallocate(vt)
  end subroutine ewald_potential
!
  subroutine ewald_energy_gradient(n, xyz, q, e, g, dedh)
!
!  e     = 1/2 sum q_A q_B Phi_AB
!  g     = dE/dr_A (Cartesian, at fixed lattice)
!  dedh  = dE/dh(c,k), derivative with respect to component c of lattice vector k,
!          at fixed Cartesian positions of the atoms in the central cell
!
!$  use omp_lib
    integer, intent(in) :: n
    double precision, intent(in) :: xyz(3,n), q(n)
    double precision, intent(out) :: e, g(3,n), dedh(3,3)
    integer :: nb(3), dmax(3), a, b, d1, d2, d3, c1, c2, c3, s1, s2, s3, k, i, j, &
      nt, ith, it, m12(2)
    double precision, allocatable :: gt(:,:,:), et(:), wvt(:,:,:)
    complex(kind(1.d0)), allocatable :: t12(:)
    integer, allocatable :: ibin(:,:), head(:,:,:), next(:)
    double precision, allocatable :: frac(:,:)
    double precision :: dv(3), ds(3), r2, r, rc2, f, fp, c, bnorm(3), wv(3,3), &
      qtot, k2, ek, sk2, det, hi(3,3), ga(3)
    complex(kind(1.d0)) :: s
    complex(kind(1.d0)), allocatable :: t(:)
    e = 0.d0
    g = 0.d0
    wv = 0.d0
    do j = 1, 3
      bnorm(j) = sqrt(hinv(j,1)**2 + hinv(j,2)**2 + hinv(j,3)**2)
    end do
!
!  Real space, over ordered triples (A, B, n), each counted with 1/2
!
    allocate(ibin(3,n), frac(3,n), next(n))
    call bin_setup(n, xyz, bnorm, nb, dmax, ibin, frac)
    allocate(head(0:nb(1)-1, 0:nb(2)-1, 0:nb(3)-1))
    call bin_lists(n, nb, ibin, head, next)
    rc2 = ew_rcut**2
    do a = 1, n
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
                e = e + c*f
!               d = r_B - r_A + image;  dE/dd = c fp d/r
                ga = c*fp*dv/r
                g(:,a) = g(:,a) - ga
                g(:,b) = g(:,b) + ga
                do i = 1, 3
                  wv(:,i) = wv(:,i) + ga*dv(i)
                end do
              end if
              b = next(b)
            end do
          end do
        end do
      end do
    end do
    deallocate(ibin, frac, next, head)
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
!  Reciprocal space
!
!  Threaded over blocks of k as in ewald_potential: per-thread e, g and wv, the
!  first starting from the real-space values, added in thread order.
!
    nt = 1
!$  if (.not. omp_in_parallel()) nt = omp_get_max_threads()
    allocate(gt(3, n, nt), et(nt), wvt(3, 3, nt))
!$omp parallel num_threads(nt) default(shared) &
!$omp   private(ith, k, s, t, t12, m12, sk2, ek, a, c, k2, i)
    ith = 1
!$  ith = omp_get_thread_num() + 1
    allocate(t(n), t12(n))
    if (ith == 1) then
      et(1) = e
      gt(:,:,1) = g
      wvt(:,:,1) = wv
    else
      et(ith) = 0.d0
      gt(:,:,ith) = 0.d0
      wvt(:,:,ith) = 0.d0
    end if
    m12 = huge(1)
!$omp do schedule(static)
    do k = 1, ew_nk
      if (kint(1,k) /= m12(1) .or. kint(2,k) /= m12(2)) then
        m12 = kint(1:2,k)
        t12 = eik1(:,m12(1))*eik2(:,m12(2))
      end if
      t = t12*eik3(:,kint(3,k))
      s = sum(q*t)
      sk2 = dble(s)**2 + aimag(s)**2
      ek = 0.5d0*kfac(k)*sk2
      et(ith) = et(ith) + ek
!     dE/dr_A = -kfac q_A k [sin(k.r_A) Re S - cos(k.r_A) Im S]
      do a = 1, n
        c = -kfac(k)*q(a)*(aimag(t(a))*dble(s) - dble(t(a))*aimag(s))
        gt(:,a,ith) = gt(:,a,ith) + c*kvec(:,k)
      end do
      k2 = kvec(1,k)**2 + kvec(2,k)**2 + kvec(3,k)**2
      c = 2.d0*(1.d0/(4.d0*ew_alpha**2) + 1.d0/k2)
      do i = 1, 3
        wvt(i,i,ith) = wvt(i,i,ith) - ek
        wvt(:,i,ith) = wvt(:,i,ith) + ek*c*kvec(:,k)*kvec(i,k)
      end do
    end do
!$omp end do
    deallocate(t, t12)
!$omp end parallel
    e = et(1)
    g = gt(:,:,1)
    wv = wvt(:,:,1)
    do it = 2, nt
      e = e + et(it)
      g = g + gt(:,:,it)
      wv = wv + wvt(:,:,it)
    end do
    deallocate(gt, et, wvt)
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

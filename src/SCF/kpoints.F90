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

!
!  Sampling of the Brillouin zone (keyword KPOINTS) for conventional RHF calculations on
!  three-dimensional solids with EWALD.  PROTOTYPE: energy of one geometry only.
!
!  A Gamma-centred mesh n1 x n2 x n3 on a cell is equivalent to the Gamma point of the
!  n1 x n2 x n3 supercell.  Images of the cell are therefore put in nt = n1*n2*n3
!  classes (image indices modulo the mesh), and every interatomic matrix is stored as
!  M(mu,nu,t): mu on an atom in cell 0, nu on an atom in the cells of class t.
!
!  NDDO: the Coulomb, one-centre, and long-range (Ewald) terms need only the density
!  within an atom, which is the same in every cell, so FOCK2 supplies them, with its
!  exchange integrals set to zero.  Resonance and exchange are added here, by class.
!
module kpoints_C
  implicit none
  logical, save :: l_kpts = .false.            ! .true. if KPOINTS is used
  integer, save :: nkp(3) = 1                  ! k-point mesh
  double precision, save :: ksmear = 1.d-3     ! Fermi-Dirac width kT, eV
  double precision, allocatable, save :: hres(:,:,:)     ! resonance integrals
  double precision, allocatable, save :: wkt(:,:,:,:)    ! exchange integrals (pair index, atom i, atom j, class)
  double precision, allocatable, save :: pt(:,:,:)       ! total density matrix
  double precision, allocatable, save :: fsite(:,:)      ! one-centre blocks of the Fock matrix of the last SCF
  double precision, save :: kfermi = 0.d0                ! Fermi level of the last SCF, eV
  double precision, save :: kgap = 0.d0, kts = 0.d0      ! its band gap and its entropy term TS, eV
  double precision, parameter :: ktie = 1.d-4  ! images are at the same distance if r**2 differs by less, Angstrom**2
contains

subroutine kpoints_keywords()
!
!  Read KPOINTS and KSMEAR, and stop if the calculation cannot use them
!
  use molkst_C, only : keywrd, id, l_ewald, uhf, mozyme, nopen, nclose, nalpha, nbeta, nelecs, small_cell
  use common_arrays_C, only : tvec
  use cosmo_C, only : useps
  use chanel_C, only : iw
  integer :: i, j, k
  double precision :: vol, width
  double precision, external :: reada
  character :: text*80
  l_kpts = .false.
  nkp = 1
  i = index(keywrd, " KPOINTS")  ! "=(" has become "(" in KEYWRD
  if (i == 0) return
  text = keywrd(i + 8:)
  if (text(1:1) == "=") text = text(2:)
  j = index(text, ")")
  if (text(1:1) /= "(" .or. j == 0) then
    call mopend("KPOINTS must have the form KPOINTS=(n1,n2,n3)")
    return
  end if
  read (text(2:j - 1), *, iostat=k) nkp
  if (k /= 0 .or. minval(nkp) < 1 .or. maxval(nkp) > 99) then
    call mopend("KPOINTS must have the form KPOINTS=(n1,n2,n3), with each n from 1 to 99")
    return
  end if
  ksmear = 1.d-3
  i = index(keywrd, " KSMEAR=")
  if (i /= 0) ksmear = reada(keywrd, i + 8)
  if (ksmear <= 0.d0 .or. ksmear > 5.d0) then
    call mopend("KSMEAR=n: the width n must be above 0 and at most 5 eV")
    return
  end if
!
!  An odd number of electrons per cell (many metals) is not an open shell here: the levels
!  are filled over the whole zone, so do not use the UHF that is the default for it
!
  if (index(keywrd, " UHF") == 0 .and. index(keywrd, " MS=") == 0 .and. uhf .and. mod(nelecs, 2) == 1) then
    uhf = .false.
    nalpha = 0
    nbeta = 0
    nclose = nelecs/2
    nopen = nclose
  end if
  if (id /= 3 .or. .not. l_ewald) then
    call mopend("KPOINTS needs a three-dimensional solid and EWALD")
  else if (mozyme .or. index(keywrd, " MOZ") /= 0) then
    call mopend("KPOINTS cannot be used with MOZYME")
  else if (uhf .or. nopen /= nclose .or. index(keywrd, " C.I.") + index(keywrd, " OPEN(") /= 0) then
    call mopend("KPOINTS is only available for closed-shell RHF calculations")
  else if (useps .or. index(keywrd, " EPS=") /= 0) then
    call mopend("KPOINTS cannot be used with COSMO")
  else if (index(keywrd, "-DH2") /= 0) then
    call mopend("KPOINTS cannot be used with PM6-DH2 or PM6-DH2X")
  else if (index(keywrd, " FORCE") + index(keywrd, " THERMO") + index(keywrd, " POLAR") + index(keywrd, " STATIC") /= 0) then
    call mopend("KPOINTS gives energies, gradients and geometry optimizations only so far")
  else
    l_kpts = .true.
!
!  The mesh stands for a supercell: it must be large enough, as the cell of a calculation without KPOINTS
!
    vol = abs(tvec(1,1)*(tvec(2,2)*tvec(3,3) - tvec(3,2)*tvec(2,3)) + tvec(2,1)*(tvec(3,2)*tvec(1,3) - &
      tvec(1,2)*tvec(3,3)) + tvec(3,1)*(tvec(1,2)*tvec(2,3) - tvec(2,2)*tvec(1,3)))
    width = huge(1.d0)
    do i = 1, 3
      j = mod(i, 3) + 1
      k = mod(j, 3) + 1
      width = min(width, nkp(i)*vol/sqrt((tvec(2,j)*tvec(3,k) - tvec(3,j)*tvec(2,k))**2 + &
        (tvec(3,j)*tvec(1,k) - tvec(1,j)*tvec(3,k))**2 + (tvec(1,j)*tvec(2,k) - tvec(2,j)*tvec(1,k))**2))
    end do
    if (width < small_cell) write (iw, '(/10x,a,f0.2,a,/10x,a,/)') "WARNING: The k-point mesh is coarse: the narrowest &
      &width of the supercell it stands for is ", width, " Angstroms.", &
      "To check the result, run again with a larger mesh."
  end if
end subroutine kpoints_keywords

integer function kclass(i, j, k)
  integer, intent(in) :: i, j, k
  kclass = 1 + modulo(i, nkp(1)) + nkp(1)*(modulo(j, nkp(2)) + nkp(2)*modulo(k, nkp(3)))
end function kclass

subroutine kpoints_integrals()
!
!  Resonance integrals summed over the images in each class, and exchange integrals of
!  the nearest image in each class (the mean over images at the same distance)
!
  use molkst_C, only : numat, norbs, l1u, l2u, l3u
  use common_arrays_C, only : coord, tvec, nat, nfirst, nlast
  use parameters_C, only : natorb
  use ewald_C, only : ew_rsr2
  integer :: nt, i, j, k1, k2, k3, t, l, n, kb, mx, ia, ja, li, lj, mode
  integer, allocatable :: ntie(:)
  double precision, allocatable :: rmin(:)
  double precision :: x(3), di(9,9), zero(3), w(2025), e1b(45), e2a(45), enuc, r2
  nt = product(nkp)
  mx = maxval(natorb(nat(:numat)))
  mx = ((mx*(mx + 1))/2)**2
  if (allocated(hres)) deallocate (hres, wkt)
  allocate (hres(norbs, norbs, nt), wkt(mx, numat, numat, nt), rmin(nt), ntie(nt))
  hres = 0.d0
  wkt = 0.d0
  zero = 0.d0
  do i = 1, numat
    ia = nfirst(i)
    li = nlast(i) - ia
    do j = 1, numat
      ja = nfirst(j)
      lj = nlast(j) - ja
      rmin = huge(1.d0)
      ntie = 0
      do mode = 1, 2
        do k1 = -l1u, l1u
          do k2 = -l2u, l2u
            do k3 = -l3u, l3u
              x = coord(:,j) + tvec(:,1)*k1 + tvec(:,2)*k2 + tvec(:,3)*k3 - coord(:,i)
              r2 = x(1)**2 + x(2)**2 + x(3)**2
              if (r2 > ew_rsr2 .or. r2 < 1.d-6) cycle
              t = kclass(k1, k2, k3)
              if (mode == 1) then
                rmin(t) = min(rmin(t), r2)
                call h1elec (nat(i), nat(j), zero, x, di)
                hres(ia:ia + li, ja:ja + lj, t) = hres(ia:ia + li, ja:ja + lj, t) + di(1:li + 1, 1:lj + 1)
              else if (r2 < rmin(t) + ktie .and. .not. (i == j .and. t == 1)) then
                kb = 0
                call rotate (nat(i), nat(j), zero, x, w, kb, e1b, e2a, enuc)
                wkt(:kb, i, j, t) = wkt(:kb, i, j, t) + w(:kb)
                ntie(t) = ntie(t) + 1
              end if
            end do
          end do
        end do
      end do
      do t = 1, nt
        n = ntie(t)
        if (n > 1) then
          do l = 1, mx
            wkt(l, i, j, t) = wkt(l, i, j, t)/n
          end do
        end if
      end do
    end do
  end do
end subroutine kpoints_integrals

subroutine kpoints_weights(ii, jj, xyz, wex, kcl)
!
!  For every image of atom JJ, in the loop order of DCART: its class, and its share of the
!  exchange integrals of that class (see KPOINTS_INTEGRALS)
!
  use molkst_C, only : numat, l1u, l2u, l3u, l123
  use common_arrays_C, only : tvec
  use ewald_C, only : ew_rsr2
  integer, intent(in) :: ii, jj
  double precision, intent(in) :: xyz(3, numat)
  double precision, intent(out) :: wex(l123)
  integer, intent(out) :: kcl(l123)
  integer :: k1, k2, k3, m, t, mode, ntie(product(nkp))
  double precision :: x(3), r2, rmin(product(nkp))
  rmin = huge(1.d0)
  ntie = 0
  wex = 0.d0
  do mode = 1, 2
    m = 0
    do k1 = -l1u, l1u
      do k2 = -l2u, l2u
        do k3 = -l3u, l3u
          m = m + 1
          t = kclass(k1, k2, k3)
          kcl(m) = t
          x = xyz(:,jj) + tvec(:,1)*k1 + tvec(:,2)*k2 + tvec(:,3)*k3 - xyz(:,ii)
          r2 = x(1)**2 + x(2)**2 + x(3)**2
          if (r2 > ew_rsr2 .or. r2 < 1.d-6 .or. (ii == jj .and. t == 1)) cycle
          if (mode == 1) then
            rmin(t) = min(rmin(t), r2)
          else if (r2 < rmin(t) + ktie) then
            ntie(t) = ntie(t) + 1
            wex(m) = 1.d0
          end if
        end do
      end do
    end do
  end do
  do m = 1, l123
    if (wex(m) > 0.d0) wex(m) = 1.d0/ntie(kcl(m))
  end do
end subroutine kpoints_weights

subroutine kpoints_pair_density(ii, jj, t, pdi, padi, pbdi)
!
!  Put the density matrix between atom II and the image of atom JJ in class T into the
!  two-atom matrices of DCART (atom JJ first, atom II second)
!
  use common_arrays_C, only : nfirst, nlast
  integer, intent(in) :: ii, jj, t
  double precision, intent(inout) :: pdi(171), padi(171), pbdi(171)
  integer :: i, j, l, lj
  lj = nlast(jj) - nfirst(jj) + 1
  do i = 1, nlast(ii) - nfirst(ii) + 1
    l = ((lj + i)*(lj + i - 1))/2
    do j = 1, lj
      pdi(l + j) = pt(nfirst(ii) + i - 1, nfirst(jj) + j - 1, t)
      padi(l + j) = 0.5d0*pdi(l + j)
      pbdi(l + j) = padi(l + j)
    end do
  end do
end subroutine kpoints_pair_density

subroutine kpoints_exchange(f, nt)
!
!  Add the interatomic exchange, -1/2 sum P(lambda,sigma) (mu lambda|nu sigma)
!
  use molkst_C, only : numat, norbs
  use common_arrays_C, only : nfirst, nlast
  integer, intent(in) :: nt
  double precision, intent(inout) :: f(norbs, norbs, nt)
  integer :: i, j, t, ia, ja, li, lj, njj, m, n, l, s, ml, ns
  double precision :: sum
!$omp parallel do collapse(2) private(t, ia, ja, li, lj, njj, m, n, l, s, ml, ns, sum)
  do j = 1, numat
    do i = 1, numat
      ia = nfirst(i) - 1
      ja = nfirst(j) - 1
      li = nlast(i) - ia
      lj = nlast(j) - ja
      njj = (lj*(lj + 1))/2
      do t = 1, nt
        do n = 1, lj
          do m = 1, li
            sum = 0.d0
            do s = 1, lj
              ns = (max(n, s)*(max(n, s) - 1))/2 + min(n, s)
              do l = 1, li
                ml = (max(m, l)*(max(m, l) - 1))/2 + min(m, l)
                sum = sum + pt(ia + l, ja + s, t)*wkt((ml - 1)*njj + ns, i, j, t)
              end do
            end do
            f(ia + m, ja + n, t) = f(ia + m, ja + n, t) - 0.5d0*sum
          end do
        end do
      end do
    end do
  end do
!$omp end parallel do
end subroutine kpoints_exchange

subroutine kpoints_fill(e, n, nk, nel, occ, efermi, gap)
!
!  Fermi-Dirac occupations (0 to 1) of all levels of all k-points
!
  integer, intent(in) :: n, nk, nel
  double precision, intent(in) :: e(n, nk)
  double precision, intent(out) :: occ(n, nk), efermi, gap
  double precision :: lo, hi, want
  integer :: it
  want = 0.5d0*nel*nk
  lo = minval(e) - 50.d0*ksmear
  hi = maxval(e) + 50.d0*ksmear
  do it = 1, 200
    efermi = 0.5d0*(lo + hi)
    occ = 1.d0/(1.d0 + exp(min(500.d0, max(-500.d0, (e - efermi)/ksmear))))
    if (sum(occ) > want) then
      hi = efermi
    else
      lo = efermi
    end if
  end do
!
!  Remove the rounding error in the number of electrons
!
  occ = occ*(want/sum(occ))
  gap = minval(e, mask=occ < 0.5d0) - maxval(e, mask=occ >= 0.5d0)
end subroutine kpoints_fill

subroutine iter_kpoints(ee)
!
!  SCF with k-points.  On exit EE is the electronic energy per cell, in eV.
!
  use molkst_C, only : numat, norbs, mpack, n2elec, nelecs, nclose, keywrd, numcal, nscf, enuclr, atheat, &
    emin, iscf, id
  use common_arrays_C, only : p, pa, pb, h, f, w, eigs, c, pdiag, nfirst, nlast
  use funcon_C, only : fpc_9
  use chanel_C, only : iw
  double precision, intent(out) :: ee
  integer, parameter :: mxh = 8
  integer, save :: icalcn = -1
  integer :: nt, i, j, ij, t, k, n, it, itrmax, nh, nc, ih, jh, info, lwork, m(3)
  double precision, allocatable :: wk0(:), ft(:,:,:), ek(:,:), occ(:,:), rwork(:), b(:,:), rhs(:), bsave(:,:)
  complex(kind(1.d0)), allocatable :: phase(:,:), fk(:,:,:), pk(:,:), ck(:,:), fh(:,:,:,:), eh(:,:,:,:), &
    work(:), pkt(:,:,:)
  integer, allocatable :: ipiv(:), mate(:)
  double precision, allocatable :: rk(:,:), rc(:,:)
  double precision :: twopi, eold, err, selcon, efermi, gap, arg, ts
  complex(kind(1.d0)), parameter :: z0 = (0.d0, 0.d0), z1 = (1.d0, 0.d0)
  double precision, external :: reada
  logical :: conv, l_mix, l_fin, l_prt
  integer, save :: kscf = -1
  complex(kind(1.d0)), allocatable :: fin(:,:,:)
  double precision, parameter :: bmix = 0.3d0
  double precision :: scal(mxh), best, change
  integer :: nbest
  nt = product(nkp)
  n = norbs
  call kpoints_integrals()
  twopi = 8.d0*atan(1.d0)
  lwork = max(64*n, 2*n)
  allocate (wk0(n2elec), ft(n, n, nt), ek(n, nt), occ(n, nt), rwork(64*n), rk(n, n), rc(n, n), phase(nt, nt), fk(n, n, nt), &
    pk(n, n), ck(n, n), fh(n, n, nt, mxh), eh(n, n, nt, mxh), work(lwork), pkt(n, n, nt))
  allocate (b(mxh + 1, mxh + 1), bsave(mxh, mxh), rhs(mxh + 1), ipiv(mxh + 1))
  wk0 = 0.d0
!
!  phase(t,k) = exp(i k.T)
!
  do t = 1, nt
    m = [mod(t - 1, nkp(1)), mod((t - 1)/nkp(1), nkp(2)), (t - 1)/(nkp(1)*nkp(2))]
    do k = 1, nt
      arg = twopi*(m(1)*dble(mod(k - 1, nkp(1)))/nkp(1) + m(2)*dble(mod((k - 1)/nkp(1), nkp(2)))/nkp(2) + &
        m(3)*dble((k - 1)/(nkp(1)*nkp(2)))/nkp(3))
      phase(t, k) = cmplx(cos(arg), sin(arg), kind(1.d0))
    end do
  end do
!
!  Time reversal: point k and its partner -k have complex-conjugate matrices.  A point that
!  is its own partner (Gamma, zone boundary) has real ones.
!
  allocate (mate(nt))
  do k = 1, nt
    m = [mod(k - 1, nkp(1)), mod((k - 1)/nkp(1), nkp(2)), (k - 1)/(nkp(1)*nkp(2))]
    mate(k) = kclass(-m(1), -m(2), -m(3))
  end do
!
!  Starting density: that of the last SCF, or atomic
!
  if (icalcn /= numcal .or. .not. allocated(pt)) then
    icalcn = numcal
    if (allocated(pt)) deallocate (pt)
    allocate (pt(n, n, nt))
    pt = 0.d0
    do i = 1, n
      pt(i, i, 1) = pdiag(i)
    end do
  end if
  selcon = 1.d-4
  if (index(keywrd, " PRECISE") /= 0) selcon = 1.d-6
  i = index(keywrd, " SCFCRT")
  if (i /= 0) selcon = reada(keywrd, i)
  itrmax = 200
  i = index(keywrd, " ITRY")
  if (i /= 0) itrmax = nint(reada(keywrd, i))
  l_prt = (kscf /= numcal .or. index(keywrd, " PL") /= 0 .or. index(keywrd, " ITER") /= 0)
  kscf = numcal
  if (l_prt) write (iw, '(/10x,a,i3,a,i3,a,i3,a,i6,a,f9.5,a)') "k-point mesh:", nkp(1), " x", nkp(2), " x", nkp(3), &
    " =", nt, " points, Fermi-Dirac width", ksmear, " eV"
  eold = 0.d0
  nh = 0
  nc = 0
  l_mix = (ksmear >= 0.02d0)
  l_fin = .false.
  best = huge(1.d0)
  nbest = 0
  allocate (fin(n, n, nt))
  bsave = 0.d0
  conv = .false.
  do it = 1, itrmax
!
!  Fock matrix by class
!
    do i = 1, numat
      do j = nfirst(i), nlast(i)
        do k = 1, j
          ij = (j*(j - 1))/2 + k
          p(ij) = pt(j, k, 1)
        end do
      end do
    end do
    pa(:mpack) = 0.5d0*p(:mpack)
    pb(:mpack) = pa(:mpack)
    f(:mpack) = h(:mpack)
    call fock2 (f, p, pa, w, w, wk0, numat, nfirst, nlast, 2)
    ft = hres
    do i = 1, numat
      do j = nfirst(i), nlast(i)
        do k = nfirst(i), nlast(i)
          ij = (max(j, k)*(max(j, k) - 1))/2 + min(j, k)
          ft(j, k, 1) = ft(j, k, 1) + f(ij)
        end do
      end do
    end do
    call kpoints_exchange(ft, nt)
!
!  Electronic energy, 1/2 sum P(H + F)
!
    ee = 0.5d0*(sum(pt*ft) + sum(pt*hres))
    do i = 1, numat
      do j = nfirst(i), nlast(i)
        do k = nfirst(i), nlast(i)
          ij = (max(j, k)*(max(j, k) - 1))/2 + min(j, k)
          ee = ee + 0.5d0*pt(j, k, 1)*h(ij)
        end do
      end do
    end do
!
!  F(k), and DIIS.  The error matrix is the commutator of F(k) and P(k).  It vanishes for any
!  occupation of the right orbitals, so it is not enough when levels cross the Fermi level.  Then
!  (KSMEAR of 0.02 eV or more, or no SCF after 60 iterations) the error matrix is the difference
!  between the Fock matrix of the density and the one that gave the density.
!
    call to_from_k(ft, fk, .false.)
    if (.not. l_mix .and. it > 60) then
      l_mix = .true.
      nc = 0
      nh = 0
      bsave = 0.d0
    end if
    nc = nc + 1
    ih = mod(nc - 1, mxh) + 1
    nh = min(nh + 1, mxh)
    err = 0.d0
    if (l_mix) then
      if (l_fin) then
        eh(:,:,:,ih) = fk - fin
        err = maxval(abs(eh(:,:,:,ih)))
        fk = fin + bmix*eh(:,:,:,ih)
      else
        err = 1.d0  ! nothing to compare with yet
      end if
    else
    call to_from_k(pt, pkt, .false.)
    do k = 1, nt
      if (mate(k) < k) then
        eh(:,:,k,ih) = conjg(eh(:,:,mate(k),ih))
      else
        call zgemm ('N', 'N', n, n, n, z1, fk(1,1,k), n, pkt(1,1,k), n, z0, ck, n)
        eh(:,:,k,ih) = ck - conjg(transpose(ck))
        err = max(err, maxval(abs(eh(:,:,k,ih))))
      end if
    end do
    end if
    fh(:,:,:,ih) = fk
    if (l_mix .and. .not. l_fin) eh(:,:,:,ih) = z0
    do jh = 1, nh
      bsave(ih, jh) = dble(sum(conjg(eh(:,:,:,ih))*eh(:,:,:,jh)))
      bsave(jh, ih) = bsave(ih, jh)
    end do
    if (index(keywrd, " PL") /= 0 .or. index(keywrd, " ITER") /= 0) write (iw, '(a,i4,a,f18.8,a,es10.2)') &
      " ITERATION", it, "  HEAT (KCAL/MOL)", (ee + enuclr)*fpc_9 + atheat, "  LARGEST ERROR", err
!
!  Start the history again if the error has not fallen in 15 iterations
!
    if (err < 0.9d0*best) then
      best = err
      nbest = it
    else if (l_mix .and. l_fin .and. it > nbest + 15) then
      fh(:,:,:,1) = fk
      eh(:,:,:,1) = eh(:,:,:,ih)
      bsave(1, 1) = bsave(ih, ih)
      nh = 1
      nc = 1
      nbest = it
      best = err
    end if
    conv = (it > 2 .and. abs(ee - eold)*fpc_9 < selcon .and. err < 1.d-2*sqrt(selcon))
    if (conv) exit
    change = ee - eold
    eold = ee
    if (l_mix .and. .not. l_fin) then  ! the first point has no error matrix: leave it out
      nh = 0
      nc = 0
      l_fin = .true.
    end if
    if (nh > 1) then
      do ih = 1, nh  ! scaled: the error matrices can differ by orders of magnitude
        do jh = 1, nh
          b(ih, jh) = bsave(ih, jh)/sqrt(max(bsave(ih, ih)*bsave(jh, jh), 1.d-60))
        end do
      end do
      do ih = 1, nh
        scal(ih) = 1.d0/sqrt(max(bsave(ih, ih), 1.d-60))
      end do
      scal(:nh) = scal(:nh)/maxval(scal(:nh))
      b(nh + 1, :nh) = scal(:nh)
      b(:nh, nh + 1) = scal(:nh)
      b(nh + 1, nh + 1) = 0.d0
      rhs = 0.d0
      rhs(nh + 1) = 1.d0
      call dgesv (nh + 1, 1, b, mxh + 1, ipiv, rhs, mxh + 1, info)
      if (info == 0) then
        fk = z0
        do jh = 1, nh
          fk = fk + rhs(jh)*scal(jh)*fh(:,:,:,jh)
        end do
      end if
    end if
!
!  Orbitals at each k-point, occupations, new density
!
    if (l_mix) fin = fk
    do k = 1, nt
      if (mate(k) < k) cycle
      if (mate(k) == k) then
        rk = dble(fk(:,:,k))
        call dsyev ('V', 'U', n, rk, n, ek(1,k), rwork, size(rwork), info)
        pkt(:,:,k) = rk
      else
        pkt(:,:,k) = fk(:,:,k)
        call zheev ('V', 'U', n, pkt(1,1,k), n, ek(1,k), work, lwork, rwork, info)
        ek(:, mate(k)) = ek(:, k)
      end if
      if (info /= 0) then
        call mopend("Diagonalization failed in the k-point SCF")
        return
      end if
    end do
    call kpoints_fill(ek, n, nt, nelecs, occ, efermi, gap)
    do k = 1, nt
      if (mate(k) < k) cycle
      if (mate(k) == k) then
        do i = 1, n
          rk(:, i) = dble(pkt(:, i, k))*sqrt(2.d0*occ(i, k))
        end do
        call dgemm ('N', 'T', n, n, n, 1.d0, rk, n, rk, n, 0.d0, rc, n)
        fk(:,:,k) = rc
      else
        do i = 1, n
          ck(:, i) = pkt(:, i, k)*(2.d0*occ(i, k))
        end do
        call zgemm ('N', 'C', n, n, n, z1, ck, n, pkt(1,1,k), n, z0, pk, n)
        fk(:,:,k) = pk
        fk(:,:,mate(k)) = conjg(pk)
      end if
    end do
    call to_from_k(pt, fk, .true.)
  end do
  if (.not. conv) then
    write (iw, '(/10x,a,i5,a,f14.6,a,es10.2)') "No SCF after", itrmax, " iterations; last change", &
      change*fpc_9, " kcal/mol, largest error in the Fock matrix", err
    write (iw, '(10x,a)') "For a metal, try a larger KSMEAR (0.3 to 0.5 eV) or another mesh"
    call mopend("The k-point SCF did not converge")
    return
  end if
!
!  Partial occupations: EE is the free energy, E - TS, the quantity whose derivatives the
!  gradients are
!
  ts = 0.d0
  do k = 1, nt
    do i = 1, n
      arg = min(max(occ(i, k), 0.d0), 1.d0)
      if (arg > 1.d-14 .and. arg < 1.d0 - 1.d-14) ts = ts - 2.d0*ksmear*(arg*log(arg) + (1.d0 - arg)*log(1.d0 - arg))/nt
    end do
  end do
  ee = ee - ts
  kfermi = efermi
  if (allocated(fsite)) deallocate (fsite)
  allocate (fsite(n, n))
  fsite = 0.d0
  do i = 1, numat
    do j = nfirst(i), nlast(i)
      do k = nfirst(i), nlast(i)
        fsite(j, k) = f((max(j, k)*(max(j, k) - 1))/2 + min(j, k))
      end do
    end do
  end do
  kgap = gap
  kts = ts
  if (l_prt) write (iw, '(10x,a,i4,a)') "k-point SCF converged in", it, " iterations"
!
!  Gamma-point orbitals and the density within the cell, for the rest of MOPAC
!
  eigs(:n) = ek(:, 1)
  c(:n, :n) = dble(pkt(:,:,1))
  do i = 1, n
    do j = 1, i
      p((i*(i - 1))/2 + j) = pt(i, j, 1)
    end do
  end do
  pa(:mpack) = 0.5d0*p(:mpack)
  pb(:mpack) = pa(:mpack)
  iscf = 1
  nscf = nscf + 1
  arg = (ee + enuclr)*fpc_9 + atheat
  if (emin == 0.d0) then
    emin = arg
  else
    emin = min(emin, arg)
  end if
contains
  subroutine to_from_k(mt, mk, back)
!
!  back = .false.: M(k) = sum_T exp(ikT) M(T);  .true.: M(T) = 1/N sum_k exp(-ikT) M(k)
!
    double precision, intent(inout) :: mt(n*n, nt)
    logical, intent(in) :: back
    complex(kind(1.d0)), intent(inout) :: mk(n*n, nt)
    integer :: a, q
    if (back) then
      do a = 1, nt
        mt(:, a) = 0.d0
        do q = 1, nt
          mt(:, a) = mt(:, a) + dble(conjg(phase(a, q))*mk(:, q))/nt
        end do
      end do
    else
      do a = 1, nt
        mk(:, a) = z0
        do q = 1, nt
          mk(:, a) = mk(:, a) + phase(q, a)*mt(:, q)
        end do
      end do
    end if
  end subroutine to_from_k
end subroutine iter_kpoints
subroutine kpoints_output()
!
!  At the end of a calculation with KPOINTS: the Fermi level and the gap, and, if the keywords
!  KBANDS=(a,b,c;a,b,c;...) and KDOS or KDOS=width are present, energy bands and the density of states.
!
!  The Fock matrix is put together image by image, so that F(k) = sum_T exp(ikT) F(T) holds
!  for any k, not only for the points of the mesh (at which it is the matrix of the SCF).
!
  use molkst_C, only : numat, norbs, l1u, l2u, l3u, l123, keywrd, nelecs, jobnam
  use common_arrays_C, only : coord, tvec, nat, nfirst, nlast
  use ewald_C, only : ew_rsr2
  use chanel_C, only : iw
  use funcon_C, only : fpc_9
  integer, parameter :: mxp = 50, npt = 40
  integer :: i, j, k, l, m, n, nt, ni, ia, ja, li, lj, njj, mu, nu, la, s, ml, ns, k1, k2, k3, t, np, iu, nocc, &
    nk(3), ios, ne
  integer, allocatable :: kt(:,:), idx(:), kcl(:)
  double precision, allocatable :: ft(:,:,:), wex(:), e(:), ed(:,:), wd(:), dos(:)
  double precision :: x(3), r2, di(9,9), zero(3), sum1, path(3, mxp), q(3), dist, step(3), rec(3,3), vol, vbm, cbm, &
    width, elo, ehi, de, en, twopi
  character(len=2000) :: text
  logical :: l_bands, l_dos
  double precision, external :: reada
  l_bands = (index(keywrd, " KBANDS") /= 0)
  l_dos = (index(keywrd, " KDOS") /= 0)
  if (.not. l_kpts .or. .not. allocated(fsite)) return
  write (iw, '(/10x,a,i3,a,i3,a,i3,a,f10.5,a,f10.5,a)') "k-points", nkp(1), " x", nkp(2), " x", nkp(3), &
    ": Fermi level", kfermi, " eV, gap on this mesh", max(kgap, 0.d0), " eV"
  if (kts*fpc_9 > 1.d-5) write (iw, '(10x,a,f12.5,a)') "Electronic entropy term -TS, included in the heat:", &
    -kts*fpc_9, " kcal/mol"
  if (.not. (l_bands .or. l_dos)) return
  n = norbs
  twopi = 8.d0*atan(1.d0)
  zero = 0.d0
  nocc = nelecs/2
!
!  Lattice vectors T with any pair of atoms inside the cutoff
!
  allocate (kt(3, l123), idx(l123), wex(l123), kcl(l123), e(n))
  nt = 0
  m = 0
  do k1 = -l1u, l1u
    do k2 = -l2u, l2u
      do k3 = -l3u, l3u
        m = m + 1
        idx(m) = 0
        pairs: do i = 1, numat
          do j = 1, numat
            x = coord(:,j) + tvec(:,1)*k1 + tvec(:,2)*k2 + tvec(:,3)*k3 - coord(:,i)
            if (x(1)**2 + x(2)**2 + x(3)**2 <= ew_rsr2) then
              nt = nt + 1
              idx(m) = nt
              kt(:, nt) = [k1, k2, k3]
              exit pairs
            end if
          end do
        end do pairs
      end do
    end do
  end do
  allocate (ft(n, n, nt))
  ft = 0.d0
  do i = 1, numat
    ia = nfirst(i) - 1
    li = nlast(i) - ia
    do j = 1, numat
      ja = nfirst(j) - 1
      lj = nlast(j) - ja
      njj = (lj*(lj + 1))/2
      call kpoints_weights(i, j, coord, wex, kcl)
      do m = 1, l123
        l = idx(m)
        if (l == 0) cycle
        x = coord(:,j) + tvec(:,1)*kt(1,l) + tvec(:,2)*kt(2,l) + tvec(:,3)*kt(3,l) - coord(:,i)
        r2 = x(1)**2 + x(2)**2 + x(3)**2
        if (r2 > ew_rsr2 .or. r2 < 1.d-6) cycle
        call h1elec (nat(i), nat(j), zero, x, di)
        ft(ia + 1:ia + li, ja + 1:ja + lj, l) = di(1:li, 1:lj)
        if (wex(m) <= 0.d0) cycle
        t = kcl(m)
        do nu = 1, lj
          do mu = 1, li
            sum1 = 0.d0
            do s = 1, lj
              ns = (max(nu, s)*(max(nu, s) - 1))/2 + min(nu, s)
              do la = 1, li
                ml = (max(mu, la)*(max(mu, la) - 1))/2 + min(mu, la)
                sum1 = sum1 + pt(ia + la, ja + s, t)*wkt((ml - 1)*njj + ns, i, j, t)
              end do
            end do
            ft(ia + mu, ja + nu, l) = ft(ia + mu, ja + nu, l) - 0.5d0*wex(m)*sum1
          end do
        end do
      end do
    end do
  end do
  if (l_bands) then
!
!  Read the path: points in units of the reciprocal lattice vectors
!
    i = index(keywrd, " KBANDS")
    text = keywrd(i + 7:)
    j = index(text, "(")
    k = index(text, ")")
    np = 0
    ios = 1
    if (j > 0 .and. k > j) then
      text = text(j + 1:k - 1)
      do
        k = index(text, ";")
        if (np == mxp) exit
        np = np + 1
        if (k == 0) then
          read (text, *, iostat=ios) path(:, np)
          exit
        end if
        read (text(:k - 1), *, iostat=ios) path(:, np)
        if (ios /= 0) exit
        text = text(k + 1:)
      end do
    end if
    if (ios /= 0 .or. np < 2) then
      call mopend("KBANDS must have the form KBANDS=(a,b,c;a,b,c;...), with two or more points")
      return
    end if
    call cross(tvec(1,2), tvec(1,3), rec(1,1))
    call cross(tvec(1,3), tvec(1,1), rec(1,2))
    call cross(tvec(1,1), tvec(1,2), rec(1,3))
    vol = dot_product(tvec(:,1), rec(:,1))
    rec = rec*twopi/vol
    open (newunit=iu, file=trim(jobnam)//".bands")
    write (iu, '(a)') "# Energy bands from MOPAC, KPOINTS.  Energies in eV, k in units of the reciprocal lattice vectors"
    write (iu, '(a,f12.5,a,i6)') "# Fermi level", kfermi, "   occupied bands", nocc
    write (iu, '(a)') "# distance (1/Angstrom)   k1  k2  k3   energies"
    dist = 0.d0
    vbm = -1.d10
    cbm = 1.d10
    do i = 1, np - 1
      step = (path(:, i + 1) - path(:, i))/npt
      do j = merge(0, 1, i == 1), npt
        q = path(:, i) + j*step
        if (j > 0) dist = dist + sqrt(sum(matmul(rec, step)**2))
        call levels(q, e)
        write (iu, '(f12.6,3f10.5,10000f12.5)') dist, q, e
        if (nocc > 0) vbm = max(vbm, e(nocc))
        if (nocc < n) cbm = min(cbm, e(nocc + 1))
      end do
    end do
    close (iu)
    write (iw, '(/10x,a)') "Energy bands written to "//trim(jobnam)//".bands"
    write (iw, '(10x,a,f10.4,a,f10.4,a,f10.4,a)') "Along this path: highest occupied", vbm, ", lowest empty", cbm, &
      ", gap", cbm - vbm, " eV"
  end if
  if (l_dos) then
!
!  Density of states on a mesh that corresponds to a crystal of 40 Angstroms or more
!
    width = 0.2d0
    i = index(keywrd, " KDOS=")
    if (i /= 0) width = reada(keywrd, i + 6)
    if (width <= 0.d0) width = 0.2d0
    do i = 1, 3
      nk(i) = max(nkp(i), ceiling(40.d0/sqrt(sum(tvec(:,i)**2))))
    end do
    ni = product(nk)
    allocate (ed(n, ni), wd(ni))
    wd = 0.d0
    do i = 1, ni
      k1 = mod(i - 1, nk(1))
      k2 = mod((i - 1)/nk(1), nk(2))
      k3 = (i - 1)/(nk(1)*nk(2))
      m = 1 + modulo(-k1, nk(1)) + nk(1)*(modulo(-k2, nk(2)) + nk(2)*modulo(-k3, nk(3)))
      if (m < i) cycle
      wd(i) = merge(1.d0, 2.d0, m == i)/ni
      call levels([dble(k1)/nk(1), dble(k2)/nk(2), dble(k3)/nk(3)], ed(1, i))
    end do
    elo = 1.d10
    ehi = -1.d10
    vbm = -1.d10
    cbm = 1.d10
    do i = 1, ni
      if (wd(i) <= 0.d0) cycle
      elo = min(elo, ed(1, i))
      ehi = max(ehi, ed(n, i))
      if (nocc > 0) vbm = max(vbm, ed(nocc, i))
      if (nocc < n) cbm = min(cbm, ed(nocc + 1, i))
    end do
    de = width/5.d0
    elo = elo - 5.d0*width
    ne = nint((ehi + 5.d0*width - elo)/de) + 1
    allocate (dos(ne))
    dos = 0.d0
    do i = 1, ni
      if (wd(i) <= 0.d0) cycle
      do j = 1, n
        l = nint((ed(j, i) - elo)/de) + 1
        do k = max(1, l - 25), min(ne, l + 25)
          en = elo + (k - 1)*de
          dos(k) = dos(k) + 2.d0*wd(i)*exp(-0.5d0*((en - ed(j, i))/width)**2)/(width*sqrt(twopi))
        end do
      end do
    end do
    open (newunit=iu, file=trim(jobnam)//".dos")
    write (iu, '(a,3i4,a,f8.4,a,f12.5)') "# Density of states from MOPAC, KPOINTS; mesh", nk, ", Gaussian width", width, &
      " eV; Fermi level", kfermi
    write (iu, '(a)') "# energy (eV)   states per eV per cell   electrons up to this energy"
    en = 0.d0
    do i = 1, ne
      en = en + dos(i)*de
      write (iu, '(3f16.6)') elo + (i - 1)*de, dos(i), en
    end do
    close (iu)
    write (iw, '(/10x,a)') "Density of states written to "//trim(jobnam)//".dos"
    write (iw, '(10x,a,3i4,a,f10.4,a,f10.4,a,f10.4,a)') "On a mesh of", nk, ": highest occupied", vbm, &
      ", lowest empty", cbm, ", gap", cbm - vbm, " eV"
  end if
contains
  subroutine levels(qk, ev)
    double precision, intent(in) :: qk(3)
    double precision, intent(out) :: ev(n)
    complex(kind(1.d0)) :: fk(n, n), work(64*n)
    double precision :: rwork(3*n), arg
    integer :: a, info
    fk = fsite
    do a = 1, nt
      arg = twopi*dot_product(qk, dble(kt(:, a)))
      fk = fk + cmplx(cos(arg), sin(arg), kind(1.d0))*ft(:,:,a)
    end do
    call zheev ('N', 'U', n, fk, n, ev, work, size(work), rwork, info)
    if (info /= 0) ev = 0.d0
  end subroutine levels
  subroutine cross(a, b, c)
    double precision, intent(in) :: a(3), b(3)
    double precision, intent(out) :: c(3)
    c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
  end subroutine cross
end subroutine kpoints_output
end module kpoints_C

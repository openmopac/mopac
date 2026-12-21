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

module lbfgs_precon
!
!  Preconditioned L-BFGS for geometries in Cartesian coordinates (keyword PRECON).
!
!  Plain L-BFGS starts every step from a multiple of the unit matrix as its model Hessian.  In a large
!  system the soft motions (whole molecules, side chains) set that multiple, and a stiff bond then gets a
!  step that is far too long for it: the bond swings past its minimum and back, and the line search does
!  not see it, because the rest of the system lowers the energy far more than the one bond raises it.
!
!  Here the model Hessian is P = K + c_stab I, where K holds a bond-stretch force constant for every pair
!  of atoms, from the model Hessian of Lindh et al. (Chem. Phys. Lett. 241, 423 (1995)):
!
!     k_ij = k_r rho_ij,   rho_ij = exp(alpha_ij (r_ref,ij^2 - r_ij^2)),   k_r = 0.45 hartree/bohr^2
!
!  acting only along the line from i to j.  So stretching a bond costs about what it really costs, while
!  bending, twisting and moving whole molecules cost only c_stab.  L-BFGS then works with
!  H0 = gamma P^-1 instead of gamma I (Nocedal and Wright, Numerical Optimization, Alg. 7.4).
!  Packwood et al., J. Chem. Phys. 144, 164109 (2016) describe the same approach for large systems.
!
!  P^-1 g is found by conjugate gradients with a Jacobi preconditioner; P is sparse (pairs closer than
!  r_cut), so this costs far less than one SCF.  Periodic images are included for solids.
!
!  The routine plbfgs is called in the same way as SETULB, by reverse communication through TASK:
!  "START" or "NEW_X" on entry: start a new line search; "FG..." on entry: the energy and gradient at the
!  trial point are in F and G.  On return "FG_LNSRCH": evaluate F and G at X; "NEW_X": X is a new point.
!
  implicit none
  private
  public :: precon_possible, plbfgs, plbfgs_end
!
  double precision, parameter :: k_r = 0.45d0*627.5094740631d0/0.529177210903d0**2 ! kcal/mol/A^2
  double precision, parameter :: bohr = 0.529177210903d0
  double precision, parameter :: r_cut = 3.d0     ! Angstroms
  double precision, parameter :: rho_min = 1.d-3  ! Smaller rho are left out
  double precision, parameter :: ftol = 1.d-3, gtol = 0.9d0, xtol = 0.1d0
  integer, parameter :: max_ls = 8               ! Function evaluations per line search
  integer, parameter :: rebuild = 10             ! Rebuild P after this many steps
!
  integer :: m = 0, kept = 0, newest = 0, n_ls = 0, steps = 0, isv(2), n_cg = 0
  double precision :: c_stab = 100.d0, f0, gd0, stp, stpmx, dsv(13), cell_diag = 1.d0, &
    best_f, best_stp
  character(len=60) :: csv
  double precision, allocatable :: s(:,:), y(:,:), rho(:), x0(:), g0(:), d(:), &
    pk(:), pu(:,:), diag(:), r_cg(:), p_cg(:), q_cg(:), z_cg(:), py(:)
  integer, allocatable :: pi(:), pj(:), var_of(:,:)
  logical, allocatable :: is_cell(:)
  integer :: npair = 0
!
contains
!
  logical function precon_possible ()
!
!  The preconditioner needs every optimized parameter to be a Cartesian coordinate of an atom or a
!  component of a translation vector, and no symmetry relations.
!
    use molkst_C, only: nvar, natoms, ndep
    use common_arrays_C, only: loc, na
    integer :: i
    precon_possible = .false.
    if (ndep /= 0 .or. nvar < 1) return
    do i = 1, natoms
      if (na(i) /= 0) return
    end do
    do i = 1, nvar
      if (loc(2,i) < 1 .or. loc(2,i) > 3) return
    end do
    precon_possible = .true.
  end function precon_possible
!
  subroutine plbfgs (n, mem, x, f, g, task, max_coord, max_norm)
    integer, intent(in) :: n, mem
    double precision, intent(inout) :: x(n)
    double precision, intent(in) :: f, g(n), max_coord, max_norm
    character(len=*), intent(inout) :: task
    double precision :: gd
    double precision, external :: ddot
!
    if (task(1:5) == "START") then
      call plbfgs_end ()
      m = mem
      allocate (s(n,m), y(n,m), rho(m), x0(n), g0(n), d(n), is_cell(n), &
        r_cg(n), p_cg(n), q_cg(n), z_cg(n), py(n))
      kept = 0
      newest = 0
      steps = 0
      call build_precon (n, x)
!
!  First, the energy and gradient at the starting point.
!
      csv = "INIT"
      task = "FG_START"
      return
    end if
    if (task(1:5) == "NEW_X") then
      if (Mod(steps, rebuild) == 0) call build_precon (n, x)
      call new_direction (n, x, f, g, task, max_coord, max_norm)
      return
    end if
!
!  Here with the energy and gradient at a trial point of the line search.
!
    if (csv(1:4) == "INIT") then
      call new_direction (n, x, f, g, task, max_coord, max_norm)
      return
    end if
    if (csv(1:6) == "FAILED") then
      call update_memory (n, x, g)
      steps = steps + 1
      task = "NEW_X"
      return
    end if
    n_ls = n_ls + 1
    if (f < best_f) then
      best_f = f
      best_stp = stp
    end if
    gd = ddot (n, g, 1, d, 1)
    call dcsrch (f, gd, stp, ftol, gtol, xtol, 0.d0, stpmx, csv, isv, dsv)
    if (csv(1:4) == "CONV" .or. csv(1:4) == "WARN" .or. &
        (n_ls >= max_ls .and. f < f0)) then
!
!  Accept the point now in X.
!
      call update_memory (n, x, g)
      steps = steps + 1
      task = "NEW_X"
      return
    end if
    if (csv(1:5) == "ERROR" .or. n_ls >= max_ls) then
!
!  The line search failed: forget the curvature pairs and take a short step along -P^-1 g from the
!  start of this line search.
!
      kept = 0
      stp = Min (0.1d0*Max (best_stp, stp), stpmx)
      x = x0 + stp*d
      csv = "FAILED"
      task = "FG_LNSRCH"
      return
    end if
    stp = Min (stp, stpmx)
    x = x0 + stp*d
    task = "FG_LNSRCH"
  end subroutine plbfgs
!
  subroutine new_direction (n, x, f, g, task, max_coord, max_norm)
    integer, intent(in) :: n
    double precision, intent(inout) :: x(n)
    double precision, intent(in) :: f, g(n), max_coord, max_norm
    character(len=*), intent(inout) :: task
    double precision :: alpha(m), beta, dnorm, dmax
    double precision, external :: ddot
    integer :: i, k
!
!  Two-loop recursion with H0 = gamma P^-1 (Nocedal and Wright, Algorithm 7.4).
!
    d = -g
    k = newest
    do i = 1, kept
      alpha(k) = rho(k)*ddot (n, s(1,k), 1, d, 1)
      d = d - alpha(k)*y(:,k)
      k = k - 1
      if (k == 0) k = m
    end do
    call solve_p (n, d)
    if (kept > 0) then
      py = y(:,newest)
      call solve_p (n, py)
      d = d*(ddot (n, s(1,newest), 1, y(1,newest), 1)/ddot (n, y(1,newest), 1, py, 1))
    end if
    do i = 1, kept
      k = k + 1
      if (k > m) k = 1
      beta = rho(k)*ddot (n, y(1,k), 1, d, 1)
      d = d + (alpha(k) - beta)*s(:,k)
    end do
    gd0 = ddot (n, g, 1, d, 1)
    if (gd0 >= 0.d0) then
!
!  Not downhill: start again from -P^-1 g.
!
      kept = 0
      d = -g
      call solve_p (n, d)
      gd0 = ddot (n, g, 1, d, 1)
    end if
!
!  Step limits: no coordinate changes by more than max_coord, the step is at most max_norm long.
!
    stpmx = 1.d10
    dmax = Maxval (Abs (d))
    dnorm = Sqrt (ddot (n, d, 1, d, 1))
    if (max_coord > 0.d0 .and. dmax > 0.d0) stpmx = Min (stpmx, max_coord/dmax)
    if (max_norm > 0.d0 .and. dnorm > 0.d0) stpmx = Min (stpmx, max_norm/dnorm)
    stp = Min (1.d0, stpmx)
    x0 = x
    g0 = g
    f0 = f
    best_f = f
    best_stp = 0.d0
    n_ls = 0
    csv = "START"
    call dcsrch (f, gd0, stp, ftol, gtol, xtol, 0.d0, stpmx, csv, isv, dsv)
    x = x0 + stp*d
    task = "FG_LNSRCH"
  end subroutine new_direction
!
  subroutine update_memory (n, x, g)
    integer, intent(in) :: n
    double precision, intent(in) :: x(n), g(n)
    double precision :: sy, yy
    double precision, external :: ddot
    integer :: k
    k = newest + 1
    if (k > m) k = 1
    s(:,k) = x - x0
    y(:,k) = g - g0
    sy = ddot (n, s(1,k), 1, y(1,k), 1)
    yy = ddot (n, y(1,k), 1, y(1,k), 1)
    if (sy <= 1.d-10*yy .or. yy == 0.d0) return  ! Negative curvature along s: keep the old pairs
    rho(k) = 1.d0/sy
    newest = k
    kept = Min (kept + 1, m)
  end subroutine update_memory
!
  subroutine build_precon (n, x)
!
!  Pair list and force constants for the current geometry.
!
    use molkst_C, only: natoms, id
    use common_arrays_C, only: loc, geo, labels
    integer, intent(in) :: n
    double precision, intent(in) :: x(n)
    double precision, allocatable :: xyz(:,:), frac(:,:)
    integer, allocatable :: atom(:), head(:), next(:), cell_of(:)
    double precision :: tv(3,3), tinv(3,3), h(3), rv(3), r, rr, rhoij, alpha, rref, df(3), w
    integer :: i, j, k, l, ia, ja, nat, nb(3), b(3), c(3), ish(3), lo(3), hi(3), ntv, &
      max_pair, nrow_i, nrow_j, ncell, cb
    logical :: seen
    double precision, allocatable :: tmp_k(:), tmp_u(:,:)
    integer, allocatable :: tmp_i(:), tmp_j(:)
    integer :: offs(3,27), noff, q, o1, o2, o3, i1, i2, i3
!
    if (allocated (pi)) deallocate (pi, pj, pk, pu, diag, var_of)
    allocate (var_of(3,natoms), diag(n))
    var_of = 0
    is_cell = .false.
    do i = 1, n
      var_of(loc(2,i), loc(1,i)) = i
    end do
!
!  Coordinates of the real atoms, and the translation vectors.
!
    allocate (xyz(3,natoms), atom(natoms))
    nat = 0
    ntv = 0
    tv = 0.d0
    do i = 1, natoms
      rv = geo(:,i)
      do k = 1, 3
        if (var_of(k,i) /= 0) rv(k) = x(var_of(k,i))
      end do
      if (labels(i) == 107) then
        ntv = ntv + 1
        if (ntv <= 3) tv(:,ntv) = rv
        do k = 1, 3
          if (var_of(k,i) /= 0) is_cell(var_of(k,i)) = .true.
        end do
      else if (labels(i) /= 99) then
        nat = nat + 1
        xyz(:,nat) = rv
        atom(nat) = i
      end if
    end do
    if (id /= 3 .or. ntv /= 3) ntv = 0
!
!  Bins of at least r_cut on each side, in fractional coordinates for solids.
!
    allocate (frac(3,nat), cell_of(nat), next(nat))
    if (ntv == 3) then
      call inv3 (tv, tinv)
      do i = 1, 3
        rv = tinv(i,:)
        h(i) = 1.d0/Sqrt (Sum (rv**2))      ! Distance between lattice planes
      end do
      do i = 1, nat
        frac(:,i) = Matmul (tinv, xyz(:,i))
        frac(:,i) = frac(:,i) - Floor (frac(:,i))
      end do
    else
      do k = 1, 3
        h(k) = Maxval (xyz(k,:nat)) - Minval (xyz(k,:nat)) + 1.d-6
      end do
      do i = 1, nat
        frac(:,i) = (xyz(:,i) - Minval (xyz(:,:nat), dim = 2))/h
      end do
    end if
    do k = 1, 3
      nb(k) = Max (1, Min (200, Int (h(k)/r_cut)))
    end do
    ncell = nb(1)*nb(2)*nb(3)
    allocate (head(ncell))
    head = 0
    do i = 1, nat
      b = Min (nb - 1, Int (frac(:,i)*nb))
      cb = 1 + b(1) + nb(1)*(b(2) + nb(2)*b(3))
      cell_of(i) = cb
      next(i) = head(cb)
      head(cb) = i
    end do
!
!  Neighbouring bins (no repeats when there are fewer than three bins along a direction).
!
    max_pair = 40*nat + 100
    allocate (tmp_i(max_pair), tmp_j(max_pair), tmp_k(max_pair), tmp_u(3,max_pair))
    npair = 0
    diag = 0.d0
    do i = 1, nat
      b = Min (nb - 1, Int (frac(:,i)*nb))
      noff = 0
      do o3 = -1, 1
        do o2 = -1, 1
          do o1 = -1, 1
            c = b + [o1, o2, o3]
            if (ntv == 3) then
              c = Modulo (c, nb)
            else if (Any (c < 0) .or. Any (c >= nb)) then
              cycle
            end if
            seen = .false.
            do q = 1, noff
              if (All (offs(:,q) == c)) seen = .true.
            end do
            if (seen) cycle
            noff = noff + 1
            offs(:,noff) = c
          end do
        end do
      end do
      nrow_i = row (labels(atom(i)))
      do q = 1, noff
        c = offs(:,q)
        cb = 1 + c(1) + nb(1)*(c(2) + nb(2)*c(3))
        j = head(cb)
        do while (j /= 0)
          if (j > i .or. (j == i .and. ntv == 3)) then
            nrow_j = row (labels(atom(j)))
            alpha = alpha_l(nrow_i, nrow_j)/bohr**2
            rref = rref_l(nrow_i, nrow_j)*bohr
            lo = 0
            hi = 0
            if (ntv == 3) then
              df = frac(:,j) - frac(:,i)
              do k = 1, 3
                lo(k) = Floor (-df(k) - r_cut/h(k))
                hi(k) = Ceiling (-df(k) + r_cut/h(k))
              end do
            end if
            do i3 = lo(3), hi(3)
              do i2 = lo(2), hi(2)
                do i1 = lo(1), hi(1)
                  ish = [i1, i2, i3]
                  if (j == i .and. All (ish == 0)) cycle
                  if (j == i .and. Sum (ish*[1, 1000, 1000000]) < 0) cycle ! Each self-image once
                  if (ntv == 3) then
                    rv = Matmul (tv, df + Dble (ish))
                  else
                    rv = xyz(:,j) - xyz(:,i)
                  end if
                  rr = Sum (rv**2)
                  if (rr > r_cut**2) cycle
                  rhoij = Exp (alpha*(rref**2 - rr))
                  if (rhoij < rho_min) cycle
                  if (j == i) cycle               ! An atom and its own image move together
                  r = Sqrt (rr)
                  if (npair == max_pair) cycle
                  npair = npair + 1
                  tmp_i(npair) = atom(i)
                  tmp_j(npair) = atom(j)
                  tmp_k(npair) = k_r*rhoij
                  tmp_u(:,npair) = rv/r
                end do
              end do
            end do
          end if
          j = next(j)
        end do
      end do
    end do
    allocate (pi(npair), pj(npair), pk(npair), pu(3,npair))
    pi = tmp_i(:npair)
    pj = tmp_j(:npair)
    pk = tmp_k(:npair)
    pu = tmp_u(:,:npair)
!
!  Diagonal, for the Jacobi preconditioner of the conjugate gradients.
!
    do l = 1, npair
      do k = 1, 3
        w = pk(l)*pu(k,l)**2
        ia = var_of(k,pi(l))
        ja = var_of(k,pj(l))
        if (ia /= 0) diag(ia) = diag(ia) + w
        if (ja /= 0) diag(ja) = diag(ja) + w
      end do
    end do
    diag = diag + c_stab
    cell_diag = c_stab*Max (1, nat)
    where (is_cell) diag = cell_diag
  contains
    integer function row (iz)
      integer, intent(in) :: iz
      row = 3
      if (iz <= 2) then
        row = 1
      else if (iz <= 10) then
        row = 2
      end if
    end function row
    double precision function alpha_l (a, b)
      integer, intent(in) :: a, b
      double precision, parameter :: t(3,3) = reshape ([1.0d0, 0.3949d0, 0.3949d0, &
        0.3949d0, 0.28d0, 0.28d0, 0.3949d0, 0.28d0, 0.28d0], [3, 3])
      alpha_l = t(a,b)
    end function alpha_l
    double precision function rref_l (a, b)
      integer, intent(in) :: a, b
      double precision, parameter :: t(3,3) = reshape ([1.35d0, 2.10d0, 2.53d0, &
        2.10d0, 2.87d0, 3.40d0, 2.53d0, 3.40d0, 3.40d0], [3, 3])
      rref_l = t(a,b)
    end function rref_l
  end subroutine build_precon
!
  subroutine inv3 (a, b)
    double precision, intent(in) :: a(3,3)
    double precision, intent(out) :: b(3,3)
    double precision :: det
    b(1,1) = a(2,2)*a(3,3) - a(2,3)*a(3,2)
    b(1,2) = a(1,3)*a(3,2) - a(1,2)*a(3,3)
    b(1,3) = a(1,2)*a(2,3) - a(1,3)*a(2,2)
    b(2,1) = a(2,3)*a(3,1) - a(2,1)*a(3,3)
    b(2,2) = a(1,1)*a(3,3) - a(1,3)*a(3,1)
    b(2,3) = a(1,3)*a(2,1) - a(1,1)*a(2,3)
    b(3,1) = a(2,1)*a(3,2) - a(2,2)*a(3,1)
    b(3,2) = a(1,2)*a(3,1) - a(1,1)*a(3,2)
    b(3,3) = a(1,1)*a(2,2) - a(1,2)*a(2,1)
    det = a(1,1)*b(1,1) + a(1,2)*b(2,1) + a(1,3)*b(3,1)
    b = b/det
  end subroutine inv3
!
  subroutine apply_p (n, v, w)
!
!  w = P v
!
    integer, intent(in) :: n
    double precision, intent(in) :: v(n)
    double precision, intent(out) :: w(n)
    integer :: l, k, ia, ja
    double precision :: t
    w = c_stab*v
    where (is_cell) w = cell_diag*v
    do l = 1, npair
      t = 0.d0
      do k = 1, 3
        ia = var_of(k,pi(l))
        ja = var_of(k,pj(l))
        if (ia /= 0) t = t - pu(k,l)*v(ia)
        if (ja /= 0) t = t + pu(k,l)*v(ja)
      end do
      if (t == 0.d0) cycle
      t = pk(l)*t
      do k = 1, 3
        ia = var_of(k,pi(l))
        ja = var_of(k,pj(l))
        if (ia /= 0) w(ia) = w(ia) - t*pu(k,l)
        if (ja /= 0) w(ja) = w(ja) + t*pu(k,l)
      end do
    end do
  end subroutine apply_p
!
!
  subroutine solve_p (n, b)
!
!  b := P^-1 b, by conjugate gradients with a Jacobi preconditioner.
!
    integer, intent(in) :: n
    double precision, intent(inout) :: b(n)
    double precision :: rz, rz_new, a, bnorm
    double precision, external :: ddot
    integer :: it
    bnorm = Sqrt (ddot (n, b, 1, b, 1))
    if (bnorm == 0.d0) return
    z_cg = b/diag              ! Starting guess
    call apply_p (n, z_cg, q_cg)
    r_cg = b - q_cg
    b = z_cg                   ! b now holds the solution
    z_cg = r_cg/diag
    p_cg = z_cg
    rz = ddot (n, r_cg, 1, z_cg, 1)
    do it = 1, 1000
      if (Sqrt (ddot (n, r_cg, 1, r_cg, 1)) < 1.d-8*bnorm) exit
      call apply_p (n, p_cg, q_cg)
      a = rz/ddot (n, p_cg, 1, q_cg, 1)
      b = b + a*p_cg
      r_cg = r_cg - a*q_cg
      z_cg = r_cg/diag
      rz_new = ddot (n, r_cg, 1, z_cg, 1)
      p_cg = z_cg + (rz_new/rz)*p_cg
      rz = rz_new
    end do
    n_cg = it
  end subroutine solve_p
!
  subroutine plbfgs_end ()
    if (allocated (s)) deallocate (s, y, rho, x0, g0, d, is_cell, r_cg, p_cg, q_cg, z_cg, py)
    if (allocated (pi)) deallocate (pi, pj, pk, pu, diag, var_of)
    kept = 0
    npair = 0
  end subroutine plbfgs_end
end module lbfgs_precon

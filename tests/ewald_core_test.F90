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

! Unit test of the Ewald summation core (src/integrals/ewald.F90, used by EWALD):
!   - Madelung constants of NaCl (cubic cell, and the triclinic primitive fcc cell) and
!     of CsCl, each for four values of the splitting parameter alpha;
!   - E = 1/2 sum q v (energy and potential agree);
!   - the atom gradient and the derivative with respect to the cell vectors, dE/dh,
!     against central finite differences, for a charged triclinic cell.
! Exits with status 1 if any check fails.
program ewald_core_test
  use ewald_C, only : ewald_setup, ewald_energy_gradient, ewald_potential
  implicit none
  double precision :: h(3,3)
  double precision, allocatable :: x(:,:), q(:)
  integer :: nfail
  nfail = 0
!
! NaCl, conventional cubic cell, a = 1, r0 = 1/2; M = 1.747564594633
!
  allocate(x(3,8), q(8))
  h = 0.d0; h(1,1) = 1.d0; h(2,2) = 1.d0; h(3,3) = 1.d0
  x(:,1) = (/0.0d0, 0.0d0, 0.0d0/); x(:,2) = (/0.5d0, 0.5d0, 0.0d0/)
  x(:,3) = (/0.5d0, 0.0d0, 0.5d0/); x(:,4) = (/0.0d0, 0.5d0, 0.5d0/)
  x(:,5) = (/0.5d0, 0.0d0, 0.0d0/); x(:,6) = (/0.0d0, 0.5d0, 0.0d0/)
  x(:,7) = (/0.0d0, 0.0d0, 0.5d0/); x(:,8) = (/0.5d0, 0.5d0, 0.5d0/)
  q(1:4) = 1.d0; q(5:8) = -1.d0
  call madelung("NaCl, cubic cell", 8, x, q, h, 0.5d0, 4, 1.747564594633d0)
  deallocate(x, q)
!
! NaCl, primitive fcc cell (triclinic)
!
  allocate(x(3,2), q(2))
  h(:,1) = (/0.0d0, 0.5d0, 0.5d0/); h(:,2) = (/0.5d0, 0.0d0, 0.5d0/); h(:,3) = (/0.5d0, 0.5d0, 0.0d0/)
  x(:,1) = 0.d0; x(:,2) = (/0.5d0, 0.0d0, 0.0d0/)
  q = (/1.d0, -1.d0/)
  call madelung("NaCl, primitive fcc cell", 2, x, q, h, 0.5d0, 1, 1.747564594633d0)
!
! CsCl, simple cubic, r0 = sqrt(3)/2; M = 1.762674773070
!
  h = 0.d0; h(1,1) = 1.d0; h(2,2) = 1.d0; h(3,3) = 1.d0
  x(:,1) = 0.d0; x(:,2) = 0.5d0
  call madelung("CsCl", 2, x, q, h, sqrt(3.d0)/2.d0, 1, 1.762674773070d0)
  deallocate(x, q)
!
! Charged triclinic cell: dE/dr and dE/dh against finite differences
!
  call fd_check()
  if (nfail > 0) then
    write(*,'(i0,a)') nfail, " check(s) failed"
    stop 1
  end if
  write(*,'(a)') "All Ewald core checks passed"
contains
  subroutine check(label, err, tol)
    character(len=*), intent(in) :: label
    double precision, intent(in) :: err, tol
    if (abs(err) > tol) then
      nfail = nfail + 1
      write(*,'(a,a,es10.2,a,es10.2)') "FAIL ", label, err, "  tolerance", tol
    end if
  end subroutine check
!
  subroutine madelung(label, n, x, q, h, r0, npair, mref)
    character(len=*), intent(in) :: label
    integer, intent(in) :: n, npair
    double precision, intent(in) :: x(3,n), q(n), h(3,3), r0, mref
    double precision :: e, g(3,n), dedh(3,3), v(n), m, alphas(4), hs(3,3), xs(3,n), scale
    integer :: ia
    alphas = (/0.d0, 2.d0, 4.d0, 8.d0/)   ! 0: the default alpha from the tolerance
    scale = 10.d0                         ! put the lattice on an Angstrom-like scale
    hs = h*scale; xs = x*scale
    do ia = 1, 4
      call ewald_setup(n, xs, hs, 1.d-12, 0.d0, alphas(ia)/scale)
      call ewald_energy_gradient(n, xs, q, e, g, dedh)
      call ewald_potential(n, q, v)
      m = -e*r0*scale/npair
      write(*,'(a26,a,f5.2,a,f16.12,a,es9.2,a,es9.2,a,es9.2)') label, "  alpha*a=", alphas(ia), &
        "  M=", m, "  error ", m - mref, "  |E-qv/2| ", abs(e - 0.5d0*sum(q*v)), "  max|g| ", maxval(abs(g))
      call check(label//": Madelung constant", m - mref, 1.d-9)
      call check(label//": E - 1/2 sum q v", e - 0.5d0*sum(q*v), 1.d-9)
      call check(label//": gradient at a lattice site", maxval(abs(g)), 1.d-8)
    end do
  end subroutine madelung
!
  subroutine fd_check()
    integer, parameter :: n = 12
    double precision :: h(3,3), x(3,n), q(n), e, g(3,n), dedh(3,3), v(n), ep, em, step, &
      gfd, err, errh, r
    integer :: i, k
!   A fixed, irregular cell, charges and positions (no random numbers, so the same on every
!   compiler); net charge non-zero, so the neutralising-background term is tested too
    h(:,1) = (/9.0d0, 0.0d0, 0.0d0/)
    h(:,2) = (/2.0d0, 8.5d0, 0.0d0/)
    h(:,3) = (/-1.5d0, 1.0d0, 10.0d0/)
    do i = 1, n
      r = 0.5d0 + 0.5d0*sin(1.7d0*i)
      x(:,i) = h(:,1)*r + h(:,2)*(0.5d0 + 0.5d0*cos(2.3d0*i)) + h(:,3)*(0.5d0 + 0.5d0*sin(0.9d0*i + 1.d0))
      q(i) = sin(3.1d0*i + 0.4d0)
    end do
    call ewald_setup(n, x, h, 1.d-12, 0.d0, 0.45d0)
    call ewald_energy_gradient(n, x, q, e, g, dedh)
    call ewald_potential(n, q, v)
    call check("triclinic: E - 1/2 sum q v", e - 0.5d0*sum(q*v), 1.d-9)
    step = 1.d-4
    err = 0.d0
    do i = 1, n
      do k = 1, 3
        x(k,i) = x(k,i) + step
        call energy(n, x, q, h, ep)
        x(k,i) = x(k,i) - 2*step
        call energy(n, x, q, h, em)
        x(k,i) = x(k,i) + step
        gfd = (ep - em)/(2*step)
        err = max(err, abs(gfd - g(k,i)))
      end do
    end do
    errh = 0.d0
    do i = 1, 3
      do k = 1, 3
        h(k,i) = h(k,i) + step
        call energy(n, x, q, h, ep)
        h(k,i) = h(k,i) - 2*step
        call energy(n, x, q, h, em)
        h(k,i) = h(k,i) + step
        gfd = (ep - em)/(2*step)
        errh = max(errh, abs(gfd - dedh(k,i)))
      end do
    end do
    write(*,'(a,f8.4,a,f12.6,a,es10.2,a,es10.2)') "triclinic, net charge", sum(q), ":  E=", e, &
      "  max |dE/dr - FD| ", err, "  max |dE/dh - FD| ", errh
    call check("triclinic: dE/dr against finite differences", err, 1.d-6)
    call check("triclinic: dE/dh against finite differences", errh, 1.d-6)
  end subroutine fd_check
!
  subroutine energy(n, x, q, h, e)
    integer, intent(in) :: n
    double precision, intent(in) :: x(3,n), q(n), h(3,3)
    double precision, intent(out) :: e
    double precision :: g(3,n), dedh(3,3)
!   fixed alpha, so the finite differences see one function
    call ewald_setup(n, x, h, 1.d-12, 0.d0, 0.45d0)
    call ewald_energy_gradient(n, x, q, e, g, dedh)
  end subroutine energy
end program ewald_core_test

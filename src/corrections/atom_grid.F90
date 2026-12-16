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

module atom_grid_C
!
!  Atoms (and their images) binned on a grid, to find the atoms near a given
!  atom without a loop over all atoms.  Used where a loop over all pairs of
!  atoms only acts on pairs closer than a fixed distance: visiting just the
!  atoms grid_near returns, in the same increasing order, gives the same result.
!
!  grid_init (rcut, m1, m2, m3): bin every point
!      coord(:,a) + tvec(:,1)*i1 + tvec(:,2)*i2 + tvec(:,3)*i3,
!      |i1| <= m1, |i2| <= m2, |i3| <= m3 (only the atoms themselves if id == 0),
!      that lies within rcut of the box holding the atoms.
!  grid_near (ia, jmin, jmax, c, n): c(1:n) = the atoms b, jmin <= b <= jmax,
!      in increasing order, that have a binned point closer than rcut to atom ia.
!  grid_near_ts (ia, jmin, jmax, c, n, mark): the same, safe to call from
!      several threads at once: mark(numat) is the caller's own work array, all
!      0 before its first use, and each ia may be asked for only once per mark.
!  grid_free
!
  implicit none
  private
  public :: grid_init, grid_near, grid_near_ts, grid_free
  integer :: nbin(3), np, stamp = 0
  integer, allocatable :: patom(:), bin_start(:), bin_pts(:), mark(:)
  double precision :: lo(3), edge(3), rc
  double precision, allocatable :: pxyz(:,:)
contains
  subroutine grid_init (rcut, m1, m2, m3)
    use molkst_C, only : numat, id
    use common_arrays_C, only : coord, tvec
    double precision, intent (in) :: rcut
    integer, intent (in) :: m1, m2, m3
    integer :: a, pass, ib(3), ibin, nbins, d, i1, i2, i3, n1, n2, n3
    integer, allocatable :: pbin(:), tmp(:)
    double precision :: x(3), hi(3), width(3), e, nb_d(3)
    call grid_free ()
    rc = rcut
    do d = 1, 3
      lo(d) = minval(coord(d,1:numat)) - rc
      hi(d) = maxval(coord(d,1:numat)) + rc
    end do
    n1 = 0
    n2 = 0
    n3 = 0
    if (id /= 0) then
      n1 = m1
      n2 = m2
      n3 = m3
    end if
    np = 0
    do pass = 1, 2
      if (pass == 2) allocate (pxyz(3, Max(np,1)), patom(Max(np,1)))
      np = 0
      do i1 = -n1, n1
        do i2 = -n2, n2
          do i3 = -n3, n3
            do a = 1, numat
              x(:) = coord(:, a)
              if (id /= 0) x(:) = coord(:, a) + tvec(:, 1)*i1 + tvec(:, 2)*i2 + tvec(:, 3)*i3
              if (any(x < lo) .or. any(x > hi)) cycle
              np = np + 1
              if (pass == 2) then
                pxyz(:, np) = x
                patom(np) = a
              end if
            end do
          end do
        end do
      end do
    end do
!
!  Bins at least rcut wide, so that the points within rcut of an atom are in
!  its bin or the 26 around it; no more bins than about twice the points.
!
    width = hi - lo
    e = rc
    do
      nb_d = max(1.d0, aint(width/e))
      if (nb_d(1)*nb_d(2)*nb_d(3) <= dble(2*np + 1000)) exit
      e = e*1.25d0
    end do
    nbin = nint(nb_d)
    edge = width/nbin
    nbins = nbin(1)*nbin(2)*nbin(3)
    allocate (pbin(Max(np,1)), bin_start(nbins + 1), bin_pts(Max(np,1)), mark(numat), tmp(nbins))
    bin_start = 0
    do a = 1, np
      ib = min(nbin - 1, max(0, int((pxyz(:, a) - lo)/edge)))
      pbin(a) = ib(1) + nbin(1)*(ib(2) + nbin(2)*ib(3)) + 1
      bin_start(pbin(a) + 1) = bin_start(pbin(a) + 1) + 1
    end do
    bin_start(1) = 1
    do ibin = 1, nbins
      bin_start(ibin + 1) = bin_start(ibin + 1) + bin_start(ibin)
    end do
    tmp = bin_start(1:nbins)
    do a = 1, np
      bin_pts(tmp(pbin(a))) = a
      tmp(pbin(a)) = tmp(pbin(a)) + 1
    end do
    deallocate (pbin, tmp)
    mark = 0
    stamp = 0
  end subroutine grid_init

  subroutine grid_near (ia, jmin, jmax, c, ncand)
    integer, intent (in) :: ia, jmin, jmax
    integer, intent (out) :: c(*), ncand
    stamp = stamp + 1
    call near (ia, jmin, jmax, c, ncand, mark, stamp)
  end subroutine grid_near

  subroutine grid_near_ts (ia, jmin, jmax, c, ncand, mk)
    integer, intent (in) :: ia, jmin, jmax
    integer, intent (out) :: c(*), ncand
    integer, intent (inout) :: mk(*)
    call near (ia, jmin, jmax, c, ncand, mk, ia)
  end subroutine grid_near_ts

  subroutine near (ia, jmin, jmax, c, ncand, mk, st)
    use common_arrays_C, only : coord
    integer, intent (in) :: ia, jmin, jmax, st
    integer, intent (out) :: c(*), ncand
    integer, intent (inout) :: mk(*)
    integer :: ib(3), ix, iy, iz, ibin, q, p, b
    double precision :: d2
    ncand = 0
    ib = min(nbin - 1, max(0, int((coord(:, ia) - lo)/edge)))
    do iz = max(0, ib(3) - 1), min(nbin(3) - 1, ib(3) + 1)
      do iy = max(0, ib(2) - 1), min(nbin(2) - 1, ib(2) + 1)
        do ix = max(0, ib(1) - 1), min(nbin(1) - 1, ib(1) + 1)
          ibin = ix + nbin(1)*(iy + nbin(2)*iz) + 1
          do q = bin_start(ibin), bin_start(ibin + 1) - 1
            p = bin_pts(q)
            b = patom(p)
            if (b > jmax .or. b < jmin) cycle
            if (mk(b) == st) cycle
            d2 = (pxyz(1, p) - coord(1, ia))**2 + (pxyz(2, p) - coord(2, ia))**2 + (pxyz(3, p) - coord(3, ia))**2
            if (d2 >= rc*rc) cycle
            mk(b) = st
            ncand = ncand + 1
            c(ncand) = b
          end do
        end do
      end do
    end do
    call sort_ints (c, ncand)
  end subroutine near

  subroutine sort_ints (c, n)
!  Increasing order: insertion sort for short lists, heapsort otherwise
    integer, intent (inout) :: c(*)
    integer, intent (in) :: n
    integer :: p, q, t, last
    if (n < 32) then
      do p = 2, n
        t = c(p)
        q = p - 1
        do while (q >= 1)
          if (c(q) <= t) exit
          c(q + 1) = c(q)
          q = q - 1
        end do
        c(q + 1) = t
      end do
      return
    end if
    do p = n/2, 1, -1
      call sift (p, n)
    end do
    do last = n, 2, -1
      t = c(1)
      c(1) = c(last)
      c(last) = t
      call sift (1, last - 1)
    end do
  contains
    subroutine sift (start, m)
      integer, intent (in) :: start, m
      integer :: r, ch, v
      r = start
      v = c(r)
      do
        ch = 2*r
        if (ch > m) exit
        if (ch < m) then
          if (c(ch + 1) > c(ch)) ch = ch + 1
        end if
        if (c(ch) <= v) exit
        c(r) = c(ch)
        r = ch
      end do
      c(r) = v
    end subroutine sift
  end subroutine sort_ints

  subroutine grid_free ()
    if (allocated(pxyz)) deallocate (pxyz)
    if (allocated(patom)) deallocate (patom)
    if (allocated(bin_start)) deallocate (bin_start)
    if (allocated(bin_pts)) deallocate (bin_pts)
    if (allocated(mark)) deallocate (mark)
  end subroutine grid_free
end module atom_grid_C

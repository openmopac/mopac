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

module d3_cache_C
!
!  The D3 coordination numbers and dispersion energy of the last geometry.
!  The gradient step calls edisp and gdisp at the geometry the energy step has
!  just used; both start from ncoord (an all-pairs sum), and edisp's energy is
!  the same again.  d3_cn and d3_e_lookup give back the stored values when
!  everything they depend on is bitwise the same: the coordinates and
!  translation vectors (in bohr, as edisp and gdisp see them), the image ranges,
!  the atom types, the covalent radii and the damping parameters.
!
  implicit none
  private
  public :: d3_cn, d3_e_lookup, d3_e_store
  integer :: n_c = -1, img_c(4) = 0
  logical :: e_ok = .false.
  double precision, allocatable :: xyz_c(:,:), cn_c(:)
  integer, allocatable :: nat_c(:)
  double precision :: tv_c(3,3) = 0.d0, rcov_c(94) = 0.d0, par_c(4) = 0.d0, e6_c = 0.d0, e8_c = 0.d0
contains
  logical function same_geo (n, nat, rcov)
    use common_arrays_C, only : coord, tvec
    use molkst_C, only : id, l1u, l2u, l3u
    integer, intent (in) :: n, nat(*)
    double precision, intent (in) :: rcov(94)
    same_geo = .false.
    if (n /= n_c) return
    if (any(img_c /= (/id, l1u, l2u, l3u/))) return
    if (any(nat(1:n) /= nat_c(1:n))) return
    if (any(rcov /= rcov_c)) return
    if (any(tvec /= tv_c)) return
    if (any(coord(:,1:n) /= xyz_c(:,1:n))) return
    same_geo = .true.
  end function same_geo

  subroutine d3_cn (n, rcov, nat, cn)
    use common_arrays_C, only : coord, tvec
    use molkst_C, only : id, l1u, l2u, l3u
    integer, intent (in) :: n, nat(*)
    double precision, intent (in) :: rcov(94)
    double precision, intent (out) :: cn(*)
    if (same_geo(n, nat, rcov)) then
      cn(1:n) = cn_c(1:n)
      return
    end if
    call ncoord (n, rcov, nat, cn)
    if (allocated(xyz_c)) deallocate (xyz_c, cn_c, nat_c)
    allocate (xyz_c(3,n), cn_c(n), nat_c(n))
    xyz_c = coord(:,1:n)
    cn_c = cn(1:n)
    nat_c = nat(1:n)
    tv_c = tvec
    rcov_c = rcov
    img_c = (/id, l1u, l2u, l3u/)
    n_c = n
    e_ok = .false.
  end subroutine d3_cn

  logical function d3_e_lookup (n, nat, rcov, par, e6, e8)
!  Call after d3_cn at this geometry
    integer, intent (in) :: n, nat(*)
    double precision, intent (in) :: rcov(94), par(4)
    double precision, intent (out) :: e6, e8
    d3_e_lookup = .false.
    if (.not. e_ok) return
    if (any(par /= par_c)) return
    if (.not. same_geo(n, nat, rcov)) return
    e6 = e6_c
    e8 = e8_c
    d3_e_lookup = .true.
  end function d3_e_lookup

  subroutine d3_e_store (par, e6, e8)
    double precision, intent (in) :: par(4), e6, e8
    par_c = par
    e6_c = e6
    e8_c = e8
    e_ok = .true.
  end subroutine d3_e_store
end module d3_cache_C

  subroutine gdisp(r0ab, rs6, alp6, c6ab, s6, s8, mxc, r2r4, rcov, rs8, alp8, dxyz_temp)
!
! Calculates the derivative (gradient) of the D3 dispersion term,
! based on material provided by Stefan Grimme, University of Muenster, Germany
! v3.1 of the DFTD3 library
!
  use common_arrays_C, only: nat, cell_ijk, Vab, coord
  use molkst_C, only : numat, l123, l1u, l2u, l3u
  use d3_cache_C, only : d3_cn
!$ use omp_lib
  implicit none
  double precision, parameter :: k1 = 16.d0
  integer, parameter :: max_elem = 94, maxc = 5 ! maximum coordination number references per element
  double precision :: &
  c6ab(max_elem, max_elem, maxc, maxc, 3), & ! C6 for all element pairs
  dxyz_temp(3,numat*l123),                 & ! Contribution to gradient, per atom and cell image
  rcov(max_elem),                          & ! covalent radii
  cn(numat),                               & ! coordination numbers of the atoms
  r0ab(max_elem, max_elem),                & ! cut  -  off radii for all element pairs
  rs6, alp6, s6, s8, r2r4(max_elem), rs8, alp8
  integer :: mxc(max_elem)
!
!  Local variables
!
  integer :: i, j, linij, iii, jjj, i_cell, j_cell, kkkk
  double precision :: R0, r2, damp6, damp8, c6, tmp1, tmp2, r, dc6_rest, rij(3), dc6iji, dc6ijj, r6, r7, t6, t8, &
  rcovij, expterm, dcn,x1, r42, r8, r9
  double precision, allocatable :: drij(:), dc6i(:), dcol(:,:)
  integer :: nt, ith, k, cell(3), t
  double precision :: v(3), rowsum
  integer :: bcap, blk0, blk1, nb, p
  integer, allocatable :: boff(:), kbuf(:)
  double precision, allocatable :: gbuf(:,:)
  double precision, external :: distance
  integer, external :: lin
!
! In this subroutine, array "coord" is in atomic units, not Angstroms.
!
  i = (numat*(numat + 1))/2
  allocate(drij(i), dc6i(numat))
  call d3_cn(numat, rcov, nat, cn)
  dc6i = 0.d0
  dc6_rest = 0.0d0
  nt = 1
!$ nt = omp_get_max_threads()
  if (nt > 1 .and. numat > 64) then
!
!  drij (numat**2/2 words, 2.5 GB at 25k atoms) is set to zero row by row by
!  the threads that use the rows in loop 1, so that its pages are spread over
!  the memory of all the threads instead of the one that touched it first.
!
!$omp parallel do schedule(static, 8) private(i)
    do i = 1, numat
      drij((i*(i - 1))/2 + 1:(i*(i + 1))/2) = 0.d0
    end do
!$omp end parallel do
    call gdisp_threaded()
    return
  end if
  drij = 0.d0
  do i = 2, numat
    do j = 1, i - 1
      r = distance(j,i)
      if (r < 0.1d0) cycle
      r2 = r**2
      if (r2 > 10000.d0) cycle
      linij = lin(i,j)
      r0 = r0ab(nat(j),nat(i))
      r42=r2r4(nat(i))*r2r4(nat(j))
      call get_dC6_dCNij(maxc, max_elem, c6ab, mxc(nat(i)), &
            mxc(nat(j)), cn(i), cn(j), nat(i), nat(j), &
            c6, dc6iji, dc6ijj)
      r6 = r2*r2*r2
      r7 = r6*r
      r8=r6*r2
      r9=r8*r
!
!  Calculate damping functions
!
      t6  =  (r/(rs6*R0))**( - alp6)
      damp6  = 1.d0/( 1.d0 + 6.d0*t6 )
      t8 = (r/(rs8*R0))**(-alp8)
          damp8 =1.d0/( 1.d0+6.d0*t8 )
      tmp1 = s6*6.d0*damp6*C6/r7
      tmp2=s8*6.d0*C6*r42*damp8/r9
      drij(linij) = drij(linij) - tmp1 - 4.d0*tmp2
      drij(linij) = drij(linij)  + tmp1*alp6*t6*damp6 +3.d0*tmp2*alp8*t8*damp8
      dc6_rest = s6/r6*damp6 +3.d0*s8*r42/r8*damp8
!
!     saving all f_dmp/r6*dC6(ij)/dCN(i) for each atom for later
!
      dc6i(i) = dc6i(i) + dc6_rest*dc6iji
      dc6i(j) = dc6i(j) + dc6_rest*dc6ijj
    end do
  end do
!
! After calculating all derivatives dE/dr_ij w.r.t. distances,
! the grad w.r.t. the coordinates is calculated dE/dr_ij * dr_ij/dxyz_i
!
  do i = 2, numat
    do j = 1, i - 1
      linij = lin(i,j)
      r = distance(j,i)
      if (r < 0.1d0) cycle
      r2 = r**2
      rij = Vab
      r2 = sum(rij*rij)
      r = dsqrt(r2)
      if (r2 < 100.d0) then
        rcovij = rcov(nat(i)) + rcov(nat(j))
        expterm = exp( - k1*(rcovij/r - 1.d0))
        dcn =  - k1*rcovij*expterm/(r*r*(expterm + 1.d0)*(expterm + 1.d0))
      else
        dcn = 0.d0
      end if
      x1 = drij(linij) + dcn*(dc6i(i) + dc6i(j))
      iii = l123*(i - 1)
      jjj = l123*(j - 1)
!
!  distance(j,i) moved atom j by cell_ijk to bring it near atom i; equivalently, atom i is in
!  image -cell_ijk (column kkkk) of atom j, which stays in the central cell.  Putting the two
!  atoms in different images is what gives the derivative with respect to the translation vectors.
!
      kkkk = (l3u - cell_ijk(3)) + (2*l3u + 1)*(l2u - cell_ijk(2) + (2*l2u + 1)*(l1u - cell_ijk(1))) + 1
      i_cell = iii + kkkk
      j_cell = jjj + (l123 + 1)/2
      dxyz_temp(:,i_cell) = dxyz_temp(:,i_cell) + x1*rij/r
      dxyz_temp(:,j_cell) = dxyz_temp(:,j_cell) - x1*rij/r
    end do
  end do
  return

  contains
!
!  gdisp with several threads.
!
!  Loop 1: the rows i are shared out between threads.  drij(lin(i,j)) has one
!  writer.  dc6i(i) gets the row's terms in the serial order; the terms that
!  the serial code added to dc6i(j) (j < i) go to a per-thread column array
!  dcol(:, thread), and these are added to dc6i afterwards in thread order.
!  (With one thread the serial code above is used.)
!
!  Loop 2: atom k's gradient block is written by one thread, which adds the
!  terms in the serial order: first the pairs (k, j < k), then (i > k, k).
!  Each pair is computed twice, once for each atom; the arithmetic is the
!  serial code's.
!
  subroutine gdisp_threaded()
  allocate (dcol(numat, nt))
  dcol = 0.d0
!$omp parallel private(ith, i, j, r, v, cell, r2, linij, r0, r42, c6, dc6iji, dc6ijj, &
!$omp   r6, r7, r8, r9, t6, damp6, t8, damp8, tmp1, tmp2, dc6_rest, rowsum)
  ith = 1
!$ ith = omp_get_thread_num() + 1
!$omp do schedule(static, 8)
  do i = 2, numat
    rowsum = 0.d0
    do j = 1, i - 1
      call distance_v(coord, j, i, r, v, cell)
      if (r < 0.1d0) cycle
      r2 = r**2
      if (r2 > 10000.d0) cycle
      linij = lin(i,j)
      r0 = r0ab(nat(j),nat(i))
      r42=r2r4(nat(i))*r2r4(nat(j))
      call get_dC6_dCNij(maxc, max_elem, c6ab, mxc(nat(i)), &
            mxc(nat(j)), cn(i), cn(j), nat(i), nat(j), &
            c6, dc6iji, dc6ijj)
      r6 = r2*r2*r2
      r7 = r6*r
      r8=r6*r2
      r9=r8*r
      t6  =  (r/(rs6*R0))**( - alp6)
      damp6  = 1.d0/( 1.d0 + 6.d0*t6 )
      t8 = (r/(rs8*R0))**(-alp8)
          damp8 =1.d0/( 1.d0+6.d0*t8 )
      tmp1 = s6*6.d0*damp6*C6/r7
      tmp2=s8*6.d0*C6*r42*damp8/r9
      drij(linij) = drij(linij) - tmp1 - 4.d0*tmp2
      drij(linij) = drij(linij)  + tmp1*alp6*t6*damp6 +3.d0*tmp2*alp8*t8*damp8
      dc6_rest = s6/r6*damp6 +3.d0*s8*r42/r8*damp8
      rowsum = rowsum + dc6_rest*dc6iji
      dcol(j, ith) = dcol(j, ith) + dc6_rest*dc6ijj
    end do
    dc6i(i) = rowsum
  end do
!$omp end do
!$omp end parallel
  do k = 1, numat
    do t = 1, nt
      dc6i(k) = dc6i(k) + dcol(k, t)
    end do
  end do
  deallocate (dcol)

!
!  Loop 2.  Each pair (i, j < i) gives g = x1*rij/r, added to atom i's block
!  (image kkkk) and subtracted from atom j's central block.  In the serial loop
!  atom k's blocks get first the terms of the pairs (k, j < k), in increasing
!  j, and then those of the pairs (i > k, k), in increasing i.  The rows are
!  taken in blocks: pass 1 (rows in parallel) computes g once per pair, keeps it,
!  and adds the row's own terms to atom i; pass 2 (atoms k in parallel) then
!  subtracts the block's terms of the rows i > k from atom k, in increasing i.
!  Every block of dxyz_temp thus gets the serial loop's terms (the same
!  arithmetic) in the serial loop's order.
!
  bcap = 4000000
  allocate (boff(numat + 1), gbuf(3, Max(bcap, numat)), kbuf(Max(bcap, numat)))
  blk0 = 2
  do while (blk0 <= numat)
    nb = 0
    blk1 = blk0
    do while (blk1 <= numat)
      if (nb + blk1 - 1 > bcap .and. blk1 > blk0) exit
      boff(blk1) = nb
      nb = nb + blk1 - 1
      blk1 = blk1 + 1
    end do
    blk1 = blk1 - 1
!$omp parallel do schedule(dynamic, 16) private(i, j, linij, r, v, cell, r2, rij, &
!$omp   rcovij, expterm, dcn, x1, kkkk, i_cell, p)
    do i = blk0, blk1
      do j = 1, i - 1
        p = boff(i) + j
        kbuf(p) = 0
        linij = lin(i,j)
        call distance_v(coord, j, i, r, v, cell)
        if (r < 0.1d0) cycle
        r2 = r**2
        rij = v
        r2 = sum(rij*rij)
        r = dsqrt(r2)
        if (r2 < 100.d0) then
          rcovij = rcov(nat(i)) + rcov(nat(j))
          expterm = exp( - k1*(rcovij/r - 1.d0))
          dcn =  - k1*rcovij*expterm/(r*r*(expterm + 1.d0)*(expterm + 1.d0))
        else
          dcn = 0.d0
        end if
        x1 = drij(linij) + dcn*(dc6i(i) + dc6i(j))
        kkkk = (l3u - cell(3)) + (2*l3u + 1)*(l2u - cell(2) + (2*l2u + 1)*(l1u - cell(1))) + 1
        gbuf(:, p) = x1*rij/r
        kbuf(p) = kkkk
        i_cell = l123*(i - 1) + kkkk
        dxyz_temp(:,i_cell) = dxyz_temp(:,i_cell) + gbuf(:, p)
      end do
    end do
!$omp end parallel do
!$omp parallel do schedule(dynamic, 64) private(k, i, j_cell, p)
    do k = 1, blk1 - 1
      j_cell = l123*(k - 1) + (l123 + 1)/2   ! atom k stays in the central cell (see the serial loop)
      do i = Max(blk0, k + 1), blk1
        p = boff(i) + k
        if (kbuf(p) == 0) cycle
        dxyz_temp(:,j_cell) = dxyz_temp(:,j_cell) - gbuf(:, p)
      end do
    end do
!$omp end parallel do
    blk0 = blk1 + 1
  end do
  deallocate (boff, gbuf, kbuf)
  end subroutine gdisp_threaded
  end subroutine gdisp


  subroutine ncoord(natoms, rcov, nat, cn)
  use common_arrays_C, only: coord
  implicit none
  integer nat(*),natoms, i, j, cell(3)
  double precision cn(*), rcov(94)
  double precision r, damp, xn, rr, rco, v(3)
!
!  Each cn(i) is a sum over j in a fixed order, so the atoms i are shared out
!  between threads; distance_v is the thread-safe form of distance.
!
!$omp parallel do schedule(static) if (natoms > 64) private(i, j, xn, r, v, cell, rco, rr, damp)
  do i = 1, natoms
    xn = 0.0d0
    do j = 1, natoms
        if (j /= i) then
          call distance_v(coord, i, j, r, v, cell)
! covalent distance in Bohr
          rco = rcov(nat(i)) + rcov(nat(j))
          rr = rco/r
! counting function exponential has a better long - range behavior than MHGs inverse damping
          damp = 1.d0/(1.d0 + exp( -16.d0*(rr - 1.0d0)))
          xn = xn + damp
        end if
    end do
    cn(i) = xn
  end do
!$omp end parallel do
  return
  end subroutine ncoord

  subroutine get_dC6_dCNij(maxc ,max_elem, c6ab, mxci, mxcj,  &
    cni, cnj, izi, izj, c6check, dc6i, dc6j)
    implicit none
    integer, intent (in) :: maxc ,max_elem, mxci, mxcj
    double precision, intent (in) :: c6ab(max_elem,max_elem,maxc,maxc,3), cni, cnj
    integer :: izi, izj, a, b
    double precision :: dc6i, dc6j, c6check, term
    double precision :: zaehler, nenner, dzaehler_i, dnenner_i, dzaehler_j, dnenner_j
    double precision :: expterm, cn_refi, cn_refj, c6ref, r
    double precision :: c6mem, r_save
    c6mem =  -1.d99
    r_save = 9999.d0
    zaehler = 0.0d0
    nenner = 0.0d0
    dzaehler_i = 0.d0
    dnenner_i = 0.d0
    dzaehler_j = 0.d0
    dnenner_j = 0.d0
    do a = 1,mxci
      do b = 1,mxcj
        c6ref = c6ab(izi, izj, a, b, 1)
        if (c6ref > 0.d0) then
          cn_refi = c6ab(izi, izj, a, b, 2)
          cn_refj = c6ab(izi, izj, a, b, 3)
          r = (cn_refi - cni)*(cn_refi - cni) + (cn_refj - cnj)*(cn_refj - cnj)
          if (r < r_save) then
            r_save = r
            c6mem = c6ref
          end if
          expterm = exp(-4.d0*r)
          zaehler = zaehler + c6ref*expterm
          nenner = nenner + expterm
          expterm = -4.d0*expterm*2.d0
          term = expterm*(cni - cn_refi)
          dzaehler_i = dzaehler_i + c6ref*term
          dnenner_i  = dnenner_i + term
          term = expterm*(cnj - cn_refj)
          dzaehler_j = dzaehler_j + c6ref*term
          dnenner_j  = dnenner_j +      term
        end if
      end do
    end do

    if (nenner > 1.0d-99) then
      c6check = zaehler/nenner
      dc6i = ((dzaehler_i*nenner) - (dnenner_i*zaehler))/(nenner*nenner)
      dc6j = ((dzaehler_j*nenner) - (dnenner_j*zaehler))/(nenner*nenner)
    else
      c6check = c6mem
      dc6i = 0.0d0
      dc6j = 0.0d0
    end if
end subroutine get_dC6_dCNij

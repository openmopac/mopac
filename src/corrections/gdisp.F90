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
!  D3 data for the current geometry.
!
!  The pair list.  The D3 terms use only pairs closer than a cutoff: the
!  coordination numbers cn_cut_ang, the C6/C8 pair terms disp_cut_ang (both
!  15 A; the first is part of the definition of the model, the second is a
!  numerical cutoff, so they are kept apart).  d3_pairs lists once the pairs
!  (i, j < i) closer than the larger of the two (+ a margin), found on the atom
!  grid, with their distance, vector and image from distance_v(coord, j, i), so
!  the image search is done once per pair for all the D3 terms:
!     row i: pairs d3_pptr(i)+1 .. d3_pptr(i+1), partner d3_pj(p), distance
!            d3_r(p), vector d3_v(:,p), image of atom i (column of dxyz) d3_kc(p);
!     column k (the pairs (i > k, k), in increasing i): d3_tl(q), row d3_ti(q),
!            q = d3_tptr(k)+1 .. d3_tptr(k+1).
!  d3_pairs_free releases it (edisp and gdisp do so when they are done, so it
!  does not stay allocated through the SCF).
!
!  The coordination numbers and the dispersion energy of the last geometry:
!  the gradient step calls edisp and gdisp at the geometry the energy step has
!  just used.  d3_cn and d3_e_lookup give back the stored values when
!  everything they depend on is bitwise the same: the coordinates and
!  translation vectors (in bohr, as edisp and gdisp see them), the image ranges,
!  the atom types, the covalent radii and the damping parameters.
!
  implicit none
  private
  public :: d3_cn, d3_e_lookup, d3_e_store, d3_pairs, d3_pairs_free
  double precision, parameter, public :: cn_cut_ang = 15.d0, disp_cut_ang = 15.d0
  integer, public :: d3_np = 0
  integer, allocatable, public :: d3_pptr(:), d3_pj(:), d3_kc(:), d3_tptr(:), d3_tl(:), d3_ti(:)
  double precision, allocatable, public :: d3_r(:), d3_v(:,:)
  integer :: n_c = -1, img_c(4) = 0
  logical :: e_ok = .false., pl_ok = .false.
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
!
!  The coordination numbers at this geometry.  Call this first: the other
!  routines here assume it has been called at this geometry.
!
    use common_arrays_C, only : coord, tvec
    use molkst_C, only : id, l1u, l2u, l3u
    integer, intent (in) :: n, nat(*)
    double precision, intent (in) :: rcov(94)
    double precision, intent (out) :: cn(*)
    if (same_geo(n, nat, rcov)) then
      cn(1:n) = cn_c(1:n)
      return
    end if
    call d3_pairs_free ()
    call times_mark ("   D3: cn start")
    call d3_pairs (n)
    call times_mark ("   D3: pair list")
    call ncoord (n, rcov, nat, cn)
    call times_mark ("   D3: ncoord")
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

  subroutine d3_pairs (n)
    use common_arrays_C, only : coord
    use molkst_C, only : l1u, l2u, l3u
    use funcon_C, only : a0
    use atom_grid_C, only : grid_init, grid_near_ts, grid_free
    integer, intent (in) :: n
    integer :: i, j, k, p, nc, cell(3)
    integer, allocatable :: cand(:), mk(:), tcur(:)
    double precision :: rl, r, v(3)
    if (pl_ok) return
    rl = Max(cn_cut_ang, disp_cut_ang)/a0*(1.d0 + 1.d-9) + 1.d-6
    call grid_init (rl, l1u, l2u, l3u)
    allocate (d3_pptr(n + 1))
    d3_pptr(1) = 0
!$omp parallel private(i, j, k, p, nc, cand, mk, r, v, cell)
    allocate (cand(n), mk(n))
    mk = 0
!$omp do schedule(dynamic, 64)
    do i = 1, n
      call grid_near_ts (i, 1, i - 1, cand, nc, mk)
      d3_pptr(i + 1) = nc
    end do
!$omp end do
    mk = 0
!$omp single
    do i = 1, n
      d3_pptr(i + 1) = d3_pptr(i) + d3_pptr(i + 1)
    end do
    d3_np = d3_pptr(n + 1)
    allocate (d3_pj(Max(1, d3_np)), d3_r(Max(1, d3_np)), d3_v(3, Max(1, d3_np)), d3_kc(Max(1, d3_np)))
!$omp end single
!$omp do schedule(dynamic, 16)
    do i = 1, n
      call grid_near_ts (i, 1, i - 1, cand, nc, mk)
      do k = 1, nc
        p = d3_pptr(i) + k
        j = cand(k)
        d3_pj(p) = j
        call distance_v(coord, j, i, r, v, cell)
        d3_r(p) = r
        d3_v(:,p) = v
        d3_kc(p) = (l3u - cell(3)) + (2*l3u + 1)*(l2u - cell(2) + (2*l2u + 1)*(l1u - cell(1))) + 1
      end do
    end do
!$omp end do
    deallocate (cand, mk)
!$omp end parallel
    call grid_free ()
    call times_mark ("   D3: pair search")
    allocate (d3_tptr(n + 1), d3_tl(Max(1, d3_np)), d3_ti(Max(1, d3_np)), tcur(n))
    d3_tptr = 0
    do p = 1, d3_np
      d3_tptr(d3_pj(p) + 1) = d3_tptr(d3_pj(p) + 1) + 1
    end do
    do k = 1, n
      d3_tptr(k + 1) = d3_tptr(k + 1) + d3_tptr(k)
    end do
    tcur = d3_tptr(1:n)
    do i = 2, n
      do p = d3_pptr(i) + 1, d3_pptr(i + 1)
        k = d3_pj(p)
        tcur(k) = tcur(k) + 1
        d3_tl(tcur(k)) = p
        d3_ti(tcur(k)) = i
      end do
    end do
    deallocate (tcur)
    pl_ok = .true.
  end subroutine d3_pairs

  subroutine d3_pairs_free ()
    if (allocated(d3_pptr)) deallocate (d3_pptr, d3_pj, d3_r, d3_v, d3_kc, d3_tptr, d3_tl, d3_ti)
    d3_np = 0
    pl_ok = .false.
  end subroutine d3_pairs_free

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
  use common_arrays_C, only: nat
  use molkst_C, only : numat, l123
  use funcon_C, only : a0
  use d3_cache_C, only : d3_cn, d3_pairs, d3_pairs_free, d3_pptr, d3_pj, d3_r, d3_v, d3_kc, &
    d3_tptr, d3_tl, d3_np, cn_cut_ang, disp_cut_ang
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
  integer :: i, j, k, p, q, i_cell, j_cell
  double precision :: R0, r2, damp6, damp8, c6, tmp1, tmp2, r, dc6_rest, rij(3), dc6iji, dc6ijj, r6, r7, t6, t8, &
  rcovij, expterm, dcn, x1, r42, r8, r9, rowsum, rthr2, rcn
  double precision, allocatable :: drij(:), dc6i(:), colb(:)
  double precision, external :: distance
!
! In this subroutine, array "coord" is in atomic units, not Angstroms.
!
!  The C6/C8 pair terms use the pairs with r**2 <= rthr2 (disp_cut_ang, the
!  cutoff edisp uses), so this is the gradient of edisp's energy.  The
!  coordination numbers use the pairs with r < rcn (cn_cut_ang), and so does
!  their derivative here.  The pairs come from the pair list (d3_cache_C), in
!  the order of the loops over all pairs, and every sum is formed in that
!  order whatever the number of threads.
!
  rthr2 = (disp_cut_ang/a0)**2
  rcn = cn_cut_ang/a0
  call d3_cn(numat, rcov, nat, cn)
  call d3_pairs(numat)
  allocate (dc6i(numat), drij(Max(1, d3_np)), colb(Max(1, d3_np)))
!
!  Loop 1: dE/dr for each pair (drij), and the sums dc6i.  Atom i's own row
!  terms come first, then the terms of the rows i > k (colb), in increasing i.
!
!$omp parallel do schedule(dynamic, 16) private(i, p, j, r, r2, r0, r42, c6, dc6iji, dc6ijj, &
!$omp   r6, r7, r8, r9, t6, damp6, t8, damp8, tmp1, tmp2, dc6_rest, rowsum)
  do i = 1, numat
    rowsum = 0.d0
    do p = d3_pptr(i) + 1, d3_pptr(i + 1)
      j = d3_pj(p)
      drij(p) = 0.d0
      colb(p) = 0.d0
      r = d3_r(p)
      if (r < 0.1d0) cycle
      r2 = r**2
      if (r2 > rthr2) cycle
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
      drij(p) = drij(p) - tmp1 - 4.d0*tmp2
      drij(p) = drij(p)  + tmp1*alp6*t6*damp6 +3.d0*tmp2*alp8*t8*damp8
      dc6_rest = s6/r6*damp6 +3.d0*s8*r42/r8*damp8
!
!     saving all f_dmp/r6*dC6(ij)/dCN(i) for each atom for later
!
      rowsum = rowsum + dc6_rest*dc6iji
      colb(p) = dc6_rest*dc6ijj
    end do
    dc6i(i) = rowsum
  end do
!$omp end parallel do
!$omp parallel do schedule(dynamic, 64) private(k, q)
  do k = 1, numat
    do q = d3_tptr(k) + 1, d3_tptr(k + 1)
      dc6i(k) = dc6i(k) + colb(d3_tl(q))
    end do
  end do
!$omp end parallel do
  deallocate (colb)
!
! After calculating all derivatives dE/dr_ij w.r.t. distances,
! the grad w.r.t. the coordinates is calculated dE/dr_ij * dr_ij/dxyz_i
!
!  Loop 2.  Each pair (i, j < i) gives g = x1*rij/r, added to atom i's block
!  (image d3_kc) and subtracted from atom j's central block.  distance_v(j,i)
!  moved atom j by the image to bring it near atom i; equivalently, atom i is in
!  the opposite image (column d3_kc) of atom j, which stays in the central cell.
!  Putting the two atoms in different images is what gives the derivative with
!  respect to the translation vectors.  Atom k's blocks get first the terms of
!  its own row (pass 1, rows in parallel) and then those of the rows i > k, in
!  increasing i (pass 2, atoms in parallel), as in the loop over all pairs.
!  g overwrites the pair's vector in d3_v (the list is released at the end);
!  d3_kc(p) = 0 marks a pair that adds nothing.
!
!$omp parallel do schedule(dynamic, 16) private(i, p, j, r, r2, rij, rcovij, expterm, dcn, x1, i_cell)
  do i = 1, numat
    do p = d3_pptr(i) + 1, d3_pptr(i + 1)
      j = d3_pj(p)
      r = d3_r(p)
      if (r < 0.1d0) then
        d3_kc(p) = 0
        cycle
      end if
      rij = d3_v(:,p)
      r2 = sum(rij*rij)
      r = dsqrt(r2)
      if (d3_r(p) < rcn) then
        rcovij = rcov(nat(i)) + rcov(nat(j))
        expterm = exp( - k1*(rcovij/r - 1.d0))
        dcn =  - k1*rcovij*expterm/(r*r*(expterm + 1.d0)*(expterm + 1.d0))
      else
        dcn = 0.d0
      end if
      x1 = drij(p) + dcn*(dc6i(i) + dc6i(j))
      d3_v(:,p) = x1*rij/r
      i_cell = l123*(i - 1) + d3_kc(p)
      dxyz_temp(:,i_cell) = dxyz_temp(:,i_cell) + d3_v(:,p)
    end do
  end do
!$omp end parallel do
!$omp parallel do schedule(dynamic, 64) private(k, q, p, j_cell)
  do k = 1, numat
    j_cell = l123*(k - 1) + (l123 + 1)/2
    do q = d3_tptr(k) + 1, d3_tptr(k + 1)
      p = d3_tl(q)
      if (d3_kc(p) == 0) cycle
      dxyz_temp(:,j_cell) = dxyz_temp(:,j_cell) - d3_v(:,p)
    end do
  end do
!$omp end parallel do
  deallocate (drij, dc6i)
  call d3_pairs_free ()
!
!  Leave Vab, cell_ijk and temp_1..3 as the loop over all pairs left them (its last pair)
!
  if (numat > 1) r = distance(numat - 1, numat)
  end subroutine gdisp

  subroutine ncoord(natoms, rcov, nat, cn)
!
!  Coordination numbers from the pair list (d3_cache_C).  Each pair closer than
!  cn_cut_ang adds f(r) - f(rc) to both atoms, f being the D3 counting function
!  and rc the cutoff, so a term falls to zero at the cutoff and cn does not jump
!  when an atom crosses it.  (f itself never falls below 1/(1+e**16); before
!  2026-12 every pair was used, so in a periodic box every cn grew with the box.)
!  cn(i) is summed over j in increasing order, whatever the number of threads.
!
  use funcon_C, only : a0
  use d3_cache_C, only : d3_pptr, d3_pj, d3_r, d3_tptr, d3_tl, d3_np, cn_cut_ang
  implicit none
  integer nat(*), natoms, i, j, p, q
  double precision cn(*), rcov(94)
  double precision r, rco, rcn, xn
  double precision, allocatable :: term(:)
  rcn = cn_cut_ang/a0
  allocate (term(Max(1, d3_np)))
!$omp parallel do schedule(dynamic, 64) private(i, j, p, r, rco)
  do i = 1, natoms
    do p = d3_pptr(i) + 1, d3_pptr(i + 1)
      term(p) = 0.d0
      r = d3_r(p)
      if (r >= rcn) cycle
      j = d3_pj(p)
! covalent distance in Bohr
      rco = rcov(nat(i)) + rcov(nat(j))
! counting function exponential has a better long - range behavior than MHGs inverse damping
      term(p) = 1.d0/(1.d0 + exp( -16.d0*(rco/r - 1.0d0))) - 1.d0/(1.d0 + exp( -16.d0*(rco/rcn - 1.0d0)))
    end do
  end do
!$omp end parallel do
!$omp parallel do schedule(dynamic, 64) private(i, p, q, xn)
  do i = 1, natoms
    xn = 0.0d0
    do p = d3_pptr(i) + 1, d3_pptr(i + 1)
      xn = xn + term(p)
    end do
    do q = d3_tptr(i) + 1, d3_tptr(i + 1)
      xn = xn + term(d3_tl(q))
    end do
    cn(i) = xn
  end do
!$omp end parallel do
  deallocate (term)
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

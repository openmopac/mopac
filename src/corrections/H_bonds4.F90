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

   module radii_C
   double precision :: covalent_radii(118)
   data covalent_radii /0.37d0, 0.32d0, 1.34d0, 0.9d0, 0.82d0, 0.77d0, &
     0.75d0, 0.73d0, 0.71d0, 0.69d0, 1.54d0, 1.3d0, 1.18d0, 1.11d0, 1.06d0, 1.02d0, 0.99d0, 0.97d0, &
     1.96d0, 1.74d0, 1.44d0, 1.36d0, 1.25d0, 1.27d0, 1.39d0, 1.25d0, 1.26d0, 1.21d0, 1.38d0, 1.31d0, &
     1.26d0, 1.22d0, 1.19d0, 1.16d0, 1.14d0, 1.1d0, 2.11d0, 1.92d0, 1.62d0, 1.48d0, 1.37d0, 1.45d0, &
     1.56d0, 1.26d0, 1.35d0, 1.31d0, 1.53d0, 1.48d0, 1.44d0, 1.41d0, 1.38d0, 1.35d0, 1.33d0, 1.3d0, &
     2.25d0, 1.98d0, 1.69d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
     0.0d0, 0.0d0, 1.6d0, 1.5d0, 1.38d0, 1.46d0, 1.59d0, 1.28d0, 1.37d0, 1.28d0, 1.44d0, 1.49d0, 0.0d0, &
     0.0d0, 1.46d0, 0.0d0, 0.0d0, 1.45d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
     0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
     0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0/
  end module radii_C
  module hb4_coords_C
!
!  When the H4 hydrogen-bond corrections are run on several threads, each thread
!  works on its own copy of the coordinates (it moves atoms for the finite-
!  difference gradient).  hb_xyz points to that copy; when it is not associated,
!  H_bonds4 and cvalence_contribution use coord and distance as before.
!
  implicit none
  double precision, pointer :: hb_xyz(:,:) => null()
!$omp threadprivate(hb_xyz)
  end module hb4_coords_C
  module hb_images_C
!
!  hb_acc_cell(:, n): the cell image of the acceptor Y of H-bond n, X-H...Y, with the donor X
!  in the central cell (0 in a molecule).  In a solid, Y can be within the H-bond cutoff of
!  X-H in more than one image (when the cutoff is more than half the cell); each image is an
!  H-bond of its own, as it would be in a supercell.  Set by find_H__Y_bonds.
!
  integer, allocatable :: hb_acc_cell(:,:)
  end module hb_images_C
  module hb4_neighbours_C
!
!  Neighbour lists for the hydrogen-bond corrections, built in O(numat) time with a cell list.
!
!  nb_start, nb_list: for H_bonds4.  cvalence_contribution(a, b) is exactly zero unless
!  distance(a, b) < 1.6*(r(a) + r(b)), r = covalent radius.  nb_list(nb_start(a):nb_start(a+1)-1)
!  holds, in ascending order, every atom b (images included in solids) within that distance of
!  atom a, plus hb_margin Angstroms for the finite-difference moves of the gradient (delta = 1.d-5).
!  H_bonds4 sums over these atoms instead of over all atoms: the terms it skips are exactly zero
!  and the others are added in the same order, so the results are unchanged.  Built by
!  hb4_neighbour_list, from coord, once per geometry, before the H-bonds are evaluated.
!
!  xh_start, xh_list: for find_XH_bonds and find_H__Y_bonds, the hydrogen atoms within 1.4 Angstroms
!  (the largest O-H/N-H bond criterion used there) plus hb_margin of each O, N and S atom.
!
  implicit none
  integer, allocatable :: nb_start(:), nb_list(:), xh_start(:), xh_list(:)
  double precision, parameter :: hb_margin = 0.1d0
!
!  h4_rah: for the H4 methods (PM6-D3H4, PM6-D3H4X, PM6-ORG), the largest X-H distance of an
!  X-H...Y hydrogen bond.  The bond switch in H_bonds4 takes an H-bond off smoothly between an
!  X-H distance of 1.15 Angstroms and h4_rah (see there), so nothing changes abruptly when a
!  hydrogen crosses either distance.
!
  double precision, parameter :: h4_rah = 1.4d0
  contains
  subroutine nbr_list_build(rfix, maska, maskb, nbs, nbl)
!
!  For each atom a with maska(a), the atoms b with maskb(b) that are within a cutoff of a, in
!  ascending order, in nbl(nbs(a):nbs(a+1)-1).  The cutoff is rfix + hb_margin if rfix > 0, else
!  1.6*(r(a) + r(b)) + hb_margin.  Distances are to the atoms and their images, with the same
!  image range as "distance" (none for a molecule), so the list holds every b for which
!  distance(a, b) is less than the cutoff, and maybe some more.
!
  use common_arrays_C, only: coord, nat, tvec
  use molkst_C, only : numat, id, l1u, l2u, l3u
  use radii_C, only : covalent_radii
  implicit none
  double precision, intent(in) :: rfix
  logical, intent(in) :: maska(numat), maskb(numat)
  integer, allocatable, intent(inout) :: nbs(:), nbl(:)
  integer :: a, b, i, p, np, pass, ik, jk, kl, l1, l2, l3, nbin(3), ib(3), &
    ix, iy, iz, ibin, nnb, first, nbins
  integer, allocatable :: patom(:), pbin(:), bin_start(:), bin_pts(:), mark(:), tmp(:)
  double precision :: rmax, rcut, e, lo(3), hi(3), width(3), edge(3), x(3), d2, c, ra, nb_d(3)
  double precision, allocatable :: pxyz(:,:)
!
!  Largest possible cutoff
!
  if (rfix > 0.d0) then
    rcut = rfix + hb_margin
  else
    rmax = 0.d0
    do a = 1, numat
      rmax = max(rmax, covalent_radii(nat(a)))
    end do
    rcut = 3.2d0*rmax + hb_margin
  end if
  do i = 1, 3
    lo(i) = minval(coord(i,1:numat)) - rcut
    hi(i) = maxval(coord(i,1:numat)) + rcut
  end do
  if (id == 0) then
    l1 = 0
    l2 = 0
    l3 = 0
  else
    l1 = l1u
    l2 = l2u
    l3 = l3u
  end if
!
!  Points: the atoms b and their images inside the box (counted, then stored)
!
  np = 0
  do pass = 1, 2
    if (pass == 2) allocate (pxyz(3, np), patom(np))
    np = 0
    do ik = -l1, l1
      do jk = -l2, l2
        do kl = -l3, l3
          do b = 1, numat
            if (.not. maskb(b)) cycle
            x(:) = coord(:, b) + tvec(:, 1)*ik + tvec(:, 2)*jk + tvec(:, 3)*kl
            if (any(x < lo) .or. any(x > hi)) cycle
            np = np + 1
            if (pass == 2) then
              pxyz(:, np) = x
              patom(np) = b
            end if
          end do
        end do
      end do
    end do
  end do
!
!  Bins at least rcut wide, at most about 2*np + 1000 of them
!
  width = hi - lo
  e = rcut
  do
    nb_d = max(1.d0, aint(width/e))
    if (nb_d(1)*nb_d(2)*nb_d(3) <= dble(2*np + 1000)) exit
    e = e*1.25d0
  end do
  nbin = nint(nb_d)
  edge = width/nbin
  nbins = nbin(1)*nbin(2)*nbin(3)
  allocate (pbin(np), bin_start(nbins + 1), bin_pts(np), mark(numat))
  bin_start = 0
  do p = 1, np
    ib = min(nbin - 1, max(0, int((pxyz(:, p) - lo)/edge)))
    pbin(p) = ib(1) + nbin(1)*(ib(2) + nbin(2)*ib(3)) + 1
    bin_start(pbin(p) + 1) = bin_start(pbin(p) + 1) + 1
  end do
  bin_start(1) = 1
  do ibin = 1, nbins
    bin_start(ibin + 1) = bin_start(ibin + 1) + bin_start(ibin)
  end do
  allocate (tmp(nbins))
  tmp = bin_start(1:nbins)
  do p = 1, np
    bin_pts(tmp(pbin(p))) = p
    tmp(pbin(p)) = tmp(pbin(p)) + 1
  end do
  deallocate (pbin, tmp)
!
!  Neighbours of each atom: points in its bin and the adjacent bins
!
  if (allocated(nbs)) deallocate (nbs)
  if (allocated(nbl)) deallocate (nbl)
  allocate (nbs(numat + 1), nbl(16*numat + 64))
  mark = 0
  nnb = 0
  c = rcut
  do a = 1, numat
    nbs(a) = nnb + 1
    if (.not. maska(a)) cycle
    first = nnb + 1
    ra = covalent_radii(nat(a))
    ib = min(nbin - 1, max(0, int((coord(:, a) - lo)/edge)))
    do iz = max(0, ib(3) - 1), min(nbin(3) - 1, ib(3) + 1)
      do iy = max(0, ib(2) - 1), min(nbin(2) - 1, ib(2) + 1)
        do ix = max(0, ib(1) - 1), min(nbin(1) - 1, ib(1) + 1)
          ibin = ix + nbin(1)*(iy + nbin(2)*iz) + 1
          do i = bin_start(ibin), bin_start(ibin + 1) - 1
            p = bin_pts(i)
            b = patom(p)
            if (mark(b) == a) cycle
            if (rfix <= 0.d0) c = 1.6d0*(ra + covalent_radii(nat(b))) + hb_margin
            d2 = (pxyz(1, p) - coord(1, a))**2 + (pxyz(2, p) - coord(2, a))**2 + (pxyz(3, p) - coord(3, a))**2
            if (d2 >= c*c) cycle
            mark(b) = a
            if (nnb == size(nbl)) then
              allocate (tmp(2*size(nbl)))
              tmp(1:nnb) = nbl(1:nnb)
              call move_alloc(tmp, nbl)
            end if
            nnb = nnb + 1
            nbl(nnb) = b
          end do
        end do
      end do
    end do
!
!  Ascending order (insertion sort; the lists are short)
!
    do i = first + 1, nnb
      b = nbl(i)
      p = i - 1
      do while (p >= first)
        if (nbl(p) <= b) exit
        nbl(p + 1) = nbl(p)
        p = p - 1
      end do
      nbl(p + 1) = b
    end do
  end do
  nbs(numat + 1) = nnb + 1
  deallocate (pxyz, patom, bin_start, bin_pts, mark)
  end subroutine nbr_list_build
  end module hb4_neighbours_C
  subroutine hb4_neighbour_list
!
!  The neighbour list for H_bonds4 (see hb4_neighbours_C), for the current geometry
!
  use molkst_C, only : numat
  use hb4_neighbours_C, only : nb_start, nb_list, nbr_list_build
  implicit none
  logical :: every(numat)
  every = .true.
  call nbr_list_build(0.d0, every, every, nb_start, nb_list)
  end subroutine hb4_neighbour_list
  double precision function hb_dist(a, b)
!
!  distance(a, b), or its thread-safe form on the thread's coordinates hb_xyz
!
  use hb4_coords_C, only : hb_xyz
  implicit none
  integer, intent(in) :: a, b
  integer :: cell(3)
  double precision :: v(3)
  double precision, external :: distance
  if (associated(hb_xyz)) then
    call distance_v(hb_xyz, a, b, hb_dist, v, cell)
  else
    hb_dist = distance(a, b)
  end if
  end function hb_dist

  double precision function H_bonds4(H_i, i, j, cell_y, d_list, nd_list, d_cell)
!
! Rezac J., Hobza P., "Advanced Corrections of Hydrogen Bonding and
! Dispersion for Semiempirical Quantum Mechanical Methods", J. Chem.
! Theory and Comp 8, 141-151 (2012).
!
!  j is the donor X of X-H_i...i, and the acceptor i is in image cell_y.  On exit,
!  d_list(1:nd_list) holds the atoms the energy depends on, and d_cell(:, 1:nd_list) the cell
!  image of each (see hb_image): X is in the central cell, H_i is the image nearest X, and the neighbours that the valence
!  sums use are the images nearest the atom they are summed around.  The distances and the
!  angle of X-H_i...i are taken from those positions.
!
  use common_arrays_C, only: coord, nat
  use hb4_coords_C, only : hb_xyz
  use hb4_neighbours_C, only : nb_start, nb_list, h4_rah
  use molkst_C, only : numat, N_Hbonds, numcal, method_PM6_D3H4, method_PM7, method_PM8, &
    method_pm6_d3h4x, method_pm6_org
  implicit none
  integer, intent (in) :: H_i, i, j, cell_y(3)
  integer, intent (out) :: d_list(20), nd_list, d_cell(3,20)
!
!  Local variables
!
  integer :: d_i, a_i, k, kk, o1, o2, cc, icalcn = -1, cell_i(3), cell_h(3), cell_d(3), cell_a(3), &
    cell_o1(3), cell_cc(3), cell_o2(3), k_own, cell_own(3), cell_k(3)
  double precision :: x_i(3), x_j(3), x_h(3), x_k(3), r_own, r
  double precision :: rda, rih, rjh, angle, rdh, rah, e_radial, a, x, e_angular, &
    e_para, e_bond_switch, e_scale_w, e_scale_chd, e_scale_cha, rdhs, ravgs, &
    hydrogens, others, slope, v, fv, fv2, f_o1, f_o2, f_cc, cdist, &
    cv_o1, odist, cv_cc, cv_o2, e_corr_sum, e_corr, sum
  double precision :: M_PI = 3.141592653589793d0, &
    para_oh_o = 2.32d0, para_oh_n = 3.10d0, para_nh_o = 1.07d0, para_nh_n = 2.01d0, &
    multiplier_wh_o = 0.42d0, multiplier_nh4 = 3.61d0, multiplier_coo = 1.41d0
  double precision, external :: hb_dist, cvalence_contribution, hb_r, hb_angle
  save :: icalcn
    cv_cc = 0.d0
    if (icalcn /= numcal) then
!
!   Variables that change depending on the method
!
      if (method_PM6_D3H4 .or. method_pm6_d3h4x .or. method_pm6_org) then
        icalcn = numcal
        para_oh_o = 2.32d0
        para_oh_n = 3.10d0
        para_nh_o = 1.07d0
        para_nh_n = 2.01d0
        multiplier_wh_o = 0.42d0
        multiplier_nh4 = 3.61d0
        multiplier_coo = 1.41d0
      else if (method_PM7 .or. method_PM8) then
        para_oh_o = 2.32d0
        para_oh_n = 3.10d0
        para_nh_o = 1.07d0
        para_nh_n = 2.01d0
        multiplier_wh_o = 0.42d0
        multiplier_nh4 = 3.61d0
        multiplier_coo = 1.41d0
      else
        para_oh_o = 2.32d0
        para_oh_n = 3.10d0
        para_nh_o = 1.07d0
        para_nh_n = 2.01d0
        multiplier_wh_o = 0.42d0
        multiplier_nh4 = 3.61d0
        multiplier_coo = 1.41d0
      end if
    end if
!
!  The sums over atoms k below run over the neighbours of the central atom only (see
!  hb4_neighbours_C); the list is built by the caller, from the current geometry.
!
    if (.not. allocated(nb_start)) call hb4_neighbour_list
    if (size(nb_start) /= numat + 1) call hb4_neighbour_list
!
!  X (atom j) in the central cell, H in the image nearest X, the acceptor in image cell_y
!
    cell_i = cell_y
    if (associated(hb_xyz)) then
      x_j = hb_xyz(:, j)
      call hb_image(hb_xyz, H_i, x_j, cell_h, x_h)
      call hb_pos(hb_xyz, i, cell_i, x_i)
    else
      x_j = coord(:, j)
      call hb_image(coord, H_i, x_j, cell_h, x_h)
      call hb_pos(coord, i, cell_i, x_i)
    end if
    d_list(1) = i
    d_list(2) = j
    d_list(3) = H_i
    d_cell(:,1) = cell_i
    d_cell(:,2) = 0
    d_cell(:,3) = cell_h
    nd_list = 3
!
! Iterate over donor/acceptor pairs
!
    e_corr_sum = 0.d0
    if (.not. associated(hb_xyz)) N_Hbonds = 0
! Calculate donor-acceptor distance
!
    rda = hb_r(x_i, x_j)
!
! Iterate over hydrogens
!

!
! Distances to hydrogen
!
    rih = hb_r(x_i, x_h)
    rjh = hb_r(x_j, x_h)
    angle = hb_angle(x_i, x_h, x_j)
    angle = M_PI - angle
    if (angle >= M_PI/2.d0) then
      continue
    end if
!
! Here, we have filtered out everything but correct H-bonds
! Determine donor and acceptor - donor is the closer one
!
    if (rih < rjh) then
      d_i = i
      a_i = j
      cell_d = cell_i
      cell_a = 0
      rdh = rih
      rah = rjh
    else
      d_i = j
      a_i = i
      cell_d = 0
      cell_a = cell_i
      rdh = rjh
      rah = rih
    end if
!
! Radial term
!
    e_radial = -0.00303407407407313510d0*rda**7 &
                +0.07357629629627092382d0*rda**6 &
                -0.70087111111082800452d0*rda**5 &
                +3.25309629629461749545d0*rda**4 &
                -7.20687407406838786983d0*rda**3 &
                +5.31754666665572184314d0*rda**2 &
                +3.40736000001102778967d0*rda  &
                -4.68512000000450434811d0
!
!  The e_radial function has a minimum at rda = 5.5 Angstroms:
!  rda  e_radial   rda    e_radial
!  4.50 -0.143     6.75   -1.531
!  4.75 -0.056     7.00   -3.601
!  5.00 -0.013     7.25   -7.527
!  5.25 -0.001     7.50  -14.418
!  5.50  0.000     7.75  -25.819
!  5.75 -0.001     8.00  -43.815
!  6.00 -0.026     8.25  -71.155
!  6.25 -0.152     8.50 -111.391
!  6.50 -0.550     8.75 -169.028
!
! This is set in "cutoff" in find_H__Y_bonds
!
! Angular term
!
    a = angle/(M_PI/2.d0)
    x = -20.d0*a**7 + 70.d0*a**6 - 84.d0*a**5 + 35.d0*a**4
    e_angular = 1.d0 - x*x
!
! Energy coefficient
!
    e_para = 0.d0
    if (nat(d_i) == 8 .and. nat(a_i) == 8) e_para = para_oh_o
    if (nat(d_i) == 8 .and. nat(a_i) == 7) e_para = para_oh_n
    if (nat(d_i) == 7 .and. nat(a_i) == 8) e_para = para_nh_o
    if (nat(d_i) == 7 .and. nat(a_i) == 7) e_para = para_nh_n
!
! Bond switching
!
!  The switch is 1 up to an X-H distance rdh of 1.15 Angstroms, and falls smoothly to 0 at
!  rdh = r_own: the distance from the hydrogen to the nearest other atom that could own it
!  (the acceptor, or any other N, O or S atom), but at most h4_rah, the largest X-H distance
!  the H-bond search accepts.  With the acceptor as the nearest such atom and within h4_rah, this
!  is the switch of Rezac and Hobza for a proton moving from donor to acceptor.  The other two
!  limits make the energy continuous everywhere: an H-bond whose hydrogen has moved nearer to a
!  third atom, or as far as h4_rah from its donor, is zero, as it is once the search drops it.
!  (Before, the search stopped at an X-H distance of 1.15 Angstroms, where the switch starts,
!  so an H-bond dropped out whole there: a step in the energy that the gradient does not see.)
!
    if (rdh > 1.15d0) then
      r_own = min(rah, h4_rah)
      k_own = 0
      do kk = nb_start(H_i), nb_start(H_i + 1) - 1
        k = nb_list(kk)
        if (k == d_i .or. k == a_i) cycle
        if (nat(k) /= 7 .and. nat(k) /= 8 .and. nat(k) /= 16) cycle
        if (associated(hb_xyz)) then
          call hb_image(hb_xyz, k, x_h, cell_k, x_k)
        else
          call hb_image(coord, k, x_h, cell_k, x_k)
        end if
        r = hb_r(x_h, x_k)
        if (r < r_own) then
          r_own = r
          k_own = k
          cell_own = cell_k
        end if
      end do
      if (r_own <= rdh) then
        e_bond_switch = 0.d0
      else
        rdhs = rdh - 1.15d0
        ravgs = 0.5d0*rdh + 0.5d0*r_own - 1.15d0
        x = rdhs/ravgs
        e_bond_switch = 1.d0 - (-20.d0*x**7 + 70.d0*x**6 -84.d0*x**5 + 35.d0*x**4)
!
!  The energy then depends on the position of that third atom too
!
        if (k_own /= 0) then
          do kk = 1, nd_list
            if (d_list(kk) == k_own) exit
          end do
          if (kk > nd_list .and. nd_list < size(d_list)) then
            nd_list = nd_list + 1
            d_list(nd_list) = k_own
            d_cell(:,nd_list) = cell_own
          end if
        end if
      end if
    else
!
! No switching, no gradient
!
      e_bond_switch = 1.d0
    end if
!
! Water scaling
!
    e_scale_w = 1.d0
    if (nat(d_i) == 8 .and. nat(a_i) == 8) then
      hydrogens = 0.d0
      others = 0.d0
      do kk = nb_start(d_i), nb_start(d_i + 1) - 1
        k = nb_list(kk)
        if (nat(k) == 1) then
          hydrogens = hydrogens + cvalence_contribution(d_i, cell_d, k, d_list, nd_list, d_cell)
        else
          others = others + cvalence_contribution(d_i, cell_d, k, d_list, nd_list, d_cell)
        end if
      end do
!
! If it is water
!
      if (hydrogens >= 1.d0) then
        slope = multiplier_wh_o -1.d0
        v = hydrogens
        fv = 0.d0
        if (v > 1.d0 .and. v <= 2.d0) then
          fv = v - 1.d0
        end if
        if (v > 2.d0 .and. v < 3.d0) then
          fv = 3.d0 -v
        end if
        fv2 = max(1.d0 - others, 0.d0)
        e_scale_w = 1.d0 + slope*fv*fv2
      end if
    end if
!
! Charged groups
!
    e_scale_chd = 1.d0
    e_scale_cha = 1.d0
!
! Scaled groups: NR4+
!
    if (nat(d_i) == 7) then
      slope = multiplier_nh4 - 1.d0
      v = 0.d0
      do kk = nb_start(d_i), nb_start(d_i + 1) - 1
        k = nb_list(kk)
        v = v + cvalence_contribution(d_i, cell_d, k, d_list, nd_list, d_cell)
      end do
      if (v > 3.d0) then
        v = v - 3.d0
      else
        v = 0.d0
      end if
      e_scale_chd = 1.d0 + slope*v
    end if
!
! Scaled groups: COO-
!
    f_o1 = 0.d0
    f_o2 = 0.d0
    f_cc = 0.d0
    o1 = a_i
    cell_o1 = cell_a
    o2 = -1
    cc = -1
    if (nat(a_i) == 8) then
      slope = multiplier_coo - 1.d0
!
! Search for closest C atom
!
      cdist = 9.9d9
      cv_o1 = 0.d0
      do kk = nb_start(o1), nb_start(o1 + 1) - 1
        k = nb_list(kk)
        v = cvalence_contribution(o1, cell_o1, k, d_list, nd_list, d_cell)
        cv_o1 = cv_o1 + v! Sum O1 valence
        sum = hb_dist(o1, k)
        if (v > 0.d0 .and. nat(k) == 6 .and. sum < cdist) then
          cdist =  sum
          cc = k
        end if
      end do
!
! If C found, look for the second O
!
      if (cc /= -1) then
        call hb_rel_cell(o1, cell_o1, cc, cell_cc)
        odist = 9.9d9
        cv_cc = 0.d0
        do kk = nb_start(cc), nb_start(cc + 1) - 1
          k = nb_list(kk)
          v = cvalence_contribution(cc, cell_cc, k, d_list, nd_list, d_cell)
          cv_cc = cv_cc + v
          sum = hb_dist(cc, k)
          if ((v > 0.d0) .and. (k /= o1) .and. (nat(k) == 8) .and. (sum < odist)) then
            odist =  sum
            o2 = k
          end if
        end do
      end if
!
! O1-C-O2 triad:
!
      if (o2 /= -1) then
!
! Get O2 valence
!
        cv_o2 = 0.d0
        call hb_rel_cell(cc, cell_cc, o2, cell_o2)
        do kk = nb_start(o2), nb_start(o2 + 1) - 1
          k = nb_list(kk)
          cv_o2 = cv_o2 +cvalence_contribution(o2, cell_o2, k, d_list, nd_list, d_cell)
        end do
        f_o1 = max(1.d0 - abs(1.d0 - cv_o1), 0.d0)
        f_o2 = max(1.d0 - abs(1.d0 - cv_o2), 0.d0)
        f_cc = max(1.d0 - abs(3.d0 - cv_cc), 0.d0)
        e_scale_cha = 1.d0 + slope*f_o1*f_o2*f_cc
      end if
    end if
!
! Final energy
!
    e_corr = e_para*e_radial*e_angular*e_bond_switch*e_scale_w*e_scale_chd*e_scale_cha
    if (e_corr < -1.d0) then
      if (.not. associated(hb_xyz)) N_Hbonds = N_Hbonds + 1
    end if
    e_corr_sum = e_corr_sum  + e_corr
    H_bonds4 = e_corr_sum
  end function H_bonds4




  function energy_corr_hh_rep(l_grad, dxyz)
    use common_arrays_C, only: nat, coord
    use atom_grid_C, only : grid_init, grid_near_ts, grid_free
    use molkst_C, only : numat, keywrd, e_hh, l123, l1u, l2u, l3u
    use chanel_C, only : iw
    use elemts_C, only: elemnt
    implicit none
    logical, intent (in) :: l_grad
    double precision, intent (inout) :: dxyz(3, numat*l123)
    double precision, allocatable :: grad_hh(:,:)   ! on the heap: 3*numat*l123 can exceed a 1 MB stack (Windows)
    double precision :: r, d_rad, v(3), energy_corr_hh_rep
    integer :: i, j, ih, nh, iii, jjj, i_cell, j_cell, kkkk, cell(3), m
    double precision, external :: distance, poly
    integer :: n, nc, ilast, jlast
    integer, allocatable :: cand(:), mk(:), hlist(:)
!
!  The pairs of one H atom, kept so that they can be added in the original order
!
    type hh_row
      integer :: np = 0
      integer, allocatable :: j(:), kc(:)
      double precision, allocatable :: e(:), g(:,:)
    end type hh_row
    type(hh_row), allocatable :: row(:)
!
!  hh_cut: H-H pairs farther apart than 6 A are left out (before 2026-12 every
!  pair was used).  poly at 6 A is 2e-13 kcal/mol, and falls off as
!  exp(-1.54*r**1.73).  grid_near_ts gives the atoms within hh_cut (+ a margin)
!  in increasing order.  The search, the distance (with its image loop in a
!  solid) and poly are done for each H atom in parallel; the energy and gradient
!  are then added pair by pair in the original order, so the result does not
!  depend on the number of threads and is bitwise the same as the serial sum.
!
    double precision, parameter :: hh_cut = 6.d0
    e_hh = 0.d0
    allocate (grad_hh(3, numat*l123))
    grad_hh = 0.d0
    nh = 0
    do i = 1, numat
      if (nat(i) == 1) nh = nh + 1
    end do
    allocate (hlist(Max(nh, 1)), row(Max(nh, 1)))
    nh = 0
    ilast = 0
    jlast = 0
    do i = 1, numat
      if (nat(i) /= 1) cycle
      nh = nh + 1
      hlist(nh) = i
      if (ilast /= 0) jlast = ilast
      ilast = i
    end do
    call grid_init (hh_cut*(1.d0 + 1.d-9) + 1.d-6, l1u, l2u, l3u)
!$omp parallel private(ih, i, j, n, nc, m, r, v, cell, d_rad, cand, mk)
    allocate (cand(numat), mk(numat))
    mk = 0
!$omp do schedule(dynamic, 64)
    do ih = 1, nh
      i = hlist(ih)
      call grid_near_ts (i, 1, i - 1, cand, nc, mk)
      m = 0
      do n = 1, nc
        if (nat(cand(n)) == 1) m = m + 1
      end do
      allocate (row(ih)%j(Max(m, 1)), row(ih)%kc(Max(m, 1)), row(ih)%e(Max(m, 1)), row(ih)%g(3, Max(m, 1)))
      m = 0
      do n = 1, nc
        j = cand(n)
        if (nat(j) /= 1) cycle
!
! Calculate distance (vector and image as "distance" gives them in Vab and cell_ijk)
!
        call distance_v(coord, j, i, r, v, cell)
        if (r > hh_cut) cycle
        m = m + 1
        row(ih)%j(m) = j
        row(ih)%e(m) = poly(r, l_grad, d_rad)
        if (l_grad) then
!
! Cartesian components of the gradient
!
          row(ih)%g(:,m) = v(:)/r*d_rad
!  Atom j stays in the central cell; atom i is in image -cell of it (see gdisp)
          row(ih)%kc(m) = (l3u - cell(3)) + (2*l3u + 1)*(l2u - cell(2) + (2*l2u + 1)*(l1u - cell(1))) + 1
        end if
      end do
      row(ih)%np = m
    end do
!$omp end do
    deallocate (cand, mk)
!$omp end parallel
    call grid_free ()
    do ih = 1, nh
      i = hlist(ih)
      iii = l123*(i - 1)
      do m = 1, row(ih)%np
        e_hh = e_hh + row(ih)%e(m)
        if (l_grad) then
!
! Add pair contribution to the global gradient
!
          jjj = l123*(row(ih)%j(m) - 1)
          kkkk = row(ih)%kc(m)
          i_cell = iii + kkkk
          j_cell = jjj + (l123 + 1)/2
          grad_hh(:,i_cell) = grad_hh(:,i_cell) - row(ih)%g(:,m)
          grad_hh(:,j_cell) = grad_hh(:,j_cell) + row(ih)%g(:,m)
        end if
      end do
    end do
    deallocate (row, hlist)
!
!  Leave Vab, cell_ijk and temp_1..3 as the loop over all H-H pairs left them (its last pair)
!
    if (jlast /= 0) r = distance(jlast, ilast)
    energy_corr_hh_rep = e_hh
    if (l_grad) then
      dxyz = dxyz + grad_hh
      if (index(keywrd, " DERIV") > 0) then
        write (iw, '(/25X,a)')"HH REPULSION"
        write (iw, '(" NUMBER  ATOM  ",5X,"X",12X,"Y",12X,"Z",/)')
        write (iw, '(I6,4x,a2,F13.6,2F13.6)') (i, elemnt(nat(i)), sum(grad_hh(:,(i - 1)*l123 + 1:i*l123), dim=2), i = 1,numat)
      end if
    end if
    return

  end function energy_corr_hh_rep

  double precision function poly(r, l_grad, dpoly)
    implicit none
    double precision :: r, dpoly
    logical :: l_grad
!
!  poly is the hydrogen-hydrogen correction for two atoms separated by "r" Angstroms
!  dpoly is the gradient of the internal coordinate
!
    if (r <= 1.d0) then
      poly = 25.46293603147693d0
      dpoly = 0.d0
    else if ( r > 1.d0 .and. r < 1.5d0) then
      poly =  -2714.952351603469651d0 * r**5 &
             +17103.650110591705015d0 * r**4 &
             -42511.857982217959943d0 * r**3 &
             +52063.196799138342612d0 * r**2 &
             -31430.658335972289933d0 * r    &
              +7516.084696095140316d0
      if (l_grad) &
        dpoly = -2714.952351603469651d0*5.d0 * r**4 &
               +17103.650110591705015d0*4.d0 * r**3 &
               -42511.857982217959943d0*3.d0 * r**2 &
               +52063.196799138342612d0*2.d0 * r    &
               -31430.658335972289933d0
    else
      poly = 118.7326d0*exp(-1.53965d0*(r**1.72905d0))
      if (l_grad) &
      dpoly = -1.53965d0*1.72905d0*r**0.72905d0*118.7326d0*exp(-1.53965d0*(r**1.72905d0))
    end if
    return
  end function poly


   function cvalence_contribution(atom_a, cell_a, atom_b, d_list, nd_list, d_cell)
!
!  atom_a is in image cell_a; atom_b is taken in the image nearest atom_a.
!
    use common_arrays_C, only: nat
    use radii_C, only : covalent_radii
    implicit none
    integer, intent (in) :: atom_a, atom_b, cell_a(3)
    integer, intent (inout) :: d_list(20), nd_list, d_cell(3,20)
    integer :: i, cell_b(3)
    double precision :: r, ri, rj, r0, r1, x, cvalence_contribution
    double precision, external :: hb_dist
    ri = covalent_radii(nat(atom_a))
    rj = covalent_radii(nat(atom_b))
    r0 = ri + rj
    r1 = r0*1.6d0
    r = hb_dist(atom_a, atom_b)
    if (r == 0.d0 .or. r >= r1) then
      cvalence_contribution = 0.d0
    else if (r <= r0) then
      cvalence_contribution = 1.d0
    else
      x = (r - r0)/(r1 - r0)
      cvalence_contribution = 1.d0 - (-20.d0*x**7 + 70.d0*x**6 -84.d0*x**5 + 35.d0*x**4)
!
!  In the switching region the contribution depends on the positions of both atoms:
!  both go in the list of atoms whose gradient is wanted (atom_a can be the carboxylate
!  C or the second O, which are not otherwise in the list).
!
      call add_to_d_list(atom_a, cell_a)
      call hb_rel_cell(atom_a, cell_a, atom_b, cell_b)
      call add_to_d_list(atom_b, cell_b)
    end if
    return
    contains
    subroutine add_to_d_list(atom, cell)
      integer, intent(in) :: atom, cell(3)
      do i = 1, nd_list
        if (d_list(i) == atom) return
      end do
      if (nd_list < size(d_list)) then
        nd_list = nd_list + 1
        d_list(nd_list) = atom
        d_cell(:,nd_list) = cell
      end if
    end subroutine add_to_d_list
  end function cvalence_contribution
  subroutine hb_rel_cell(a, cell_a, b, cell_b)
!
!  cell_b: the image of atom b nearest atom a, when atom a is in image cell_a
!  (on the thread's coordinates hb_xyz if they are set, as hb_dist)
!
  use common_arrays_C, only : coord
  use hb4_coords_C, only : hb_xyz
  use molkst_C, only : id
  implicit none
  integer, intent(in) :: a, b, cell_a(3)
  integer, intent(out) :: cell_b(3)
  double precision :: r, v(3)
  if (id == 0) then
    cell_b = 0
    return
  end if
  if (associated(hb_xyz)) then
    call distance_v(hb_xyz, b, a, r, v, cell_b)
  else
    call distance_v(coord, b, a, r, v, cell_b)
  end if
  cell_b = cell_b + cell_a
  end subroutine hb_rel_cell

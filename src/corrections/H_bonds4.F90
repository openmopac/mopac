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

  double precision function H_bonds4(H_i, i, j, d_list, nd_list)
!
! Rezac J., Hobza P., "Advanced Corrections of Hydrogen Bonding and
! Dispersion for Semiempirical Quantum Mechanical Methods", J. Chem.
! Theory and Comp 8, 141-151 (2012).
!
  use common_arrays_C, only: coord, nat
  use hb4_coords_C, only : hb_xyz
  use molkst_C, only : numat, N_Hbonds, numcal, method_PM6_D3H4, method_PM7, method_PM8, &
    method_pm6_d3h4x, method_pm6_org
  implicit none
  integer, intent (in) :: H_i, i, j
  integer, intent (out) :: d_list(20), nd_list
!
!  Local variables
!
  integer :: d_i, a_i, k, o1, o2, cc, icalcn = -1
  double precision :: rda, rih, rjh, angle, rdh, rah, e_radial, a, x, e_angular, &
    e_para, e_bond_switch, e_scale_w, e_scale_chd, e_scale_cha, rdhs, ravgs, &
    hydrogens, others, slope, v, fv, fv2, f_o1, f_o2, f_cc, cdist, &
    cv_o1, odist, cv_cc, cv_o2, e_corr_sum, e_corr, sum
  double precision :: M_PI = 3.141592653589793d0, &
    para_oh_o = 2.32d0, para_oh_n = 3.10d0, para_nh_o = 1.07d0, para_nh_n = 2.01d0, &
    multiplier_wh_o = 0.42d0, multiplier_nh4 = 3.61d0, multiplier_coo = 1.41d0
  double precision, external :: hb_dist, cvalence_contribution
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
    d_list(1) = i
    d_list(2) = j
    d_list(3) = H_i
    nd_list = 3
!
! Iterate over donor/acceptor pairs
!
    e_corr_sum = 0.d0
    if (.not. associated(hb_xyz)) N_Hbonds = 0
! Calculate donor-acceptor distance
!
    rda = hb_dist(i, j)
!
! Iterate over hydrogens
!

!
! Distances to hydrogen
!
    rih = hb_dist(i, h_i)
    rjh = hb_dist(j, h_i)
    if (associated(hb_xyz)) then
      call bangle(hb_xyz, i, h_i, j, angle)
    else
      call bangle(coord, i, h_i, j, angle)
    end if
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
      rdh = rih
      rah = rjh
    else
      d_i = j
      a_i = i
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
    if (rdh > 1.15d0) then
      rdhs = rdh - 1.15d0
      ravgs = 0.5d0*rdh + 0.5d0*rah - 1.15d0
      x = rdhs/ravgs
      e_bond_switch = 1.d0 - (-20.d0*x**7 + 70.d0*x**6 -84.d0*x**5 + 35.d0*x**4)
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
      do k = 1, numat
        if (nat(k) == 1) then
          hydrogens = hydrogens + cvalence_contribution(d_i, k, d_list, nd_list)
        else
          others = others + cvalence_contribution(d_i, k, d_list, nd_list)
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
      do k = 1, numat
        v = v + cvalence_contribution(d_i, k, d_list, nd_list)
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
    o2 = -1
    cc = -1
    if (nat(a_i) == 8) then
      slope = multiplier_coo - 1.d0
!
! Search for closest C atom
!
      cdist = 9.9d9
      cv_o1 = 0.d0
      do k = 1, numat
        v = cvalence_contribution(o1, k, d_list, nd_list)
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
        odist = 9.9d9
        cv_cc = 0.d0
        do k = 1, numat
          v = cvalence_contribution(cc, k, d_list, nd_list)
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
        do k = 1, numat
          cv_o2 = cv_o2 +cvalence_contribution(o2, k, d_list, nd_list)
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
    use common_arrays_C, only: nat, cell_ijk, Vab
    use molkst_C, only : numat, keywrd, e_hh, l123, l1u, l2u, l3u
    use chanel_C, only : iw
    use elemts_C, only: elemnt
    implicit none
    logical, intent (in) :: l_grad
    double precision, intent (inout) :: dxyz(3, numat*l123)
    double precision :: grad_hh(3, numat*l123)
    double precision :: e_corr, r, d_rad, g(3), energy_corr_hh_rep
    integer :: i, j, iii, jjj, i_cell, j_cell, kkkk
    double precision, external :: distance, poly
    integer :: nt
!$  integer, external :: omp_get_max_threads
    e_hh = 0.d0
    grad_hh = 0.d0
    nt = 1
!$  nt = omp_get_max_threads()
    if (nt > 1 .and. numat > 64) then
      call hh_rep_threaded(l_grad, grad_hh, e_hh)
      go to 99
    end if
!
! Iterate over H atoms twice
!
    do i = 1, numat
      if (nat(i) /= 1) cycle
      do j = 1, i - 1
        if (nat(j) /= 1) cycle
!
! Calculate distance
!
        r = distance(j, i)
        if (cell_ijk(1) /= 0) then
          continue
        end if

        e_corr = poly(r, l_grad, d_rad)
        e_hh = e_hh + e_corr
        if (l_grad) then
!
! Cartesian components of the gradient
!
          g(:) = Vab(:)/r*d_rad
!
! Add pair contribution to the global gradient
!
          iii = l123*(i - 1)
          jjj = l123*(j - 1)
!  Atom j stays in the central cell; atom i is in image -cell_ijk of it (see gdisp)
!
          kkkk = (l3u - cell_ijk(3)) + (2*l3u + 1)*(l2u - cell_ijk(2) + (2*l2u + 1)*(l1u - cell_ijk(1))) + 1
          i_cell = iii + kkkk
          j_cell = jjj + (l123 + 1)/2
          grad_hh(:,i_cell) = grad_hh(:,i_cell) - g(:)
          grad_hh(:,j_cell) = grad_hh(:,j_cell) + g(:)
        end if
      end do
    end do
99  energy_corr_hh_rep = e_hh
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

  subroutine hh_rep_threaded(l_grad, grad_hh, e_hh)
!
!  energy_corr_hh_rep with several threads.  The pairs (i, j < i) of H atoms are
!  taken in blocks of rows.  For each pair of a block, the distance and vector
!  (from distance_v, the thread-safe form of distance, with the same arithmetic),
!  the image of atom i, and poly's energy and derivative are found in parallel
!  and stored.  They are then added to e_hh and grad_hh one pair at a time in the
!  serial order, with the statements of the serial loop, so every sum is formed
!  as in that loop whatever the number of threads.  (This is a separate routine
!  so that the serial loop is compiled as before.)
!
  use common_arrays_C, only: nat, coord
  use molkst_C, only : numat, l123, l1u, l2u, l3u
  implicit none
  logical, intent (in) :: l_grad
  double precision, intent (inout) :: grad_hh(3, numat*l123), e_hh
  integer, parameter :: maxbuf = 1000000
  integer :: nh, ih, jh, i0, i1, p, np, cell(3), i, j, iii, jjj, i_cell, j_cell, kkkk
  integer, allocatable :: hlist(:), ibuf(:), kbuf(:)
  double precision, allocatable :: ebuf(:), rbuf(:), dbuf(:), vbuf(:,:)
  double precision :: v(3), r, d_rad, e_corr, g(3), vab(3)
  double precision, external :: poly, distance
  nh = 0
  do i = 1, numat
    if (nat(i) == 1) nh = nh + 1
  end do
  allocate (hlist(nh))
  nh = 0
  do i = 1, numat
    if (nat(i) == 1) then
      nh = nh + 1
      hlist(nh) = i
    end if
  end do
  allocate (ebuf(maxbuf + nh), ibuf(nh + 1))
  if (l_grad) then
    allocate (rbuf(maxbuf + nh), dbuf(maxbuf + nh), vbuf(3, maxbuf + nh), kbuf(maxbuf + nh))
  else
    allocate (rbuf(1), dbuf(1), vbuf(3, 1), kbuf(1))
  end if
  i0 = 2
  do while (i0 <= nh)
!
!  Rows i0..i1 of the H-atom pairs; ibuf(ih - i0 + 1) is the offset of row ih
!
    np = 0
    i1 = i0
    do
      ibuf(i1 - i0 + 1) = np
      np = np + i1 - 1
      if (i1 == nh .or. np + i1 > maxbuf) exit
      i1 = i1 + 1
    end do
!$omp parallel do schedule(dynamic, 4) private(ih, jh, i, j, p, r, v, cell, d_rad)
    do ih = i0, i1
      i = hlist(ih)
      p = ibuf(ih - i0 + 1)
      do jh = 1, ih - 1
        j = hlist(jh)
        p = p + 1
        call distance_v(coord, j, i, r, v, cell)
        ebuf(p) = poly(r, l_grad, d_rad)
        if (l_grad) then
          rbuf(p) = r
          dbuf(p) = d_rad
          vbuf(:, p) = v(:)
          kbuf(p) = (l3u - cell(3)) + (2*l3u + 1)*(l2u - cell(2) + (2*l2u + 1)*(l1u - cell(1))) + 1
        end if
      end do
    end do
!$omp end parallel do
    p = 0
    do ih = i0, i1
      i = hlist(ih)
      do jh = 1, ih - 1
        j = hlist(jh)
        p = p + 1
        e_corr = ebuf(p)
        e_hh = e_hh + e_corr
        if (l_grad) then
          r = rbuf(p)
          d_rad = dbuf(p)
          vab(:) = vbuf(:, p)
          g(:) = Vab(:)/r*d_rad
          iii = l123*(i - 1)
          jjj = l123*(j - 1)
          kkkk = kbuf(p)
          i_cell = iii + kkkk
          j_cell = jjj + (l123 + 1)/2
          grad_hh(:,i_cell) = grad_hh(:,i_cell) - g(:)
          grad_hh(:,j_cell) = grad_hh(:,j_cell) + g(:)
        end if
      end do
    end do
    i0 = i1 + 1
  end do
!
!  Leave Vab, cell_ijk and temp_1..3 as the serial loop leaves them (its last pair)
!
  if (nh > 1) r = distance(hlist(nh - 1), hlist(nh))
  deallocate (hlist, ebuf, ibuf, rbuf, dbuf, vbuf, kbuf)
  end subroutine hh_rep_threaded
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


   function cvalence_contribution(atom_a, atom_b, d_list, nd_list)
    use common_arrays_C, only: nat
    use radii_C, only : covalent_radii
    implicit none
    integer, intent (in) :: atom_a, atom_b
    integer, intent (inout) :: d_list(20), nd_list
    integer :: i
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
      do i = 1, nd_list
        if (d_list(i) == atom_b) exit
      end do
      if (i > nd_list) then
        nd_list = nd_list + 1
        d_list(nd_list) = atom_b
      end if
    end if
    return
  end function cvalence_contribution

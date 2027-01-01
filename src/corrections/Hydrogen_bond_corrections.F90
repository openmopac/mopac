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

double precision function Hydrogen_bond_corrections(l_grad, prt)
!
!    Add in hydrogen-bond corrections
!
  use molkst_C, only : numat, E_hb, N_Hbonds, method_pm7, &
    method_pm6_dh_plus, method_pm6_dh2, method_pm6_d3h4, method_pm6_d3h4x, method_pm6_dh2x, &
    line, id, numcal, method_pm6_org
  use parameters_C, only : tore
  use common_arrays_C, only: coord, nat, q, p, hblist, dxyz
  use hb_images_C, only : hb_acc_cell
!$ use omp_lib
  use molkst_C, only: omp_paths
  implicit none
  logical, intent (in) :: l_grad, prt
!
! Local variables
!
  integer :: i, j, k, l, m, D, H, A, nd_list, d_list(20), d_l(20), d_cell(3,20), d_c(3,20), i_cell, ii, &
    nrpairs, max_h_bonds, icalcn = -1, cells9(3,9)
  logical :: n_h_bonds, first = .true.
  integer, allocatable :: nrbondsa(:), nrbondsb(:)
  double precision :: EC, ER, vector(numat), sum, sum1, sum2, x0, x9(3,9), xd(3,9), delta = 1.d-5, covrad(94)
  double precision, external :: EC_plus_ER, EH_plus, h_bonds4
  integer, external :: hb_slot
  integer :: nt

  save
   data covrad /&
  &0.32d0,  0.46d0,  1.20d0,  0.94d0,  0.77d0,  0.75d0,  0.71d0,  0.63d0,  0.64d0,  0.67d0, &
  &1.40d0,  1.25d0,  1.13d0,  1.04d0,  1.10d0,  1.02d0,  0.99d0,  0.96d0,  1.76d0,  1.54d0, &
  &1.33d0,  1.22d0,  1.21d0,  1.10d0,  1.07d0,  1.04d0,  1.00d0,  0.99d0,  1.01d0,  1.09d0, &
  &1.12d0,  1.09d0,  1.15d0,  1.10d0,  1.14d0,  1.17d0,  1.89d0,  1.67d0,  1.47d0,  1.39d0, &
  &1.32d0,  1.24d0,  1.15d0,  1.13d0,  1.13d0,  1.08d0,  1.15d0,  1.23d0,  1.28d0,  1.26d0, &
  &1.26d0,  1.23d0,  1.32d0,  1.31d0,  2.09d0,  1.76d0,  1.62d0,  1.47d0,  1.58d0,  1.57d0, &
  &1.56d0,  1.55d0,  1.51d0,  1.52d0,  1.51d0,  1.50d0,  1.49d0,  1.49d0,  1.48d0,  1.53d0, &
  &1.46d0,  1.37d0,  1.31d0,  1.23d0,  1.18d0,  1.16d0,  1.11d0,  1.12d0,  1.13d0,  1.32d0, &
  &1.30d0,  1.30d0,  1.36d0,  1.31d0,  1.38d0,  1.42d0,  2.01d0,  1.81d0,  1.67d0,  1.58d0, &
  &1.52d0,  1.53d0,  1.54d0,  1.55d0 /
!
  if (first) then
    covrad = 4.d0/3.d0*covrad !  This must be done once per entire run
    first = .false.
  end if
  if (icalcn /= numcal) then
    max_h_bonds = 0
    do j = 1, numat
      if (nat(j) == 8 .or. nat(j) == 7) max_h_bonds = max_h_bonds + 1
    end do
    if (id == 0) then
      max_h_bonds = max_h_bonds*125
    else
!
!  In a solid an acceptor can be H-bonded in several images (see hb_images_C)
!
      max_h_bonds = max_h_bonds*500
    end if
  end if
  if (max_h_bonds == 0) then
    Hydrogen_bond_corrections = 0.d0
    return
  end if
  if (allocated(nrbondsa))   deallocate(nrbondsa)
  if (allocated(nrbondsb))   deallocate(nrbondsb)
  if (allocated(hblist))     deallocate(hblist)
  if (allocated(hb_acc_cell)) deallocate(hb_acc_cell)
  allocate (hblist(max_h_bonds,10), nrbondsa(max_h_bonds), nrbondsb(max_h_bonds), &
    hb_acc_cell(3,max_h_bonds), stat=i)
    if (i /= 0) then
    line = " Cannot allocate arrays for PM6-DH+"
    call to_screen(trim(line))
    call mopend(trim(line))
    Hydrogen_bond_corrections = 0.d0
    return
  end if
  hblist(:,:) = 0
  hb_acc_cell = 0
  nrpairs = 0
  call times_mark ("   H4: allocate")
  if (method_pm6_dh_plus .or. method_PM7) then
    call all_h_bonds(hblist(1,1), hblist(1,9), hblist(1,5), max_h_bonds, nrpairs)
    call setup_DH_Plus(nrpairs, nrbondsa, nrbondsb, n_h_bonds, covrad)
  else
    call all_h_bonds(hblist(1,1), hblist(1,2), hblist(1,3), max_h_bonds, nrpairs)
  end if
  call times_mark ("   H4: all_h_bonds")
  if (method_pm6_dh2 .or. method_pm6_dh2x) then
    call chrge (p, vector)  ! PM6-DH2 needs partial charges
    do i = 1, numat
      j = nat(i)
      q(i) = tore(j) - vector(i)
    end do
  end if
!
!  Calculate Hydrogen bond energy correction
!
!    The hydrogen-bond acceptor types are as follows:
!
!    (1) nitrogen with no hydrogens bonded to it (mostly in aromatic rings) interacting with any hydrogen,
!    (2) nitrogen with one hydrogen (secondary amines) interacting with any hydrogen,
!    (3) nitrogen with two or more hydrogens (primary amines, ammonia) interacting with any hydrogen,
!    (4) oxygen except carbonyl interacting with HN,
!    (5) carbonyl oxygen interacting with HN,
!    (6) oxygen interacting with HO hydrogen different from 7 and 8,
!    (7) oxygen interacting with H in a water molecule, and
!    (8) oxygen interacting with H in a carboxyl group.
!

  N_Hbonds = 0
  E_hb = 0.d0
!
!  H_bonds4 sums only over the neighbours of an atom: build their list for this geometry
!
  if (nrpairs > 0 .and. (method_pm6_d3h4 .or. method_pm6_d3h4x .or. method_pm6_org) .and. &
    .not. (method_pm6_dh_plus .or. method_pm7)) call hb4_neighbour_list
  call times_mark ("   H4: neighbours")
  nt = 1
!$ nt = omp_get_max_threads()
  if (omp_paths .and. nrpairs > 16 .and. .not. prt .and. .not. (method_pm6_dh_plus .or. method_pm7) .and. &
    (method_pm6_d3h4 .or. method_pm6_d3h4x .or. method_pm6_org)) then
    call H4_threaded(nrpairs, l_grad, delta, E_hb)
    Hydrogen_bond_corrections = E_hb
    return
  end if
  if (omp_paths .and. nrpairs > 16 .and. .not. prt .and. (method_pm6_dh_plus .or. method_pm7)) then
    call EH_plus_threaded(nrpairs, max_h_bonds, nrbondsa, nrbondsb, l_grad, delta, E_hb)
    Hydrogen_bond_corrections = E_hb
    return
  end if
  do ii = 1, nrpairs
    if (method_pm6_dh_plus .or. method_pm7) then
      H = hblist(ii,9)
      A = hblist(ii,1)
      D = hblist(ii,5)
      call eh_plus_sites(ii, hblist, max_h_bonds, nrbondsa, nrbondsb, hb_acc_cell(:,ii), x9, cells9)
      sum = EH_plus(ii, hblist, max_h_bonds, nrbondsa, nrbondsb, x9)
      E_hb = E_hb + sum
    else
      H = hblist(ii,2)
      A = hblist(ii,3)
      D = hblist(ii,1)
      if (method_pm6_d3h4 .or. method_pm6_d3h4x .or. method_pm6_org) then
        sum = H_bonds4(H, A, D, hb_acc_cell(:,ii), d_list, nd_list, d_cell)
        E_hb = E_hb + sum
      else
        sum = EC_plus_ER(hblist(ii,1), hblist(ii,2), hblist(ii,3), hb_acc_cell(:,ii), q(hblist(ii,2)), &
          q(hblist(ii,3)), EC, ER, d_list, nd_list, d_cell)
        E_hb = E_hb + EC + ER
      end if

    end if
    if (sum < -1.d0) N_Hbonds = N_Hbonds + 1
    if (prt) call prt_hbonds(D, H, A, sum)
!
! Add in gradient contribution, if requested
!
!  The gradient is a central finite difference, for every H-bond whose energy is not zero,
!  of each atom the H-bond energy depends on, and it goes in the slot of the cell image that
!  atom has in the H-bond (hb_image, hb_slot).
!
!  Delta is 10^(-5).  During the evaluation of simple functions such as sqrt and acos, half of the precision is lost
!  This means that, instead of 16 digits of precision, there are only 8.  Tests with delta = 10^(-8) showed severe errors
!  in the derivatives.  The "ideal" value of delta should be 10^(-4), but 10^(-5) was selected by JJPS as the best compromise,
!  based on finding the middle of the plateau of constant derivatives.
!
    if (.not. l_grad .or. sum == 0.d0) cycle
    if (method_pm6_dh_plus .or. method_pm7) then
!
!  EH_plus is a function of the positions of its nine columns.  An atom can be in more than
!  one column (in the same image): move all of them together.
!
      do m = 1, 9
        k = hblist(ii,m)
        if (k <= 0) cycle
        do l = 1, m - 1
          if (hblist(ii,l) == k .and. all(cells9(:,l) == cells9(:,m))) exit
        end do
        if (l < m) cycle
        i_cell = hb_slot(k, cells9(:,m))
        do i = 1, 3
          xd = x9
          do l = m, 9
            if (hblist(ii,l) == k .and. all(cells9(:,l) == cells9(:,m))) xd(i,l) = x9(i,l) + delta
          end do
          sum1 = EH_plus(ii, hblist, max_h_bonds, nrbondsa, nrbondsb, xd)
          do l = m, 9
            if (hblist(ii,l) == k .and. all(cells9(:,l) == cells9(:,m))) xd(i,l) = x9(i,l) - delta
          end do
          sum2 = EH_plus(ii, hblist, max_h_bonds, nrbondsa, nrbondsb, xd)
          dxyz(i_cell*3 + i) = dxyz(i_cell*3 + i) + (sum1 - sum2)/(2.d0*delta)
        end do
      end do
    else
      do j = 1, nd_list
        k = d_list(j)
        i_cell = hb_slot(k, d_cell(:,j))
        do i = 1, 3
          x0 = coord(i,k)
          coord(i,k) = x0 + delta
          if (method_pm6_d3h4 .or. method_pm6_d3h4x .or. method_pm6_org) then
            sum1 = H_bonds4(H, A, D, hb_acc_cell(:,ii), d_l, l, d_c)
          else
            sum1 = EC_plus_ER(D, H, A, hb_acc_cell(:,ii), q(H), q(A), EC, ER, d_l, l, d_c)
          end if
          coord(i,k) = x0 - delta
          if (method_pm6_d3h4 .or. method_pm6_d3h4x .or. method_pm6_org) then
            sum2 = H_bonds4(H, A, D, hb_acc_cell(:,ii), d_l, l, d_c)
          else
            sum2 = EC_plus_ER(D, H, A, hb_acc_cell(:,ii), q(H), q(A), EC, ER, d_l, l, d_c)
          end if
          coord(i,k) = x0
          dxyz(i_cell*3 + i) = dxyz(i_cell*3 + i) + (sum1 - sum2)/(2.d0*delta)
        end do
      end do
    end if
  end do
  Hydrogen_bond_corrections = E_hb
  return
  end function Hydrogen_bond_corrections
  subroutine setup_DH_Plus(nrpairs, nrbondsa, nrbondsb, l_h_bonds, covrad)
!
!  Find the atoms that define the geometry of each H-bond: the atoms covalently bonded to its
!  donor and acceptor, and where needed the atoms bonded to those.  The bonds of every atom
!  are found once, from a neighbour list, so the time is proportional to the number of atoms
!  plus the number of H-bonds.
!
  use molkst_C, only : numat
  use common_arrays_C, only: hblist, coord, nat
  use hb4_neighbours_C, only : nbr_list_build
  use hb_images_C, only : hb_acc_cell
  implicit none
  integer :: nrpairs, nrbondsa(nrpairs), nrbondsb(nrpairs)
  logical :: l_h_bonds
  double precision covrad(94)
!
!   Local variables
!
  integer :: i, j, k, bondlist(5,2), bondcell(3,5,2)
  double precision :: xh_dist, old_dist, x_x(3), x_h(3), x_y(3), x_c(3)
  integer :: cell(3)
!
!  The bonds of atom a are bond_start(a) to bond_start(a + 1) - 1: bond_atom = the atom bonded
!  to a, in ascending order, bond_cell = its image nearest a, bond_dist = the bond length
!
  integer, allocatable :: bond_start(:), bond_atom(:), bond_cell(:,:)
  double precision, allocatable :: bond_dist(:)
  double precision, external :: bonding, hb_r
  logical :: hbs1_ok, hbs2_ok
  hbs1_ok = .false.
  hbs2_ok = .false.
!
!  Identify atoms associated with the hydrogen bonds
!
  call find_bonds
  do i = 1, nrpairs
!
!  The atoms bonded to X (in the central cell) and to Y (in image hb_acc_cell), with their
!  images, for the 1-3 and 1-4 tests below
!
    call bonded_to(hblist(i, 1), nrbondsa(i), bondlist(:, 1), bondcell(:, :, 1))
    call bonded_to(hblist(i, 5), nrbondsb(i), bondlist(:, 2), bondcell(:, :, 2))
    do j = 1, nrbondsb(i)
      bondcell(:, j, 2) = bondcell(:, j, 2) + hb_acc_cell(:, i)
    end do
! check for 1-3 and 1-4 case - very seldom needed,  but ...
!
!  Is an atom, attached to hblist(i,1) equal to atom hblist(i,5)
!  That is, are the donor and accepter atoms the same.
!
!
!  (In a solid, the same atoms in different images are different atoms.)
!
    do j = 1, nrbondsa(i)
      if (bondlist(j, 1) == hblist(i, 5) .and. all(bondcell(:, j, 1) == hb_acc_cell(:, i))) &
        hblist(i, 10) = -666     !  1-3
      do k = 1, nrbondsb(i)
!
!  Is an atom, attached to hblist(i,1) equal to atom attached to hblist(i,5)
!  and not the hydrogen atom
!  That is, are both donor and accepter atoms attached to the same atom, other than the hydrogen
!
        if (bondlist(j, 1) == bondlist(k, 2) .and. all(bondcell(:, j, 1) == bondcell(:, k, 2)) .and. &
          bondlist(k, 2) /= hblist(i,9)) hblist(i, 10) = -666 !  1-4
      end do
    end do
    if (hblist(i, 10) == -666) cycle
!
!  The distances to H that choose the neighbours below are taken in this H-bond's images,
!  as EH_plus uses them (see eh_plus_sites): X in the central cell, H the image nearest X,
!  Y in image hb_acc_cell, a neighbour of X (or Y) the image nearest X (or Y), and a
!  neighbour of that neighbour the image nearest it.  In a molecule these are the atoms'
!  own positions, and the distances are those "distance" gives.
!
    x_x = coord(:, hblist(i, 1))
    call hb_image(coord, hblist(i, 9), x_x, cell, x_h)
    call hb_pos(coord, hblist(i, 5), hb_acc_cell(:, i), x_y)
! hbs1 part
    hbs1_ok = .true.
    if (nrbondsa(i) == 3 .or. nrbondsa(i) == 4) then
      old_dist = -1
      do k = 1, nrbondsa(i)
        xh_dist = dist_h(bondlist(k, 1), x_x)
        if (xh_dist > old_dist) then
          old_dist = xh_dist
          hblist(i, 2) = bondlist(k, 1)
        end if
      end do
      old_dist = -1
      do k = 1, nrbondsa(i)
        xh_dist = dist_h(bondlist(k, 1), x_x)
        if (xh_dist > old_dist .and. bondlist(k, 1) /= hblist(i, 2)) then
          old_dist = xh_dist
          hblist(i, 3) = bondlist(k, 1)
        end if
      end do
      old_dist = -1
      do k = 1, nrbondsa(i)
        xh_dist = dist_h(bondlist(k, 1), x_x)
        if (xh_dist > old_dist .and. bondlist(k, 1) /= hblist(i, 2) .and. bondlist(k, 1) /= hblist(i, 3)) then
          old_dist = xh_dist
          hblist(i, 4) = bondlist(k, 1)
        end if
      end do    ! possible forth atom should be h
    else if (nrbondsa(i) == 2) then
      old_dist = -1
      do k = 1, nrbondsa(i)
        xh_dist = dist_h(bondlist(k, 1), x_x)
        if (xh_dist > old_dist) then
          old_dist = xh_dist
          hblist(i, 2) = bondlist(k, 1)
        end if
      end do
      do k = 1, nrbondsa(i)
        if (bondlist(k, 1) /= hblist(i, 2)) then
          hblist(i, 3) = bondlist(k, 1)
        end if
      end do
      if (hb_r(x_x, x_h) < bonding(hblist(i, 1), hblist(i, 9), covrad)) then ! not needed
          hblist(i, 4) = hblist(i, 9)
      else
          hblist(i, 4) = hblist(i, 1)
      end if
    else if (nrbondsa(i) == 1) then
      hblist(i, 2) = bondlist(1, 1)
!  Use the bonds of that atom
      call hb_image(coord, hblist(i, 2), x_x, cell, x_c)
      old_dist = -1
      do k = bond_start(hblist(i, 2)), bond_start(hblist(i, 2) + 1) - 1
        xh_dist = dist_h(bond_atom(k), x_c)
        if (xh_dist > old_dist) then
          old_dist = xh_dist
          hblist(i, 3) = bond_atom(k)
        end if
      end do
      if (hb_r(x_x, x_h) < bonding(hblist(i, 1), hblist(i, 9), covrad)) then ! not needed
          hblist(i, 4) = hblist(i, 9)
      else
          hblist(i, 4) = hblist(i, 1)
      end if
    else if (nrbondsa(i) == 0) then
      if (hb_r(x_x, x_h) < bonding(hblist(i, 1), hblist(i, 9), covrad)) then ! not needed
        hblist(i, 2) = hblist(i, 9)
        hblist(i, 3) = hblist(i, 9)
        hblist(i, 4) = hblist(i, 9)
      else
        hblist(i, 2) = hblist(i, 1)
        hblist(i, 3) = hblist(i, 1)
        hblist(i, 4) = hblist(i, 1)
      end if
    else
      hbs1_ok = .false.
    end if
! hbs2 part
    hbs2_ok = .true.
    if (nrbondsb(i) == 3 .or. nrbondsb(i) == 4) then
      old_dist = -1
      do k = 1, nrbondsb(i)
        xh_dist = dist_h(bondlist(k, 2), x_y)
        if (xh_dist > old_dist) then
          old_dist = xh_dist
          hblist(i, 6) = bondlist(k, 2)
        end if
      end do
      old_dist = -1
      do k = 1, nrbondsb(i)
        xh_dist = dist_h(bondlist(k, 2), x_y)
        if (xh_dist > old_dist .and. bondlist(k, 2) /= hblist(i, 6)) then
          old_dist = xh_dist
          hblist(i, 7) = bondlist(k, 2)
        end if
      end do
      old_dist = -1
      do k = 1, nrbondsb(i)
        xh_dist = dist_h(bondlist(k, 2), x_y)
        if (xh_dist > old_dist .and. bondlist(k, 2) /= hblist(i, 6) .and. bondlist(k, 2) /= hblist(i, 7)) then
          old_dist = xh_dist
          hblist(i, 8) = bondlist(k, 2)
        end if
      end do      ! possible forth atom should be h
    else if (nrbondsb(i) == 2) then
      old_dist = -1
      do k = 1, nrbondsb(i)
        xh_dist = dist_h(bondlist(k, 2), x_y)
        if (xh_dist > old_dist) then
          old_dist = xh_dist
          hblist(i, 6) = bondlist(k, 2)
        end if
      end do
      do k = 1, nrbondsb(i)
        if (bondlist(k, 2) /= hblist(i, 6)) then
          hblist(i, 7) = bondlist(k, 2)
        end if
      end do
      if (hb_r(x_y, x_h) < bonding(hblist(i, 5), hblist(i, 9), covrad)) then ! not needed
          hblist(i, 8) = hblist(i, 9)
      else
          hblist(i, 8) = hblist(i, 5)
      end if
    else if (nrbondsb(i) == 1) then
      hblist(i, 6) = bondlist(1, 2)
!  Use the bonds of that atom
      call hb_image(coord, hblist(i, 6), x_y, cell, x_c)
      old_dist = -1
      do k = bond_start(hblist(i, 6)), bond_start(hblist(i, 6) + 1) - 1
        xh_dist = dist_h(bond_atom(k), x_c)
        if (xh_dist > old_dist) then
          old_dist = xh_dist
          hblist(i, 7) = bond_atom(k)
        end if
      end do
      if (hb_r(x_y, x_h) < bonding(hblist(i, 5), hblist(i, 9), covrad)) then ! not needed
          hblist(i, 8) = hblist(i, 9)
      else
          hblist(i, 8) = hblist(i, 5)
      end if
    else if (nrbondsb(i) == 0) then
      if (hb_r(x_y, x_h) < bonding(hblist(i, 5), hblist(i, 9), covrad)) then ! not needed
          hblist(i, 6) = hblist(i, 9)
          hblist(i, 7) = hblist(i, 9)
          hblist(i, 8) = hblist(i, 9)
      else
          hblist(i, 6) = hblist(i, 5)
          hblist(i, 7) = hblist(i, 5)
          hblist(i, 8) = hblist(i, 5)
      end if
    else
      hbs2_ok = .false.
    end if
  end do
! check for problems
  if ( .not. hbs1_ok .or. .not. hbs2_ok ) then
!
!  No hydrogen bonds found
!
    l_h_bonds = .false.
  end if
  contains
  double precision function dist_h(k, ref)
!
!  Distance from the image of atom k nearest the point ref to this H-bond's H (x_h)
!
    integer, intent(in) :: k
    double precision, intent(in) :: ref(3)
    integer :: c(3)
    double precision :: pos(3)
    call hb_image(coord, k, ref, c, pos)
    dist_h = hb_r(pos, x_h)
  end function dist_h
  subroutine find_bonds
!
!  Fill bond_start, bond_atom, bond_cell and bond_dist: two atoms are bonded if they are
!  closer than "bonding".  Atoms with no covalent radius in covrad have no bonds.
!
    integer :: a, b, l, n, c(3)
    integer, allocatable :: nbs(:), nbl(:)
    double precision :: r, v(3), rmax
    logical :: has_radius(numat)
    has_radius = (nat(1:numat) <= size(covrad))
    rmax = 0.d0
    do a = 1, numat
      if (has_radius(a)) rmax = max(rmax, covrad(nat(a)))
    end do
    call nbr_list_build(2.d0*rmax, has_radius, has_radius, nbs, nbl)
    n = nbs(numat + 1) - 1
    allocate (bond_start(numat + 1), bond_atom(n), bond_cell(3, n), bond_dist(n))
    n = 0
    do a = 1, numat
      bond_start(a) = n + 1
      do l = nbs(a), nbs(a + 1) - 1
        b = nbl(l)
        if (b == a) cycle
        call distance_v(coord, b, a, r, v, c)
        if (r < bonding(b, a, covrad)) then
          n = n + 1
          bond_atom(n) = b
          bond_cell(:, n) = c
          bond_dist(n) = r
        end if
      end do
    end do
    bond_start(numat + 1) = n + 1
  end subroutine find_bonds
  subroutine bonded_to(a, n, list, cells)
!
!  The atoms bonded to atom a, and their images.  If there are more than four, the longest
!  bond is dropped each time a fifth is found.
!
    integer, intent(in) :: a
    integer, intent(out) :: n, list(5), cells(3,5)
    integer :: k, l, m
    double precision :: r(5)
    n = 0
    list = 0
    cells = 0
    do l = bond_start(a), bond_start(a + 1) - 1
      n = n + 1
      list(n) = bond_atom(l)
      cells(:, n) = bond_cell(:, l)
      r(n) = bond_dist(l)
      if (n == 5) then
        m = maxloc(r, 1)
        do k = m, 4
          list(k) = list(k + 1)
          cells(:, k) = cells(:, k + 1)
          r(k) = r(k + 1)
        end do
        n = 4
      end if
    end do
  end subroutine bonded_to
end subroutine setup_DH_Plus
  subroutine EH_plus_threaded(nrpairs, max_h_bonds, nrbondsa, nrbondsb, l_grad, delta, E_hb_out)
!
!  The loop over hydrogen bonds of Hydrogen_bond_corrections for PM7 and PM6-DH+, shared out between threads.
!
!  EH_plus depends only on its arguments, so the H-bonds are independent.  Their energies and gradient terms
!  are kept and added afterwards in the order of the H-bonds, a block at a time to limit the memory, so the
!  result is that of the serial loop.
!
  use molkst_C, only : N_Hbonds
  use common_arrays_C, only: hblist, dxyz
  use hb_images_C, only : hb_acc_cell
  implicit none
  integer, intent(in) :: nrpairs, max_h_bonds, nrbondsa(max_h_bonds), nrbondsb(max_h_bonds)
  logical, intent(in) :: l_grad
  double precision, intent(in) :: delta
  double precision, intent(out) :: E_hb_out
  integer, parameter :: block = 16384
  integer :: ii, i, k, l, m, n, first, last, i_cell, cells9(3,9)
  double precision :: sum1, sum2, x9(3,9), xd(3,9)
  integer, allocatable :: ng(:), gidx(:,:)
  double precision, allocatable :: e_pair(:), gval(:,:)
  double precision, external :: EH_plus
  integer, external :: hb_slot
  n = min(block, nrpairs)
  allocate (ng(n), gidx(27, n), e_pair(n), gval(27, n))
  E_hb_out = 0.d0
  N_Hbonds = 0
  do first = 1, nrpairs, block
    last = min(nrpairs, first + block - 1)
!$omp parallel do schedule(dynamic, 32) private(ii, i, k, l, m, n, i_cell, cells9, sum1, sum2, x9, xd)
    do ii = first, last
      n = ii - first + 1
      ng(n) = 0
      call eh_plus_sites(ii, hblist, max_h_bonds, nrbondsa, nrbondsb, hb_acc_cell(:,ii), x9, cells9)
      e_pair(n) = EH_plus(ii, hblist, max_h_bonds, nrbondsa, nrbondsb, x9)
      if (.not. l_grad .or. e_pair(n) == 0.d0) cycle
!
!  The gradient, as in the serial loop: an atom can be in more than one column, move all of them together
!
      do m = 1, 9
        k = hblist(ii,m)
        if (k <= 0) cycle
        do l = 1, m - 1
          if (hblist(ii,l) == k .and. all(cells9(:,l) == cells9(:,m))) exit
        end do
        if (l < m) cycle
        i_cell = hb_slot(k, cells9(:,m))
        do i = 1, 3
          xd = x9
          do l = m, 9
            if (hblist(ii,l) == k .and. all(cells9(:,l) == cells9(:,m))) xd(i,l) = x9(i,l) + delta
          end do
          sum1 = EH_plus(ii, hblist, max_h_bonds, nrbondsa, nrbondsb, xd)
          do l = m, 9
            if (hblist(ii,l) == k .and. all(cells9(:,l) == cells9(:,m))) xd(i,l) = x9(i,l) - delta
          end do
          sum2 = EH_plus(ii, hblist, max_h_bonds, nrbondsa, nrbondsb, xd)
          ng(n) = ng(n) + 1
          gidx(ng(n), n) = i_cell*3 + i
          gval(ng(n), n) = (sum1 - sum2)/(2.d0*delta)
        end do
      end do
    end do
!$omp end parallel do
    do n = 1, last - first + 1
      E_hb_out = E_hb_out + e_pair(n)
      if (e_pair(n) < -1.d0) N_Hbonds = N_Hbonds + 1
      do m = 1, ng(n)
        dxyz(gidx(m, n)) = dxyz(gidx(m, n)) + gval(m, n)
      end do
    end do
  end do
  deallocate (ng, gidx, e_pair, gval)
  end subroutine EH_plus_threaded
  subroutine H4_threaded(nrpairs, l_grad, delta, E_hb_out)
!
!  The loop over hydrogen bonds of Hydrogen_bond_corrections for the H4 methods
!  (PM6-D3H4, PM6-D3H4X, PM6-ORG), shared out between threads.
!
!  Each H-bond's energy and finite-difference gradient are independent, but the
!  serial code moves the atoms of the shared coord array (coord = x0 + delta,
!  then x0 - delta, then x0) and adds to dxyz and E_hb in the order of the H-bonds.  Here:
!  - each thread works on its own copy of the coordinates (hb_xyz), restoring
!    each moved coordinate exactly, as the serial code does;
!  - the energies and gradient terms are kept per H-bond and added afterwards
!    in the serial order;
!  - N_Hbonds ends with the value the serial code leaves (set by the last H-bond).
!
  use molkst_C, only : numat, N_Hbonds
  use common_arrays_C, only: coord, hblist, dxyz
  use hb4_coords_C, only : hb_xyz
  use hb_images_C, only : hb_acc_cell
  implicit none
  integer, intent(in) :: nrpairs
  logical, intent(in) :: l_grad
  double precision, intent(in) :: delta
  double precision, intent(out) :: E_hb_out
  integer :: ii, i, j, k, l, m, D, H, A, i_cell, nd_list, d_list(20), d_l(20), d_cell(3,20), d_c(3,20), nh
  double precision :: sum, sum1, sum2, x0
  integer, allocatable :: ng(:), gidx(:,:), nh_pair(:)
  double precision, allocatable :: e_pair(:), gval(:,:)
  double precision, allocatable, target :: xyz_t(:,:)
  double precision, external :: H_bonds4
  integer, external :: hb_slot
!
!  The first call of H_bonds4 in a calculation sets its saved parameters; make
!  it here, before the threads start (its result is not used).
!
  sum = H_bonds4(hblist(1,2), hblist(1,3), hblist(1,1), hb_acc_cell(:,1), d_list, nd_list, d_cell)
  allocate (ng(nrpairs), gidx(60, nrpairs), nh_pair(nrpairs), e_pair(nrpairs), gval(60, nrpairs))
  ng = 0
!$omp parallel private(ii, i, j, k, l, m, D, H, A, i_cell, nd_list, d_list, d_l, d_cell, d_c, &
!$omp   nh, sum, sum1, sum2, x0, xyz_t)
  allocate (xyz_t(3, numat))
  xyz_t = coord(:, 1:numat)
  hb_xyz => xyz_t
!$omp do schedule(dynamic, 8)
  do ii = 1, nrpairs
    H = hblist(ii,2)
    A = hblist(ii,3)
    D = hblist(ii,1)
    sum = H_bonds4(H, A, D, hb_acc_cell(:,ii), d_list, nd_list, d_cell)
    e_pair(ii) = sum
!
!  N_Hbonds after this H-bond in the serial code: H_bonds4 sets it to 1 if its
!  energy is below -1, the loop then adds 1 if so, and every finite-difference
!  call of H_bonds4 sets it again (the last one is at x0 - delta).
!
    nh = 0
    if (sum < -1.d0) nh = 2
    if (l_grad .and. sum /= 0.d0) then
      do j = 1, nd_list
        k = d_list(j)
        i_cell = hb_slot(k, d_cell(:,j))
        do i = 1, 3
          x0 = xyz_t(i,k)
          xyz_t(i,k) = x0 + delta
          sum1 = H_bonds4(H, A, D, hb_acc_cell(:,ii), d_l, l, d_c)
          xyz_t(i,k) = x0 - delta
          sum2 = H_bonds4(H, A, D, hb_acc_cell(:,ii), d_l, l, d_c)
          xyz_t(i,k) = x0
          nh = 0
          if (sum2 < -1.d0) nh = 1
          ng(ii) = ng(ii) + 1
          gidx(ng(ii), ii) = i_cell*3 + i
          gval(ng(ii), ii) = (sum1 - sum2)/(2.d0*delta)
        end do
      end do
    end if
    nh_pair(ii) = nh
  end do
!$omp end do
  nullify (hb_xyz)
  deallocate (xyz_t)
!$omp end parallel
!
!  Add up in the serial order
!
  E_hb_out = 0.d0
  do ii = 1, nrpairs
    E_hb_out = E_hb_out + e_pair(ii)
    do m = 1, ng(ii)
      dxyz(gidx(m, ii)) = dxyz(gidx(m, ii)) + gval(m, ii)
    end do
  end do
  N_Hbonds = nh_pair(nrpairs)
  deallocate (ng, gidx, nh_pair, e_pair, gval)
  end subroutine H4_threaded

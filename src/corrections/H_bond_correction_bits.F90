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

logical function connected(atom_i, atom_j, criterion)
!
!   "connected" is true if atom_i and atom_j are within sqrt(criterion) Angstroms
!   of each other, false otherwise.
!
!   if "connected" then:
!
!   If the system is infinite (polymer, layer or solid),
!   then cell_ijk will hold the unit cell translation indices that move atom_j near to
!   atom_i, zero therwise.
!
!   Vab is the position of atom_i relative to atom_j
!
!   Rab is distance from atom_i to atom_j
!
!   if not "connected" then Rab, Vab, and cell_ijk are meaningless.
!
  use molkst_C, only : id, Rab
  use common_arrays_C, only: coord, Vab
  implicit none
  double precision ::  criterion
  integer :: atom_i, atom_j
  double precision, external :: distance
!
  if (id == 0) then
    Vab = coord(:,atom_i) - coord(:,atom_j)
    Rab = Vab(1)**2 + Vab(2)**2 + Vab(3)**2
  else
    Rab = distance(atom_i, atom_j)**2
  end if
  connected = (Rab < criterion)
  if (connected) Rab = sqrt(Rab)
  return
end function connected
subroutine find_XH_bonds(acc, nacc, h_b, nhb)
!
!  Locate all hydrogen atoms involved in O-H and N-H bonds
!  On exit:
!  nhb:   Number of hydrogen atoms involved in O-H or N-H bonds
!  h_b:   Atom numbers of the hydrogen atoms
!
  use molkst_C, only : numat, method_PM7, method_pm6_dh_plus, method_pm6_d3h4, method_pm6_d3h4x, method_pm6_org
  use common_arrays_C, only: nat
  use hb4_neighbours_C, only : xh_start, xh_list, nbr_list_build, h4_rah
  implicit none
  integer :: nacc, nhb

  integer :: acc(numat), h_b(numat)
  integer :: i, j, jl, is
  double precision :: RAH
  logical :: used(numat), maska(numat), maskb(numat)
  logical, external :: connected
    if (method_pm6_dh_plus) then
      RAH = 1.4d0
      is = 8
    else if (method_PM7) then
      RAH = 1.4d0
      is = 8  ! Change to 16 ASAP
    else if (method_pm6_d3h4 .or. method_pm6_d3h4x) then
      RAH = h4_rah
      is = 8
    else if (method_pm6_org) then
      RAH = h4_rah
      is = 16
    else
      RAH = 1.15d0
      is = 16
    end if
!
!  The hydrogen atoms within 1.4 Angstroms (the largest RAH) of each O, N and S atom, in ascending
!  order: only these can pass "connected" below, so looping over them instead of over all atoms
!  gives the same result, in O(numat) time.  find_H__Y_bonds uses the same list.
!
    maska = (nat(1:numat) == 7 .or. nat(1:numat) == 8 .or. nat(1:numat) == 16)
    maskb = (nat(1:numat) == 1)
    call nbr_list_build(1.4d0, maska, maskb, xh_start, xh_list)
    used = .false.
    nacc = 0
    nhb  = 0
    do i = 1, numat
      if (nat(i) ==  7 .or. nat(i) ==  8 .or. nat(i) ==  is) then
        nacc = nacc + 1
        acc(nacc) = i
        do jl = xh_start(i), xh_start(i + 1) - 1
          j = xh_list(jl)
          if (nat(j) ==  1 .and. .not. used(j)) then
            if (connected(i, j, RAH**2)) then
              nhb = nhb + 1
              h_b(nhb) = j
              used(j) = .true.
            end if
          end if
        end do
      end if
    end do
end subroutine find_XH_bonds
subroutine find_H__Y_bonds(acc_a, nacc_a, acc_b, nacc_b, bonding_a_h, nb_a_h, hblist1, hblist2, hblist3, max_h_bonds, nrpairs)
!
!  Find all sets of three atoms that form a hydrogen bond
!
!   acc_a:       All O and N atoms
!   bonding_a_h: Hydrogen atoms bonded to acc_a, not in any particular order
!
!  The loops run over neighbour lists instead of over all the atoms (see below); they visit the
!  same atoms in the same order, so the list of H-bonds is the same, but the time is O(numat).
!
  use chanel_C, only : iw
  use funcon_C, only : pi
  use molkst_C, only : keywrd, method_pm7, method_pm6_dh_plus, numat, id, l1u, l2u, l3u, &
    method_pm6_d3h4, method_pm6_d3h4x, method_pm6_org
  use hb4_neighbours_C, only : xh_start, xh_list, nbr_list_build, h4_rah
  use hb_images_C, only : hb_acc_cell
  use common_arrays_C, only : coord
  implicit none
  integer :: nacc_a, nacc_b, nb_a_h, nrpairs, max_h_bonds
  integer :: acc_a(nacc_a), acc_b(nacc_b), bonding_a_h(nb_a_h), hblist1(max_h_bonds), hblist2(max_h_bonds), hblist3(max_h_bonds)
  integer:: ii, i, jj, j, kk, k, i1, l, m, nj, nk
  double precision :: RAH, cutoff, x_h(3), x_y(3)
  integer :: cell_h(3), cell_y(3), ik, jk, kl, l1, l2, l3
  logical, external :: connected
  logical :: self_images
  double precision, external :: hb_angle
  integer, allocatable :: pos_h(:), pos_b(:), jjs(:), kks(:), yy_start(:), yy_list(:), h_first(:), p_next(:)
  logical, allocatable :: maska(:), maskb(:)
  integer :: ilast, jlast
  double precision :: r2
  type hb_cand_row
    integer :: n = 0, jl = 0
    integer, allocatable :: c(:,:)   ! (j, k, cell_y(3)) of each candidate, in loop order
  end type hb_cand_row
  type(hb_cand_row), allocatable :: row(:)
  if (index(keywrd, "PM6-DH+") /= 0 ) then
      RAH = 1.4d0
      cutoff = 10.d0
    else if (method_PM7) then
      RAH = 1.4d0
      cutoff = 7.d0
    else
!
!  "cutoff" had been set to 7.0, but that had caused problems with the radial term "e_radial"
!  in H_bonds4.F90.  "e_radial" increases sharply beyond 5.5 Angstroms.
!
      RAH = 1.15d0
      cutoff = 5.5d0
!
!  H4 (H_bonds4): hydrogens up to h4_rah from X, whose H-bonds the bond switch takes off smoothly
!
      if (method_pm6_d3h4 .or. method_pm6_d3h4x .or. method_pm6_org) RAH = h4_rah
    end if
!
!  pos_h(j): position of hydrogen j in bonding_a_h; pos_b(k): position of atom k in acc_b.
!  For acceptor i, the loops below visit, in increasing position, only the hydrogens j within
!  1.4 Angstroms of i (from find_XH_bonds' list xh_list) and the atoms k of acc_b within
!  "cutoff" of i (yy_list): all the others fail "connected".
!
    l1 = 0
    l2 = 0
    l3 = 0
    self_images = (id /= 0 .and. (method_pm7 .or. method_pm6_dh_plus))
    if (id /= 0) then
      l1 = l1u
      l2 = l2u
      l3 = l3u
    end if
    allocate (pos_h(numat), pos_b(numat), maska(numat), maskb(numat), &
      h_first(numat), p_next(max_h_bonds))
    pos_h = 0
    pos_b = 0
    do jj = 1, nb_a_h
      pos_h(bonding_a_h(jj)) = jj
    end do
    do kk = 1, nacc_b
      pos_b(acc_b(kk)) = kk
    end do
    maska = .false.
    do ii = 1, nacc_a
      maska(acc_a(ii)) = .true.
    end do
    maskb = (pos_b > 0)
    call nbr_list_build(cutoff, maska, maskb, yy_start, yy_list)
!
!  The H-bonds found so far with hydrogen j: h_first(j), then p_next(h_first(j)), ...
!
    h_first = 0
    do i1 = 1, nrpairs
      p_next(i1) = h_first(hblist2(i1))
      h_first(hblist2(i1)) = i1
    end do
!
!  The candidate hydrogen bonds of each acceptor i (the distance, image and angle tests,
!  which are most of the work) are found in parallel and kept in their loop order; then
!  they are checked against the bonds already found and added, one after another in the
!  original order, so the list is the same as before.
!
    allocate (row(Max(nacc_a, 1)))
    ilast = 0
    jlast = 0
!$omp parallel private(ii, i, j, jj, k, kk, l, m, nj, nk, ik, jk, kl, cell_h, cell_y, x_h, x_y, jjs, kks, r2)
    allocate (jjs(numat), kks(numat))
!$omp do schedule(dynamic, 16)
    do ii = 1, nacc_a
      i = acc_a(ii)   !  i = Acceptor atom bonded to H
      row(ii)%n = 0
      row(ii)%jl = 0
      nj = 0
      do l = xh_start(i), xh_start(i + 1) - 1
        if (pos_h(xh_list(l)) == 0) cycle
        nj = nj + 1
        jjs(nj) = pos_h(xh_list(l))
      end do
      call sort_int(jjs, nj)
      nk = 0
      do l = yy_start(i), yy_start(i + 1) - 1
        nk = nk + 1
        kks(nk) = pos_b(yy_list(l))
      end do
      call sort_int(kks, nk)
      do m = 1, nj
        jj = jjs(m)
        j = bonding_a_h(jj)   !  j = Hydrogen bond to acceptor atom
        row(ii)%jl = j
        call connected_ts(i, j, r2)
        if (r2 < RAH**2) then
          do l = 1, nk
            kk = kks(l)
            k = acc_b(kk)
            if (k /= i .or. self_images) then
              call hb_image(coord, j, coord(:, i), cell_h, x_h)
              do ik = -l1, l1
              do jk = -l2, l2
              do kl = -l3, l3
              cell_y = (/ik, jk, kl/)
              if (k == i .and. ik == 0 .and. jk == 0 .and. kl == 0) cycle
              call hb_pos(coord, k, cell_y, x_y)
              if ((x_y(1) - coord(1, i))**2 + (x_y(2) - coord(2, i))**2 + (x_y(3) - coord(3, i))**2 < cutoff**2) then
                if (hb_angle(x_y, x_h, coord(:, i)) > pi*0.5d0) call row_add(row(ii), j, k, cell_y)
              end if
              end do
              end do
              end do
            end if
          end do
        end if
      end do
    end do
!$omp end do
    deallocate (jjs, kks)
!$omp end parallel
    do ii = 1, nacc_a
      i = acc_a(ii)
      if (row(ii)%jl /= 0) then
        ilast = i
        jlast = row(ii)%jl
      end if
      do m = 1, row(ii)%n
        j = row(ii)%c(1, m)
        k = row(ii)%c(2, m)
        cell_y = row(ii)%c(3:5, m)
                  i1 = 0
                  if (k /= i) i1 = h_first(j)
                  do while (i1 /= 0)
                    if (hblist1(i1) == k .and. hblist3(i1) == i) exit
                    i1 = p_next(i1)
                  end do
                  if (i1 /= 0) cycle
                  i1 = h_first(j)
                  do while (i1 /= 0)
                    if (hblist1(i1) == i .and. hblist3(i1) == k) then
                      if (.not. allocated(hb_acc_cell)) exit
                      if (all(hb_acc_cell(:, i1) == cell_y)) exit
                    end if
                    i1 = p_next(i1)
                  end do
                  if (i1 /= 0) cycle
                  nrpairs = nrpairs + 1 !  k = Distant acceptor atom
                  if (nrpairs > max_h_bonds) then
                    call mopend("The default array size for hydrogen bonds is too small")
                    write(iw,'(9x,a,i6,a,i6)')" Array size:", max_h_bonds,", estimated size needed:", &
                      nint(float(max_h_bonds)*float(nacc_a)/float(ii))
                    nrpairs = nrpairs - 1
                    deallocate (pos_h, pos_b, maska, maskb, h_first, p_next, yy_start, yy_list, row)
                    return
                  end if
                  hblist3(nrpairs) = k ! O or N hydrogen-bonded to hydrogen j
                  hblist2(nrpairs) = j ! H singly bonded to i
                  hblist1(nrpairs) = i ! O or N of single bond to H
                  if (allocated(hb_acc_cell)) hb_acc_cell(:, nrpairs) = cell_y
                  p_next(nrpairs) = h_first(j)
                  h_first(j) = nrpairs
      end do
    end do
!
!  Leave Vab, Rab, cell_ijk, ... as the last call of "connected" in the serial loop left them
!
    if (jlast /= 0) then
      if (connected(ilast, jlast, RAH**2)) continue
    end if
    deallocate (pos_h, pos_b, maska, maskb, h_first, p_next, yy_start, yy_list, row)
    return
  contains
    subroutine row_add(r, j, k, cell)
      type(hb_cand_row), intent(inout) :: r
      integer, intent(in) :: j, k, cell(3)
      integer, allocatable :: t(:,:)
      if (.not. allocated(r%c)) allocate (r%c(5, 16))
      if (r%n == size(r%c, 2)) then
        allocate (t(5, 2*r%n))
        t(:, 1:r%n) = r%c(:, 1:r%n)
        call move_alloc (t, r%c)
      end if
      r%n = r%n + 1
      r%c(1, r%n) = j
      r%c(2, r%n) = k
      r%c(3:5, r%n) = cell
    end subroutine row_add
    subroutine connected_ts(ia, ja, r2)
!
!  The squared distance that "connected" compares with its criterion, without setting
!  the module variables (Vab, Rab, cell_ijk, ...) that "distance" sets
!
      integer, intent(in) :: ia, ja
      double precision, intent(out) :: r2
      double precision :: r, v(3)
      integer :: c(3)
      if (id == 0) then
        v = coord(:, ia) - coord(:, ja)
        r2 = v(1)**2 + v(2)**2 + v(3)**2
      else
        call distance_v(coord, ia, ja, r, v, c)
        r2 = r**2
      end if
    end subroutine connected_ts
  end subroutine find_H__Y_bonds
  subroutine sort_int(v, n)
!
!  Sort v(1:n) into ascending order (insertion sort; n is small)
!
  implicit none
  integer, intent(in) :: n
  integer, intent(inout) :: v(*)
  integer :: i, p, x
  do i = 2, n
    x = v(i)
    p = i - 1
    do while (p >= 1)
      if (v(p) <= x) exit
      v(p + 1) = v(p)
      p = p - 1
    end do
    v(p + 1) = x
  end do
  end subroutine sort_int

  function truncation(R, limit, spread)
!
!  Truncation has the values:
!
!  limit, when R < limit - spread
!  greater than R when R is in the range: limit - spread < R < limit + spread
!  R, when R > limit + spread
!
!  At limit + spread, the slope of truncation is 1, i.e., equal to the slope for R > limit + spread
!  At limit - spread, the slope is zero, i.e., equal to the slope of the constant "limit"
!
  implicit none
  double precision, intent(in) :: R, limit, spread
  double precision :: truncation, a, b
    a = limit - spread
    b = limit + spread
    if (R < b) then
      if (R < a) then
        truncation = limit
      else
        truncation = limit + (limit - a)/(a - b)**2*(R - a)**2
      end if
    else
      truncation = R
    end if
    return
  end function truncation



  subroutine all_h_bonds(hblist1, hblist2, hblist3, max_h_bonds, nrpairs)
!
!  all_h_bonds detects all potential hydrogen bonds.  A hydrogen bond is a set of three atoms,
!  an oxygen or nitrogen, a hydrogen, and an oxygen or nitrogen atom.  The hydrogen atom must
! be within RAH Angstroms of either an oxygen or a nitrogen atom.
!
!  On exit:
!
!    nrpairs: number of pairs of atoms
!    hblist1: Atom number of oxygen or nitrogen attached to hydrogen
!    hblist2: Atom number of hydrogen atom involved in hydrogen bonding
!    hblist3: Atom number ofoxygen or nitrogen hydrogen bonded to the hydrogen atom
!
!
  use common_arrays_C, only: bonding_a_h, bonding_b_h, acceptor_a, acceptor_b
  use molkst_C, only : numat, line, moperr
  use chanel_C, only : iw
  implicit none
    integer, intent (in) :: max_h_bonds
    integer, intent (out) :: hblist1(max_h_bonds), hblist2(max_h_bonds), hblist3(max_h_bonds), nrpairs
!
!  Local variables
!
    integer :: i, nacceptor_a, nbonding_a_h
!
!  Work out list of of potential hydrogen bonds
!
!   First, find all N-H and O-H groups
!
    if (allocated(acceptor_a))   deallocate(acceptor_a)
    if (allocated(acceptor_b))   deallocate(acceptor_b)
    if (allocated(bonding_a_h))  deallocate(bonding_a_h)
    if (allocated(bonding_b_h))  deallocate(bonding_b_h)
    allocate (acceptor_a(numat*2), acceptor_b(numat*2), bonding_a_h(numat*2), &
      bonding_b_h(numat*2), stat=i)
    if (i /= 0) then
      line = " Cannot allocate arrays for hydrogen bonds"
      write(iw,*)" Cannot allocate arrays for hydrogen bonds"
      call to_screen(trim(line))
      call mopend(trim(line))
      return
    end if
    call find_XH_bonds(acceptor_a, nacceptor_a, bonding_a_h, nbonding_a_h)
    call times_mark ("   H4: find_XH")
!
!  acceptor_a now holds the list of acceptor O and N atoms (for the first fragment)
!  acceptor_b now holds the list of acceptor O and N atoms (for the second fragment, if it exists)
!  bonding_a_h now holds the list of H atoms attached to an O or N (for the first fragment)
!  bonding_b_h now holds the list of H atoms attached to an O or N (for the second fragment, if it exists)
!
!
!  Find if there is a hydrogen bond
!
    nrpairs = 0
    call find_H__Y_bonds(acceptor_a, nacceptor_a, acceptor_a, nacceptor_a, &
      bonding_a_h, nbonding_a_h, hblist1, hblist2, hblist3, max_h_bonds, nrpairs)
    if (moperr) return
  end subroutine all_h_bonds

  double precision function distance(a, b)
    use common_arrays_C, only: coord, tvec, cell_ijk, Vab
    use molkst_C, only : id, l1u, l2u, l3u, temp_1, temp_2, temp_3
    implicit none
      integer :: a,  b
      integer :: ik, jk, kl
      double precision :: coord1(3), sum
      if (id == 0) then
        temp_1 = coord(1, a)-coord(1, b)
        temp_2 = coord(2, a)-coord(2, b)
        temp_3 = coord(3, a)-coord(3, b)
        distance = sqrt(temp_1**2 + temp_2**2 + temp_3**2)
        Vab(:) = coord(:, a) - coord(:, b)
      else
        distance = 1.d6
        do ik = -l1u, l1u
          do jk = -l2u, l2u
            do kl = -l3u, l3u
              coord1(:) = coord(:, a) + tvec(:, 1)*ik + tvec(:, 2)*jk + tvec(:, 3)*kl
              sum =  (coord1(1)-coord(1, b))**2 &
                   + (coord1(2)-coord(2, b))**2 &
                   + (coord1(3)-coord(3, b))**2
              if (sum < distance) then
                distance = sum
                temp_1 = coord1(1)-coord(1, b)
                temp_2 = coord1(2)-coord(2, b)
                temp_3 = coord1(3)-coord(3, b)
                Vab(:) = coord1(:)-coord(:, b)
                cell_ijk(1) = ik
                cell_ijk(2) = jk
                cell_ijk(3) = kl
              end if
            end do
          end do
        end do
        distance = sqrt(distance)
      end if
  end function distance
  subroutine distance_v(xyz, a, b, r, v, cell)
!
!  Thread-safe form of "distance": the same arithmetic, but the coordinates
!  are an argument and the vector a-b and the cell indices are returned in v
!  and cell instead of the module variables Vab, cell_ijk, temp_1/2/3.
!
    use common_arrays_C, only: tvec
    use molkst_C, only : id, l1u, l2u, l3u
    implicit none
    double precision, intent(in) :: xyz(3, *)
    integer, intent(in) :: a, b
    double precision, intent(out) :: r, v(3)
    integer, intent(out) :: cell(3)
    integer :: ik, jk, kl
    double precision :: coord1(3), sum, t1, t2, t3
    cell = 0
    if (id == 0) then
      t1 = xyz(1, a) - xyz(1, b)
      t2 = xyz(2, a) - xyz(2, b)
      t3 = xyz(3, a) - xyz(3, b)
      r = sqrt(t1**2 + t2**2 + t3**2)
      v(:) = xyz(:, a) - xyz(:, b)
    else
      r = 1.d6
      v = 0.d0
      do ik = -l1u, l1u
        do jk = -l2u, l2u
          do kl = -l3u, l3u
            coord1(:) = xyz(:, a) + tvec(:, 1)*ik + tvec(:, 2)*jk + tvec(:, 3)*kl
            sum =  (coord1(1)-xyz(1, b))**2 &
                 + (coord1(2)-xyz(2, b))**2 &
                 + (coord1(3)-xyz(3, b))**2
            if (sum < r) then
              r = sum
              v(:) = coord1(:)-xyz(:, b)
              cell(1) = ik
              cell(2) = jk
              cell(3) = kl
            end if
          end do
        end do
      end do
      r = sqrt(r)
    end if
  end subroutine distance_v
  subroutine hb_image(xyz, k, ref, cell, pos)
!
!  The image of atom k nearest to the point ref: its cell indices and its position.
!
!  The H-bond corrections give every atom of an H-bond one image: the donor X of X-H...Y
!  is in the central cell, H is the image nearest X, the acceptor Y is in the image found by
!  the H-bond search (every image of Y within the cutoff is an H-bond of its own, see
!  hb_images_C), and the neighbours of X and Y are the images nearest X and Y.  All distances, angles and torsions of the H-bond are taken from
!  these positions, and the gradient of an atom goes in the slot of its image in dxyz (see
!  hb_slot), so that energy, atom gradient and translation-vector gradient agree in solids.
!
!  The positions are formed with the same arithmetic as in "distance", so for an atom in
!  the central cell (and in a molecule) pos is exactly xyz(:, k).
!
    use common_arrays_C, only: tvec
    use molkst_C, only : id, l1u, l2u, l3u
    implicit none
    double precision, intent(in) :: xyz(3, *), ref(3)
    integer, intent(in) :: k
    integer, intent(out) :: cell(3)
    double precision, intent(out) :: pos(3)
    integer :: ik, jk, kl
    double precision :: coord1(3), sum, best
    cell = 0
    pos = xyz(:, k)
    if (id == 0) return
    best = 1.d30
    do ik = -l1u, l1u
      do jk = -l2u, l2u
        do kl = -l3u, l3u
          coord1(:) = xyz(:, k) + tvec(:, 1)*ik + tvec(:, 2)*jk + tvec(:, 3)*kl
          sum =  (coord1(1) - ref(1))**2 &
               + (coord1(2) - ref(2))**2 &
               + (coord1(3) - ref(3))**2
          if (sum < best) then
            best = sum
            pos = coord1
            cell(1) = ik
            cell(2) = jk
            cell(3) = kl
          end if
        end do
      end do
    end do
  end subroutine hb_image
  subroutine hb_pos(xyz, k, cell, pos)
!
!  The position of atom k in image cell, with the arithmetic of hb_image
!
    use common_arrays_C, only: tvec
    implicit none
    double precision, intent(in) :: xyz(3, *)
    integer, intent(in) :: k, cell(3)
    double precision, intent(out) :: pos(3)
    pos(:) = xyz(:, k) + tvec(:, 1)*cell(1) + tvec(:, 2)*cell(2) + tvec(:, 3)*cell(3)
  end subroutine hb_pos
  integer function hb_slot(k, cell)
!
!  Image "cell" of atom k in the layout of dxyz(3, numat*l123): its gradient is in
!  dxyz(3*hb_slot(k, cell) + 1:3*hb_slot(k, cell) + 3).
!
    use molkst_C, only : l123, l1u, l2u, l3u
    implicit none
    integer, intent(in) :: k, cell(3)
    hb_slot = l123*(k - 1) + ((cell(1) + l1u)*(2*l2u + 1) + (cell(2) + l2u))*(2*l3u + 1) + (cell(3) + l3u)
  end function hb_slot
  double precision function hb_r(a, b)
!
!  Distance between two points, with the arithmetic of "distance"
!
    implicit none
    double precision, intent(in) :: a(3), b(3)
    hb_r = sqrt((a(1) - b(1))**2 + (a(2) - b(2))**2 + (a(3) - b(3))**2)
  end function hb_r
  double precision function hb_angle(a, b, c)
!
!  The angle a-b-c between three points, with the arithmetic of bangle for a molecule
!
    implicit none
    double precision, intent(in) :: a(3), b(3), c(3)
    double precision :: d2ij, d2jk, d2ik, xy, temp
    d2ij = (a(1) - b(1))**2 + (a(2) - b(2))**2 + (a(3) - b(3))**2
    d2jk = (b(1) - c(1))**2 + (b(2) - c(2))**2 + (b(3) - c(3))**2
    d2ik = (a(1) - c(1))**2 + (a(2) - c(2))**2 + (a(3) - c(3))**2
    xy = sqrt(d2ij*d2jk)
    if (xy < 1.d-20) then
      hb_angle = 0.d0
      return
    end if
    temp = 0.5D0*(d2ij + d2jk - d2ik)/xy
    temp = min(1.0D0,temp)
    temp = dmax1(-1.0D0,temp)
    hb_angle = acos(temp)
  end function hb_angle
  double precision function hb_torsion(a, b, c, d)
!
!  The torsion angle a-b-c-d between four points, with the arithmetic of dihed for a molecule
!
    use funcon_C, only : pi
    implicit none
    double precision, intent(in) :: a(3), b(3), c(3), d(3)
    double precision :: xi1, xj1, xl1, yi1, yj1, yl1, zi1, zj1, zl1, dist, cosa, &
      ddd, yxdist, xi2, xl2, yi2, yl2, costh, sinth, cosph, sinph, yj2, yi3, yl3, ang
    xi1 = a(1) - c(1)
    xj1 = b(1) - c(1)
    xl1 = d(1) - c(1)
    yi1 = a(2) - c(2)
    yj1 = b(2) - c(2)
    yl1 = d(2) - c(2)
    zi1 = a(3) - c(3)
    zj1 = b(3) - c(3)
    zl1 = d(3) - c(3)
    dist = sqrt(xj1*xj1 + yj1*yj1 + zj1*zj1)
    cosa = zj1/dist
    cosa = min(1.0D0,cosa)
    cosa = dmax1(-1.0D0,cosa)
    ddd = 1.0D0 - cosa**2
    yxdist = 0.d0
    if (ddd > 0.0D0) yxdist = dist*sqrt(ddd)
    if (ddd <= 0.0D0 .or. yxdist <= 1.0D-6) then
      xi2 = xi1
      xl2 = xl1
      yi2 = yi1
      yl2 = yl1
      costh = cosa
      sinth = 0.D0
    else
      cosph = yj1/yxdist
      sinph = xj1/yxdist
      xi2 = xi1*cosph - yi1*sinph
      xl2 = xl1*cosph - yl1*sinph
      yi2 = xi1*sinph + yi1*cosph
      yj2 = xj1*sinph + yj1*cosph
      yl2 = xl1*sinph + yl1*cosph
      costh = cosa
      sinth = yj2/dist
    end if
    yi3 = yi2*costh - zi1*sinth
    yl3 = yl2*costh - zl1*sinth
    call dang (xl2, yl3, xi2, yi3, ang)
    if (ang < 0.) ang = pi*2.d0 + ang
    if (ang >= 6.28318530717959D0) ang = 0.D0
    hb_torsion = ang
  end function hb_torsion
  double precision function angle(a, b, c)
    use common_arrays_C, only: coord
      integer :: a,  b,  c
      call bangle(coord, a, b, c, angle)
  end
  double precision function torsion(i, j, k, l)
      use common_arrays_C, only: coord
      integer :: i,  j,  k,  l
      call dihed (coord, i, j, k, l, torsion)
  end

  double precision function bonding(x, y, covrad)
    use common_arrays_C, only: nat
    implicit none
    integer,  INTENT(IN) :: x, y
    double precision :: covrad(94)
      bonding = covrad(nat(x)) + covrad(nat(y))
    return
  end function bonding

  subroutine prt_hbonds(D, H, A, energy)
  use common_arrays_C, only: nat, txtatm, H_txt, H_energy
  use molkst_C, only : numat, keywrd, numcal, P_hbonds, maxtxt
  use elemts_C, only: elemnt
  implicit none
  integer, intent (in) :: D, H, A
  double precision, intent (in) :: energy
!
!  Local
!
  integer :: icalcn = -1
  double precision :: cutoff, sum1
  double precision, external :: distance, reada
  logical :: prt_first
  save :: prt_first, cutoff, icalcn
    if (icalcn /= numcal) then
      icalcn = numcal
      if (allocated(H_txt)) deallocate (H_txt, H_energy)
      prt_first = .true.
      allocate(H_txt(numat), H_energy(numat))
      P_hbonds = 0
    end if
    if (prt_first) then
      prt_first = .false.
      cutoff = reada(keywrd, index(keywrd," DISP("))
      cutoff = -abs(cutoff)
      P_Hbonds = 0
    end if
    if (energy > -0.5d0) return
    sum1 = distance(D,H)
    P_Hbonds = min(numat, P_Hbonds + 1)
    if (maxtxt < 2) then    
      write(H_txt(P_Hbonds),'(2x,a,i5,3x,a,f15.3,6x,a,i5,3x,a,12x,a,i5,3x,a,10x, f7.2,a)') &
        "Atom No.:", D, elemnt(nat(D)), sum1, "Atom No.:", H, elemnt(nat(H)),   &
        "Atom No.:", A, elemnt(nat(A)), energy, " Kcal/mol"
    else
      write(H_txt(P_Hbonds),'(a,2x,f6.3,3x,a,3x,a,3x, f7.2,a)')""""//txtatm(D)(:maxtxt)//"""", sum1,  &
      """"//txtatm(H)(:maxtxt)//"""", """"//txtatm(A)(:maxtxt)//"""", energy, " Kcal/mol"
    end if
    H_energy(P_Hbonds) = energy
    return
  end subroutine prt_hbonds

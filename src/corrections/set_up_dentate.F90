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

  subroutine set_up_dentate()
!
!   Work out which atoms are connected to which other atoms.
!   Atoms are assumed to be connected if they are within a certain distance of each other.
!
!  On exit:  nbonds(i) = number of atoms attached to atom "i"
!            ibonds(j,i) = atom numbers of atoms attached to atom i (there are nbonds(i) of these)
    use molkst_C, only : numat, l11, l21, l31, id, pdb_label
    use mozyme_C, only : sp_diag, tyres
    use common_arrays_C, only : nat, coord, tvec, nbonds, ibonds, txtatm
    use atomradii_C, only: atom_radius_covalent, radius
    use atom_grid_C, only : grid_init, grid_near, grid_free
    implicit none
    integer, external :: ijbo
!-----------------------------------------------
!   L o c a l   V a r i a b l e s
!-----------------------------------------------
    integer :: i, ik, j, k, jk, kl, il, iu, l, nc, n
    double precision :: rmin, safety
    integer, allocatable :: cand(:)
   !
   !.. Local Arrays ..
    double precision, dimension (3) :: coord1
    nbonds = 0
    ibonds = 0
    if (allocated(radius)) deallocate (radius)
    allocate (radius(numat))
    call extvdw_for_MOZYME (radius, atom_radius_covalent)
   !
   !  ATOMS ARE ASSUMED ATTACHED IF THEY ARE WITHIN
   !  1.1  TIMES THE SUM OF THEIR COVALENT RADII.
   !
   !  The pairs (i, j < i) are tested in the serial order, but only the j that
   !  can pass the test are visited: grid_near finds, for each i, every j < i
   !  with an image (of those tested below) closer than 1.3*2*(largest radius),
   !  more than the largest bond distance safety*(radius(i) + radius(j)) allowed
   !  below (safety is at most 1.25, or 1.2*1.05).  The other pairs would fail
   !  the test, so nbonds and ibonds are built exactly as by the loop over all
   !  pairs.
   !
    allocate (cand(numat))
    call grid_init (1.3d0*2.d0*maxval(radius(1:numat)) + 1.d-3, l11, l21, l31)
    do i = 1, numat
      call grid_near (i, 1, i - 1, cand, nc)
      do n = 1, nc
        j = cand(n)
        rmin = 1.d6
        if (id == 0) then
          rmin = (coord(1, i)-coord(1, j)) ** 2 + &
                 (coord(2, i)-coord(2, j)) ** 2 + &
                 (coord(3, i)-coord(3, j)) ** 2
        else
          do ik = -l11, l11
            do jk = -l21, l21
              do kl = -l31, l31
                coord1(:) = coord(:, j) + tvec(:, 1)*ik + tvec(:, 2)*jk + tvec(:, 3)*kl
                rmin = Min (rmin, (coord1(1)-coord(1, i))**2 &
                                + (coord1(2)-coord(2, i))**2 &
                                + (coord1(3)-coord(3, i))**2)
              end do
            end do
          end do
        end if
!
!  Apply safety criteria to specific diatomic pairs
!
        il = min(nat(i), nat(j))
        iu = max(nat(i), nat(j))
        safety = 1.1d0
        select case (il)
          case (1)
            if (iu == 6) safety = 1.25d0  ! C-H
          case (5)
            if (iu ==7) safety = 1.0d0   ! B-N bonds are unusually short
          case (6)
            if (iu < 8) safety = 1.2d0   ! C-C, C-N, C-O
          case (16)
            if (iu == 16) safety = 1.2d0 ! S-S
          end select
        if (pdb_label) then
          if (il /= 1 .and. iu /= 1 .and. txtatm(i)(18:27) == txtatm(j)(18:27)) then
            do k = 1, 20
              if (txtatm(i)(18:20) == tyres(k)) exit
            end do
            if (k < 21) then
!
!  Both atoms are heavy atoms in the same standard amino acid residue, so be more tolerant.
!
              safety = safety*1.05d0
            end if
          end if
        end if
        if (rmin < (safety*(radius(i) + radius(j)))**2) then
          if (nbonds(i) < 15 .and. nbonds(j) < 15) then
            nbonds(i) = nbonds(i) + 1
            nbonds(j) = nbonds(j) + 1
            ibonds(nbonds(i), i) = j
            ibonds(nbonds(j), j) = i
          end if
        end if
      end do
    end do
    call grid_free ()
    deallocate (cand)
!
!  Check for H attached to H
!
    do i = 1, numat
      if (nat(i) /= 1) cycle
      if (nbonds(i) < 2) cycle
      k = 0
      do j = 1, nbonds (i)
        if (nat(ibonds(j,i)) /= 1) then
          k = k +1
          ibonds(k,i) = ibonds(j,i)
        end if
      end do
      nbonds(i) = k
    end do
    if (allocated(sp_diag)) then
!
!  Sanity check - don't allow a bond if the atoms are too far apart for nijbo to be positive
!
      do i = 1, numat
        k = 0
        do j = 1, nbonds(i)
          l = ibonds(j,i)
          if (ijbo(l,i) > -1) then
            k = k + 1
            ibonds(k,i) = l
          end if
          nbonds(i) = k
        end do
      end do
    end if
    return
  end subroutine set_up_dentate
!
!
!
  double precision function nsp2_correction()
!
!   Add a molecular mechanics correction to all nitrogen atoms that have exactly
!   three ligands.
!
    use common_arrays_C, only : nat, nbonds, ibonds
    use molkst_C, only : numat, method_pm6, method_pm7, method_pm6_org, method_pm8
    implicit none
    integer :: i, j
    double precision :: correction, sum, v(3,4)
    integer :: cell(3,4)
    double precision, external :: nsp2_atom_correction
    if ( .not. (method_pm6 .or. method_pm7 .or. method_pm6_org .or. method_pm8)) then
      nsp2_correction = 0.d0
      return
    end if
    correction = 0.d0
    do i = 1, numat
      if (nat(i) == 7 .and. nbonds(i) == 3) then
        j = 0
        if (nat(ibonds(1,i)) == 1) j = 1
        if (nat(ibonds(2,i)) == 1) j = j + 1
        if (nat(ibonds(3,i)) == 1) j = j + 1
        if ( j < 2) then
!
!  Use the image of each ligand nearest to the nitrogen (in a solid, a ligand can be
!  across a face of the unit cell).  nsp2_correction_deriv uses the same positions.
!
          call nsp2_center(i, v, cell)
          sum = nsp2_atom_correction(v, 1, 2, 3, 4)
          correction = correction + sum
         end if
      end if
    end do
    nsp2_correction = correction
  end function nsp2_correction
!
!
!
  double precision function nsp2_atom_correction(vectors,n,i,j,k)
  implicit none
  double precision :: vectors(3,*)
  integer :: n,i,j,k

  double precision :: a, b, c, ab, ac, bc, tot, cosa, cosb, cosc
!
!  Evaluate the penalty for non-planarity
!  - done by working out the three angles about the central atom
!  (here "n") subtended by the lines to atoms "i", "j", and "k".
!
  a = sqrt((vectors(1,n) - vectors(1,i))**2 + &
           (vectors(2,n) - vectors(2,i))**2 + &
           (vectors(3,n) - vectors(3,i))**2)
  b = sqrt((vectors(1,n) - vectors(1,j))**2 + &
           (vectors(2,n) - vectors(2,j))**2 + &
           (vectors(3,n) - vectors(3,j))**2)
  c = sqrt((vectors(1,n) - vectors(1,k))**2 + &
           (vectors(2,n) - vectors(2,k))**2 + &
           (vectors(3,n) - vectors(3,k))**2)
  ab = sqrt((vectors(1,j) - vectors(1,i))**2 + &
            (vectors(2,j) - vectors(2,i))**2 + &
            (vectors(3,j) - vectors(3,i))**2)
  ac = sqrt((vectors(1,k) - vectors(1,i))**2 + &
            (vectors(2,k) - vectors(2,i))**2 + &
            (vectors(3,k) - vectors(3,i))**2)
  bc = sqrt((vectors(1,j) - vectors(1,k))**2 + &
            (vectors(2,j) - vectors(2,k))**2 + &
            (vectors(3,j) - vectors(3,k))**2)
!
  cosa = dacos((b**2 +c**2 -bc**2)/(2.d0*b*c))
  cosb = dacos((a**2 +c**2 -ac**2)/(2.d0*a*c))
  cosc = dacos((b**2 +a**2 -ab**2)/(2.d0*b*a))
!
!  tot = difference between the sum of the three angles and
!        360 degrees, expressed as radians.
  tot = 4.d0*asin(1.d0) - (cosa + cosb + cosc)
  nsp2_atom_correction = -0.5d0*exp(-10.d0*tot)
  end function nsp2_atom_correction
!
!
!
  double precision function C_triple_bond_C()
!
! Evaluate energy contribution from acetylenic bonds - this is
! a correction to account for the extra stabilization of yne bonds
!
  use common_arrays_C, only : nat, coord, nbonds, ibonds
  use molkst_C, only : numat, method_pm6, method_pm7, method_pm6_org, method_pm8
  implicit none
  integer :: i, j, k
  double precision :: rab, rmin, rmax, param1, param2, sum
!
! C-C double bond length = 1.34 Angstroms
! C-C triple bond length = 1.20 Angstroms
!
    rmin = 1.21d0
    rmax = 1.33d0
    param1 = -5.d0
    param2 = 25.d0
    if ( .not. (method_pm6 .or. method_pm7 .or. method_pm6_org .or. method_pm8)) then
      C_triple_bond_C = 0.d0
      return
    end if
    sum = 0.d0
    do i = 1, numat
      if (nat(i) == 6) then
!
!  Possible triple bond
!
        do k = 1, nbonds(i)
          j = ibonds(k,i)
          if (j > i) cycle
          if(nat(j) == 6) then
            rab = (coord(1,i) - coord(1,j))**2 + (coord(2,i) - coord(2,j))**2 + (coord(3,i) - coord(3,j))**2
            if (rab < rmin**2) sum = sum + 1.d0
            if (rab >= rmin**2 .and. rab < rmax**2) then
              rab = (dsqrt(rab) - rmin) / (rmax - rmin)
              sum = sum + 1.d0 - 10.d0*rab**3 + 15.d0*rab**4 - 6.d0*rab**5 + &
              (param1+rab*param2)*(rab**3 - 3.d0*rab**4 + 3.d0*rab**5 - rab**6)
            end if
          end if
        end do
!
!   Carbon atom "i" is attached to two other atoms, and is attached to carbon atom "j"
!   and the i-j distance indicates that the bond is acetylenic.
!
      end if
    end do
    C_triple_bond_C = sum*12.d0  !  (The value "12" was determined empirically
  end function C_triple_bond_C
  subroutine C_triple_bond_C_deriv(dxyz)
    use common_arrays_C, only : nat, coord, nbonds, ibonds
    use molkst_C, only : numat, method_pm6, method_pm7, method_pm6_org, method_pm8, l123
    implicit none
    integer :: i, j, k, ic, jc
    double precision :: rab, rmin, rmax, param1, param2, drab, dsum, dx, dy, dz
    double precision, intent (inout) ::  dxyz(3, numat*l123)
      rmin = 1.21d0
      rmax = 1.33d0
      param1 = -5.d0
      param2 = 25.d0
      if ( .not. (method_pm6 .or. method_pm7 .or. method_pm6_org .or. method_pm8)) then
        return
      end if
      do i = 1, numat
        if (nat(i) == 6) then
          do k = 1, nbonds(i)
            j = ibonds(k,i)
            if (j > i) cycle
            if(nat(j) == 6) then
              rab = (coord(1,i) - coord(1,j))**2 + (coord(2,i) - coord(2,j))**2 + (coord(3,i) - coord(3,j))**2
              if (rab >= rmin**2 .and. rab < rmax**2) then
                drab = 0.5d0/(dsqrt(rab) * (rmax - rmin))
                rab = (dsqrt(rab) - rmin) / (rmax - rmin)
                dx = 2.d0*(coord(1,i) - coord(1,j))*drab
                dy = 2.d0*(coord(2,i) - coord(2,j))*drab
                dz = 2.d0*(coord(3,i) - coord(3,j))*drab
                dsum = - 10.d0*3.d0*rab**2 + 15.d0*4.d0*rab**3 - 6.d0*5.d0*rab**4 + &
                (param1+rab*param2)*(3.d0*rab**2 - 3.d0*4.d0*rab**3 + 3.d0*5.d0*rab**4 - 6.d0*rab**5) + &
                param2*(rab**3 - 3.d0*rab**4 + 3.d0*rab**5 - rab**6)
!
!  In solids, dxyz holds l123 cell images per atom; use the central-cell image
!
                ic = (i - 1)*l123 + (l123 + 1)/2
                jc = (j - 1)*l123 + (l123 + 1)/2
                dxyz(1, ic) = dxyz(1, ic) + 12.d0*dsum*dx
                dxyz(2, ic) = dxyz(2, ic) + 12.d0*dsum*dy
                dxyz(3, ic) = dxyz(3, ic) + 12.d0*dsum*dz
                dxyz(1, jc) = dxyz(1, jc) - 12.d0*dsum*dx
                dxyz(2, jc) = dxyz(2, jc) - 12.d0*dsum*dy
                dxyz(3, jc) = dxyz(3, jc) - 12.d0*dsum*dz
              end if
            end if
          end do
        end if
      end do
  end subroutine C_triple_bond_C_deriv
!
!
!
   double precision function Si_O_H_Correction()
!
!   If an Si-O-H structure, add in a bending perturbation
!
      use common_arrays_C, only : nat, nbonds, ibonds, coord
!
      use molkst_C, only : numat
!
      implicit none
      integer :: i, j, k, Si, O, H
      double precision :: sum
      double precision, external :: Si_O_H_bond_correction
!
      sum = 0.d0
      do i = 1, numat
        if (nat(i) == 8) then
          O = i
          Si = 0
          H = 0
          do j = 1, nbonds(i)
            k = ibonds(j,i)
            if (nat(k) == 14) Si = k
            if (nat(k) == 1) H = k
          end do
          if (Si /= 0 .and. H /= 0) then
          sum = sum + Si_O_H_bond_correction(coord, Si, O, H)
          end if
        end if
      end do
      Si_O_H_Correction = sum
      return
    end function Si_O_H_Correction
!
!
!
    double precision function Si_O_H_bond_correction(coord, Si, O, H)
      use funcon_C, only : pi
      implicit none
      integer :: Si, O, H
      double precision :: coord(3,*)
      double precision :: r_Si_O, r_O_H, ref_angle, angle
!
!  Assuming that a Si - O - H structure has been identified, now apply a correction.
!  The angle should be 115 degrees
!  Apply a Gaussian when Si - O > 1.7 Angstroms and when O - H > 1.0 Angstroms
!  Gaussian drops to 0.05 when atoms are no longer considered connected
!  = 2.02 A for Si -O, and 1.21 A for O - H
!
        r_Si_O = (coord(1,O) - coord(1,Si))**2 + (coord(2,O) - coord(2,Si))**2 + (coord(3,O) - coord(3,Si))**2 - &
              1.7d0**2
        r_O_H  = (coord(1,O) - coord(1,H ))**2 + (coord(2,O) - coord(2,H ))**2 + (coord(3,O) - coord(3,H ))**2 - &
              1.d0
        ref_angle = 125.d0*pi/180.d0
        call bangle (coord, Si, O, H, angle)
        Si_O_H_bond_correction = 15.d0*(angle - ref_angle)**2*exp(-33.d0*max(0.d0, r_Si_O))*exp(-68.d0*max(0.d0, r_O_H ))
        return
      end function Si_O_H_bond_correction
!
!
!
  subroutine mm_nearest_image(ref, iatom, v, cell)
!
!   Molecular-mechanics corrections in solids.
!
!   On exit, v is the position of the image of atom iatom nearest to atom ref, relative to
!   atom ref in the central cell, and cell holds that image's cell indices.  The search is
!   over the same cells, in the same order, as in dihed, so the dihedral of the H-N-C=O
!   correction uses these images too.  For a molecule, v = coord(:,iatom) - coord(:,ref)
!   and cell = 0.
!
    use common_arrays_C, only : coord, tvec
    use molkst_C, only : id, l11, l21, l31
    implicit none
    integer, intent (in) :: ref, iatom
    double precision, intent (out) :: v(3)
    integer, intent (out) :: cell(3)
    integer :: ik, jk, kl
    double precision :: w(3), r2, rmin
    v = coord(:,iatom) - coord(:,ref)
    cell = 0
    if (id == 0) return
    rmin = 1.d30
    do ik = -l11, l11
      do jk = -l21, l21
        do kl = -l31, l31
          w = coord(:,iatom) - coord(:,ref) + tvec(:,1)*ik + tvec(:,2)*jk + tvec(:,3)*kl
          r2 = w(1)**2 + w(2)**2 + w(3)**2
          if (r2 < rmin) then
            rmin = r2
            v = w
            cell = (/ik, jk, kl/)
          end if
        end do
      end do
    end do
  end subroutine mm_nearest_image
!
!
!
  subroutine mm_add_image_gradient(dxyz, iatom, cell, g)
!
!   Add g, the derivative of the energy with respect to the position of the image "cell" of
!   atom iatom, to dxyz.  dxyz is laid out as dxyz(3, numat*l123): the image (a,b,c) of atom
!   iatom is in slot l123*(iatom - 1) + ((a + l1u)*(2*l2u + 1) + (b + l2u))*(2*l3u + 1) + c + l3u + 1,
!   the central cell is (a,b,c) = 0.  The gradient with respect to the translation vectors
!   comes from the slots, so a term contributes to it only if its atoms are in different
!   cells.  For a molecule, l123 = 1 and the slot is iatom.
!
    use molkst_C, only : numat, l1u, l2u, l3u, l123
    implicit none
    integer, intent (in) :: iatom, cell(3)
    double precision, intent (in) :: g(3)
    double precision, intent (inout) :: dxyz(3, numat*l123)
    integer :: islot
    islot = l123*(iatom - 1) + ((cell(1) + l1u)*(2*l2u + 1) + (cell(2) + l2u))*(2*l3u + 1) &
      + cell(3) + l3u + 1
    dxyz(:,islot) = dxyz(:,islot) + g
  end subroutine mm_add_image_gradient
!
!
!
  subroutine nsp2_center(n, v, cell)
!
!   Positions, relative to nitrogen atom n, of n (v(:,1)) and of the images of its three
!   ligands ibonds(1:3,n) nearest to it (v(:,2:4)), with their cell indices.
!
    use common_arrays_C, only : ibonds
    implicit none
    integer, intent (in) :: n
    double precision, intent (out) :: v(3,4)
    integer, intent (out) :: cell(3,4)
    integer :: j
    v(:,1) = 0.d0
    cell(:,1) = 0
    do j = 1, 3
      call mm_nearest_image(n, ibonds(j,n), v(:,j+1), cell(:,j+1))
    end do
  end subroutine nsp2_center
!
!
!
  subroutine nsp2_correction_deriv(dxyz)
!
!   Derivative of nsp2_correction: the same nitrogen atoms, ligands and images.
!   dxyz(3, numat*l123) is in kcal/mol/Angstrom.
!
    use common_arrays_C, only : nat, nbonds, ibonds
    use molkst_C, only : numat, l123
    implicit none
    double precision, intent (inout) :: dxyz(3, numat*l123)
    integer :: i, j, k, nh, atoms(4), cell(3,4)
    double precision :: v(3,4), g(3), e_minus, e_plus
    double precision, parameter :: del = 1.d-6
    double precision, external :: nsp2_atom_correction
    do i = 1, numat
      if (nat(i) /= 7 .or. nbonds(i) /= 3) cycle
      nh = 0
      do j = 1, 3
        if (nat(ibonds(j,i)) == 1) nh = nh + 1
      end do
      if (nh >= 2) cycle
      call nsp2_center(i, v, cell)
      atoms(1) = i
      atoms(2:4) = ibonds(1:3,i)
      do j = 1, 4
        do k = 1, 3
          v(k,j) = v(k,j) - del
          e_minus = nsp2_atom_correction(v, 1, 2, 3, 4)
          v(k,j) = v(k,j) + 2.d0*del
          e_plus = nsp2_atom_correction(v, 1, 2, 3, 4)
          v(k,j) = v(k,j) - del
          g(k) = (e_plus - e_minus)/(2.d0*del)
        end do
        call mm_add_image_gradient(dxyz, atoms(j), cell(:,j), g)
      end do
    end do
  end subroutine nsp2_correction_deriv
!
!
!
  subroutine nhco_correction_deriv(dxyz)
!
!   Derivative of the molecular-mechanics correction to the X-N-C=O torsion,
!   sum of htype*sin(angle)**2 over the nnhco dihedrals nhco(1:4,i) (see setup_nhco, compfg).
!   dihed measures the dihedral with the images of atoms nhco(1,i), nhco(2,i) and nhco(4,i)
!   nearest to the nitrogen, nhco(3,i); the gradient goes to those images.
!   dxyz(3, numat*l123) is in kcal/mol/Angstrom.
!
    use molkst_C, only : numat, l123
    use molmec_C, only : nnhco, nhco, htype
    implicit none
    double precision, intent (inout) :: dxyz(3, numat*l123)
    integer :: i, j, k, cell(3,4)
    double precision :: v(3,4), g(3), angle, e_minus, e_plus
    double precision, parameter :: del = 1.d-6
    do i = 1, nnhco
      do j = 1, 4
        call mm_nearest_image(nhco(3,i), nhco(j,i), v(:,j), cell(:,j))
      end do
      do j = 1, 4
        do k = 1, 3
          v(k,j) = v(k,j) - del
          call dihed (v, 1, 2, 3, 4, angle)
          e_minus = htype*sin(angle)**2
          v(k,j) = v(k,j) + 2.d0*del
          call dihed (v, 1, 2, 3, 4, angle)
          e_plus = htype*sin(angle)**2
          v(k,j) = v(k,j) - del
          g(k) = (e_plus - e_minus)/(2.d0*del)
        end do
        call mm_add_image_gradient(dxyz, nhco(j,i), cell(:,j), g)
      end do
    end do
  end subroutine nhco_correction_deriv

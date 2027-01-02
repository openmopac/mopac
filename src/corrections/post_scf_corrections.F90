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


subroutine post_scf_corrections(correction, l_grad)
!
!    Add dispersion, hydrogen bonding, extra H-H repulsion, and other energies to
!    improve intermolecular interaction geometries and energies.
!
!    With KPOINTS, the corrections are those of the supercell that the k-point mesh stands for,
!    per unit cell: the corrections take each pair of atoms once, at its nearest image, so in the
!    small unit cell itself most of the dispersion energy, and some hydrogen bonds, would be missing.
!
  use kpoints_C, only : l_kpts, nkp
  implicit none
  double precision, intent(out) ::  correction
  logical, intent (in) :: l_grad
  if (l_kpts .and. maxval(nkp) > 1) then
    call post_scf_corrections_kpoints(correction, l_grad)
  else
    call post_scf_terms(correction, l_grad)
  end if
end subroutine post_scf_corrections


subroutine post_scf_corrections_kpoints(correction, l_grad)
!
!  Replace the unit cell by its nkp(1) x nkp(2) x nkp(3) supercell, evaluate the corrections, put
!  the unit cell back, and divide by the number of unit cells.
!
  use kpoints_C, only : nkp
  use molkst_C, only : numat, l1u, l2u, l3u, l11, l21, l31, l123, numcal, pdb_label, moperr, &
    E_disp, E_hb, E_hh, N_Hbonds, cutofp
  use common_arrays_C, only : coord, nat, tvec, dxyz, nbonds, ibonds
  use atomradii_C, only : radius
  implicit none
  double precision, intent(out) ::  correction
  logical, intent (in) :: l_grad
  integer, save :: icalcn = -1
  integer, allocatable, save :: nbonds_s(:), ibonds_s(:,:)   ! bonds in the supercell, found once per calculation
  integer :: n, nc, ncell, i, k, l, ia, ja, c(3), t(3), s(3), luc(3), lus(3), ls1(3), icuc, ie(3)
  integer, allocatable :: nat_u(:), nbonds_u(:), ibonds_u(:,:)
  logical :: pdb_u
  double precision, allocatable :: coord_u(:,:), dxyz_u(:), dxyz_s(:), radius_u(:)
  double precision :: tvec_u(3,3), rec(3,3), vol, x, lo, hi, g(3)
  n = numat
  nc = product(nkp)
  luc = [l1u, l2u, l3u]
  ls1 = [l11, l21, l31]
  ncell = l123
  tvec_u = tvec
  pdb_u = pdb_label
!
!  Image ranges of the supercell, as in setcup
!
  do k = 1, 3
    i = mod(k, 3) + 1
    l = mod(i, 3) + 1
    rec(1,k) = tvec(2,i)*tvec(3,l) - tvec(3,i)*tvec(2,l)
    rec(2,k) = tvec(3,i)*tvec(1,l) - tvec(1,i)*tvec(3,l)
    rec(3,k) = tvec(1,i)*tvec(2,l) - tvec(2,i)*tvec(1,l)
  end do
  vol = dot_product(rec(:,1), tvec(:,1))
  rec = rec/vol
  do k = 1, 3
    lo = huge(1.d0)
    hi = -huge(1.d0)
    do i = 1, n
      x = dot_product(rec(:,k), coord(:,i))
      lo = min(lo, x)
      hi = max(hi, x)
    end do
    lus(k) = ceiling((sqrt(sum(rec(:,k)**2))*cutofp + hi - lo + nkp(k) - 1)/nkp(k))
  end do
!
!  Put the supercell in place of the unit cell.  Atom i of unit cell c is atom (c - 1)*n + i.
!
  call move_alloc (coord, coord_u)
  call move_alloc (nat, nat_u)
  call move_alloc (nbonds, nbonds_u)
  call move_alloc (ibonds, ibonds_u)
  if (allocated(dxyz)) call move_alloc (dxyz, dxyz_u)
  allocate (coord(3,n*nc), nat(n*nc), nbonds(n*nc), ibonds(size(ibonds_u, 1),n*nc))
  do i = 1, nc
    t = [mod(i - 1, nkp(1)), mod((i - 1)/nkp(1), nkp(2)), (i - 1)/(nkp(1)*nkp(2))]
    do ia = 1, n
      ja = (i - 1)*n + ia
      nat(ja) = nat_u(ia)
      coord(:,ja) = coord_u(:,ia) + matmul(tvec_u, dble(t))
    end do
  end do
  do k = 1, 3
    tvec(:,k) = tvec_u(:,k)*nkp(k)
  end do
  numat = n*nc
  l1u = lus(1)
  l2u = lus(2)
  l3u = lus(3)
  l11 = min(l1u, 1)
  l21 = min(l2u, 1)
  l31 = min(l3u, 1)
  l123 = product(2*lus + 1)
  if (l_grad) then
    allocate (dxyz(3*numat*l123))
    dxyz = 0.d0
  end if
  if (icalcn /= numcal) then
    icalcn = numcal
    pdb_label = .false.
    if (allocated(radius)) call move_alloc (radius, radius_u)
    call set_up_dentate ()
    if (allocated(radius)) deallocate (radius)
    if (allocated(radius_u)) call move_alloc (radius_u, radius)
    pdb_label = pdb_u
    nbonds_s = nbonds
    ibonds_s = ibonds
  else
    nbonds = nbonds_s
    ibonds = ibonds_s
  end if
  call post_scf_terms (correction, l_grad)
!
!  Put the unit cell back
!
  if (allocated(dxyz)) call move_alloc (dxyz, dxyz_s)
  call move_alloc (coord_u, coord)
  call move_alloc (nat_u, nat)
  call move_alloc (nbonds_u, nbonds)
  call move_alloc (ibonds_u, ibonds)
  if (allocated(dxyz_u)) call move_alloc (dxyz_u, dxyz)
  tvec = tvec_u
  numat = n
  l1u = luc(1)
  l2u = luc(2)
  l3u = luc(3)
  l11 = ls1(1)
  l21 = ls1(2)
  l31 = ls1(3)
  l = l123
  l123 = ncell
  correction = correction/nc
  E_disp = E_disp/nc
  E_hb = E_hb/nc
  E_hh = E_hh/nc
  N_Hbonds = nint(dble(N_Hbonds)/nc)
  if (moperr .or. .not. l_grad) return
!
!  The gradient.  An atom in unit cell c (relative to the central one) is at x + tvec*c, so its gradient g
!  adds g to the gradient of x and c(k)*g to that of tvec(:,k).  Those cells can be outside the range of the
!  images in dxyz; the same sums are had from the central cell and its three neighbors (1,0,0), (0,1,0) and
!  (0,0,1), with the weights 1 - c(1) - c(2) - c(3), c(1), c(2) and c(3).
!
  icuc = (l123 + 1)/2
  ie = [(2*l2u + 1)*(2*l3u + 1), 2*l3u + 1, 1]
  do i = 1, nc
    t = [mod(i - 1, nkp(1)), mod((i - 1)/nkp(1), nkp(2)), (i - 1)/(nkp(1)*nkp(2))]
    do ia = 1, n
      do k = 1, l
        ja = 3*(l*((i - 1)*n + ia - 1) + k - 1)
        g = dxyz_s(ja + 1:ja + 3)/nc
        if (all(g == 0.d0)) cycle
        s = [(k - 1)/((2*lus(2) + 1)*(2*lus(3) + 1)), mod((k - 1)/(2*lus(3) + 1), 2*lus(2) + 1), &
          mod(k - 1, 2*lus(3) + 1)] - lus
        c = t + nkp*s
        ja = 3*(l123*(ia - 1) + icuc - 1)
        dxyz(ja + 1:ja + 3) = dxyz(ja + 1:ja + 3) + (1 - sum(c))*g
        dxyz(ja + 3*ie(1) + 1:ja + 3*ie(1) + 3) = dxyz(ja + 3*ie(1) + 1:ja + 3*ie(1) + 3) + c(1)*g
        dxyz(ja + 3*ie(2) + 1:ja + 3*ie(2) + 3) = dxyz(ja + 3*ie(2) + 1:ja + 3*ie(2) + 3) + c(2)*g
        dxyz(ja + 3*ie(3) + 1:ja + 3*ie(3) + 3) = dxyz(ja + 3*ie(3) + 1:ja + 3*ie(3) + 3) + c(3)*g
      end do
    end do
  end do
end subroutine post_scf_corrections_kpoints


subroutine post_scf_terms(correction, l_grad)
!
!    The corrections for the atoms and cell in common_arrays_C and molkst_C
!
  use molkst_C, only : keywrd, E_disp, E_hb, E_hh, method_pm7, P_Hbonds, &
    method_pm6_dh_plus, method_pm6_dh2, method_pm6_d3h4, method_pm6_dh2x, method_pm6_d3h4x, &
    method_pm6_d3, method_pm6_d3_not_h4, method_pm7_hh, method_pm7_minus, method_pm6_org, method_PM8
  use common_arrays_C, only: dxyz
  use kpoints_C, only : l_kpts
  implicit none
  double precision, intent(out) ::  correction
  logical, intent (in) :: l_grad
!
! Local variables
!
  logical ::  prt
  double precision, external :: & !                  Original references
                          !
  energy_corr_hh_rep,   & ! Rezac J., Hobza P., "Advanced Corrections of Hydrogen Bonding and
                          ! Dispersion for Semiempirical Quantum Mechanical Methods", J. Chem.
                          ! Theory and Comp 8, 141-151 (2012).
                          !
                          !
  PM6_DH_Dispersion,    & ! S. Grimme, "Accurate description of van der Waals complexes by
                          ! density functional theory including empirical corrections."
                          ! J Comput Chem. 2004 Sep;25(12):1463-73.
                          !
  dftd3,                & ! Grimme S., Antony J., Ehrlich S., Krieg H., "A consistent and accurate
                          ! ab initio parametrization of density functional dispersion correction
                          ! (DFT-D) for the 94 elements H-Pu", J. Chem. Phys. 132, 154104:154104
                          ! (2010).
                          !
  disp_DnX,             & ! (DH2X) Rezac and Hobza's correction: "A halogen-bonding correction
                          ! for the semiempirical PM6 method" Chem. Phys. Lett. 506 286-289 (2011)
                          !
                          ! (D3H4X) Rezac J., Hobza P., "Advanced Corrections of Hydrogen Bonding
                          ! and Dispersion for Semiempirical Quantum Mechanical Methods", J. Chem.
                          ! Theory and Comp 8, 141-151 (2012)
                          !
  Hydrogen_bond_corrections !(DH2) Korth M., Pitonak M., Rezac J., Hobza P., "A Transferable
                          ! H-bonding Correction for Semiempirical Quantum-Chemical Methods",
                          ! J. Chem. Theory and Computation 6, 344-352 (2010).
                          !
                          ! (DH+) Korth M., "Third-Generation Hydrogen-Bonding Corrections for
                          ! Semiempirical QM Methods and Force Fields", J. Chem. Theory Comput.
                          ! 6, 3808-3816 (2010).
!
! PM6-D3H4X: Brahmkshatriya, P. S.; Dobes, P.; Fanfrlik, J.; Rezac, J.; Paruch, K.; Bronowska,
! A.; Lepsik, M.; Hobza, P. "Quantum Mechanical Scoring: Structural and Energetic Insights into
! Cyclin-Dependent Kinase 2 Inhibition by Pyrazolo[1,5-a]pyrimidines" Curr. Comput.-Aid. Drug.
! 2013 , 9 (1), 118�129.
!
  prt = (index(keywrd," 0SCF ") + index(keywrd," PRT ") /= 0 .and. index(keywrd," DISP") /= 0)
  if (l_kpts) prt = .false.
  correction = 0.d0
  E_hb       = 0.d0
  E_hh       = 0.d0
  E_disp     = 0.d0
  P_Hbonds   = 0
  if (.not. allocated(dxyz)) allocate (dxyz(1))
!
! All the hydrogen-bond corrections are in Hydrogen_bond_corrections
!
  if (method_pm6_d3h4x) then
    correction = correction + dftd3(l_grad, dxyz)
    correction = correction + Hydrogen_bond_corrections(l_grad, prt)
    correction = correction + energy_corr_hh_rep(l_grad, dxyz)
    correction = correction + disp_DnX(l_grad)
  else if (method_pm6_d3h4) then
    correction = correction + dftd3(l_grad, dxyz)
    correction = correction + Hydrogen_bond_corrections(l_grad, prt)
    correction = correction + energy_corr_hh_rep(l_grad, dxyz)
  else if (method_pm6_d3_not_h4) then
    correction = correction + dftd3(l_grad, dxyz)
    correction = correction + energy_corr_hh_rep(l_grad, dxyz)
  else if (method_pm6_d3) then
    correction = correction + dftd3(l_grad, dxyz)
  else if (method_pm6_dh_plus) then
    correction = correction + PM6_DH_Dispersion(l_grad)
    correction = correction + Hydrogen_bond_corrections(l_grad, prt)
  else if (method_pm6_dh2) then
!
! Hydrogen_bond_corrections uses partial atomic charges if method_pm6_dh2 .or. method_pm6_dh2x
!
    correction = correction + PM6_DH_Dispersion(l_grad)
    correction = correction + Hydrogen_bond_corrections(l_grad, prt)
  else if (method_pm6_dh2x) then
    correction = correction + PM6_DH_Dispersion(l_grad)
    correction = correction + Hydrogen_bond_corrections(l_grad, prt)
    correction = correction + disp_DnX(l_grad)
  else if (method_pm7_hh) then
    correction = correction + energy_corr_hh_rep(l_grad, dxyz)
    correction = correction + PM6_DH_Dispersion(l_grad)
    correction = correction + Hydrogen_bond_corrections(l_grad, prt)
  else if (method_pm7_minus) then
    return
  else if (method_pm6_org) then
    if (l_grad) then
      call times_mark (" Before D3 grad")
    else
      call times_mark (" Before D3 energy")
    end if
    correction = correction + dftd3(l_grad, dxyz)
    if (l_grad) then
      call times_mark (" After D3 grad")
    else
      call times_mark (" After D3 energy")
    end if
    correction = correction + Hydrogen_bond_corrections(l_grad, prt)
    if (l_grad) then
      call times_mark (" After H4 grad")
    else
      call times_mark (" After H4 energy")
    end if
    correction = correction + energy_corr_hh_rep(l_grad, dxyz)
    if (l_grad) then
      call times_mark (" After HH rep grad")
    else
      call times_mark (" After HH rep energy")
    end if
  else if (method_pm8) then
    correction = correction + dftd3(l_grad, dxyz)
    correction = correction + Hydrogen_bond_corrections(l_grad, prt)
    correction = correction + energy_corr_hh_rep(l_grad, dxyz)
  else if (method_pm7) then
    correction = correction + PM6_DH_Dispersion(l_grad)
    correction = correction + Hydrogen_bond_corrections(l_grad, prt)
  end if
  if (index(keywrd, " SILENT") == 0) then
    if (prt .and. P_Hbonds > 0) call print_post_scf_corrections
  end if
  return
end subroutine post_scf_terms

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

module pm6_dh_params_C
!
!  Parameters of the PM7 and PM6-DH dispersion term, for H to Rn (0: no parameters)
!
  implicit none
  double precision, save :: C(86), R(86), N(86)

! C6 parameters (J.nm^6/mol)
  data C/ &
    0.16D0, 0.084D0,0.00D0, 0.00D0, 5.79D0, 1.65D0, 1.11D0, 0.70D0,   &  !  H He Li Be  B  C  N  O
    0.57D0, 0.45D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 3.25D0, 5.79D0,   &  !  F Ne Na Mg Al Si  P  S
    5.97D0, 3.71D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0,   &  ! Cl Ar  K Ca Sc Ti  V Cr
    0.00D0, 0.00D0, 0.04D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0,   &  ! Mn Fe Co Ni Cu Zn Ga Ge
    0.00D0, 0.00D0,11.60D0, 4.47D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0,   &  ! As Se Br Kr Rb Sr  Y Zr
    0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0,   &  ! Nb Mo Tc Ru Rh Pd Ag Cd
    0.00D0, 0.00D0, 0.00D0, 0.00D0,25.80D0,16.50D0, 0.00D0, 0.00D0,   &  ! In Sn Sb Te  I Xe Cs Ba
    0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0,   &  ! La Ce Pr Nd Pm Sm Eu Gd
    0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0,   &  ! Tb Dy Ho Er Tm Yb Lu Hf
    0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0,   &  ! Ta  W Re Os Ir Pt Au Hg
    0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0/                      ! Tl Pb Bi Po At Rn

! R0 parameters (pm)
  data R/ &
    156.d0,  140.d0,  000.d0,  000.d0,  180.d0,  170.d0,  155.d0,  152.d0,   &  !  H He Li Be  B  C  N  O
    147.d0,  154.d0,  000.d0,  000.d0,  000.d0,  000.d0,  180.d0,  180.d0,   &  !  F Ne Na Mg Al Si  P  S
    175.d0,  188.d0,  000.d0,  000.d0,  000.d0,  000.d0,  000.d0,  000.d0,   &  ! Cl Ar  K Ca Sc Ti  V Cr
    000.d0,  000.d0,  140.d0,  000.d0,  000.d0,  000.d0,  000.d0,  000.d0,   &  ! Mn Fe Co Ni Cu Zn Ga Ge
    000.d0,  000.d0,  185.d0,  202.d0,  000.d0,  000.d0,  000.d0,  000.d0,   &  ! As Se Br Kr Rb Sr  Y Zr
    000.d0,  000.d0,  000.d0,  000.d0,  000.d0,  000.d0,  000.d0,  000.d0,   &  ! Nb Mo Tc Ru Rh Pd Ag Cd
    000.d0,  000.d0,  000.d0,  000.d0,  198.d0,  216.d0,  000.d0,  000.d0,   &  ! In Sn Sb Te  I Xe Cs Ba
    000.d0,  000.d0,  000.d0,  000.d0,  000.d0,  000.d0,  000.d0,  000.d0,   &  ! La Ce Pr Nd Pm Sm Eu Gd
    000.d0,  000.d0,  000.d0,  000.d0,  000.d0,  000.d0,  000.d0,  000.d0,   &  ! Tb Dy Ho Er Tm Yb Lu Hf
    000.d0,  000.d0,  000.d0,  000.d0,  000.d0,  000.d0,  000.d0,  000.d0,   &  ! Ta  W Re Os Ir Pt Au Hg
    000.d0,  000.d0,  000.d0,  000.d0,  000.d0,  000.d0/                        ! Tl Pb Bi Po At Rn

! Neff (electrons) - Slater-Kirkwood effective number of electrons
  data N/ &
    0.80D0, 1.42D0, 0.00D0, 0.00D0, 2.16D0, 2.50D0, 2.82D0, 3.15D0,   &  !  H He Li Be  B  C  N  O
    3.48D0, 3.81D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 4.50D0, 4.80D0,   &  !  F Ne Na Mg Al Si  P  S
    5.10D0, 5.40D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0,   &  ! Cl Ar  K Ca Sc Ti  V Cr
    0.00D0, 0.00D0, 2.90D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0,   &  ! Mn Fe Co Ni Cu Zn Ga Ge
    0.00D0, 0.00D0, 6.00D0, 6.30D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0,   &  ! As Se Br Kr Rb Sr  Y Zr
    0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0,   &  ! Nb Mo Tc Ru Rh Pd Ag Cd
    0.00D0, 0.00D0, 0.00D0, 0.00D0, 6.95D0, 7.25D0, 0.00D0, 0.00D0,   &  ! In Sn Sb Te  I Xe Cs Ba
    0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0,   &  ! La Ce Pr Nd Pm Sm Eu Gd
    0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0,   &  ! Tb Dy Ho Er Tm Yb Lu Hf
    0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0,   &  ! Ta  W Re Os Ir Pt Au Hg
    0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0, 0.00D0/                      ! Tl Pb Bi Po At Rn
end module pm6_dh_params_C

double precision function PM6_DH_Dispersion(l_grad)
!$ use omp_lib
  use molkst_C, only : numat, E_disp, method_PM7, l123, id
  use common_arrays_C, only: coord, dxyz
  use molkst_C, only: omp_paths
  implicit none
  logical, intent (in) :: l_grad
  interface
    double precision function PM6_DH_Disp(set_a, nsa, l_grad_solid, xk, cp)
      integer :: set_a, nsa
      logical :: l_grad_solid
      double precision, optional, intent (in) :: xk(3), cp(:,:)
    end function PM6_DH_Disp
  end interface
  double precision, allocatable :: cpert(:,:), erow(:)
  double precision :: xk(3)
  integer :: nt
!
!  Local
!
  double precision :: sum, sum1, sum2, delta = 1.d-5
  integer :: i, k
  nt = 1
!$ nt = omp_get_max_threads()
  if (id /= 0 .and. method_PM7) then
    call PM7_disp_solid(l_grad, E_disp)
    PM6_DH_Dispersion = E_disp
    return
  end if
!
!  In solids, the gradient is analytic and is added to dxyz, atom by atom and image by image,
!  while the energy is evaluated.  That gives the derivatives with respect to the translation vectors.
!
  if (l_grad .and. id /= 0) then
    E_disp = PM6_DH_Disp(0, numat, .true.)
  else if (omp_paths .and. method_PM7) then     ! molecules only
!
!  OpenMP: row ii holds the pairs (ii, j > ii); rows are added in atom order, so
!  the result does not depend on the number of threads.  (PM7 only: there the
!  missing-parameter warnings, which need the serial call, never apply.)
!
    allocate (erow(numat))
!$omp parallel do schedule(dynamic, 16) private(k)
    do k = 1, numat
      erow(k) = PM6_DH_Disp(k, -1, .false., coord(:,k), coord)
    end do
!$omp end parallel do
    E_disp = 0.d0
    do k = 1, numat
      E_disp = E_disp + erow(k)
    end do
    deallocate (erow)
  else
    E_disp = PM6_DH_Disp(0, numat, .false.)
  end if
  PM6_DH_Dispersion = E_disp
  if (l_grad .and. id == 0 .and. omp_paths) then
!
!  OpenMP version of the loop below.  The serial loop moves coord(i,k) by +delta
!  and back by -delta; because (x + delta) - delta need not equal x, every atom
!  is left moved by up to one rounding step, and the sums for atom k see atoms
!  1..k-1 already moved.  cpert holds those moved coordinates, so each thread
!  can do atom k on its own, with the same numbers as the serial loop.
!
    allocate (cpert(3, numat))
    do k = 1, numat
      do i = 1, 3
        cpert(i,k) = coord(i,k) + delta
        cpert(i,k) = cpert(i,k) - delta
      end do
    end do
!$omp parallel do schedule(dynamic, 16) private(k, i, xk, sum, sum1, sum2)
    do k = 1, numat
      xk = coord(:,k)
      sum2 = PM6_DH_Disp(k, 1, .false., xk, cpert)
      do i = 1, 3
        xk(i) = xk(i) + delta
        sum = PM6_DH_Disp(k, 1, .false., xk, cpert)
        sum1 = (sum2 - sum)/delta
        if (Abs(sum1) < 50.d0) then
          dxyz(((k - 1)*l123 + (l123 + 1)/2 - 1)*3 + i) = dxyz(((k - 1)*l123 + (l123 + 1)/2 - 1)*3 + i) - sum1
        end if
        xk(i) = xk(i) - delta
      end do
    end do
!$omp end parallel do
    coord(:, :numat) = cpert
    deallocate (cpert)
  else if (l_grad .and. id == 0) then
!
!   Dispersion contribution is small, so only calculate the CUC.
!
    do k = 1, numat
      sum2 = PM6_DH_Disp(k, 1, .false.)
      do i = 1, 3
        coord(i,k) = coord(i,k) + delta
        sum = PM6_DH_Disp(k, 1, .false.)
        sum1 = (sum2 - sum)/delta
        if (Abs(sum1) < 50.d0) then
          dxyz(((k - 1)*l123 + (l123 + 1)/2 - 1)*3 + i) = dxyz(((k - 1)*l123 + (l123 + 1)/2 - 1)*3 + i) - sum1
        end if
        coord(i,k) = coord(i,k) - delta
      end do
    end do
  end if
  return
end function PM6_DH_Dispersion

subroutine PM7_disp_solid(l_grad, E_disp)
!
!  PM7 dispersion energy of a solid, layer or polymer and, if l_grad, its gradient, added to dxyz.
!
!  In these systems only distances below disp_limit count, so the atoms near each atom are taken from a
!  grid and the time is proportional to the number of atoms.  Each thread works out everything that belongs
!  to the atom it has: the energy of the pairs (a, b > a), and the gradient in the slots of dxyz of atom a.
!  Every pair is therefore done twice for the gradient, but no two threads write to the same place, and the
!  terms of each slot are added in the order of the double loop over atoms, b = 1, 2, ...  The result
!  does not depend on the number of threads.
!
  use molkst_C, only : numat, l11, l21, l31
  use atom_grid_C, only : grid_init, grid_near_ts, grid_free
  implicit none
  logical, intent (in) :: l_grad
  double precision, intent (out) :: E_disp
  double precision, parameter :: disp_limit = 6.5d0
  integer :: a, k, nc, first
  integer, allocatable :: cand(:), mk(:)
  double precision, allocatable :: erow(:)
  double precision, external :: PM7_disp_pair
!
!  A margin, as the grid adds the translations in a different order
!
  call grid_init (disp_limit + 1.d-6, l11, l21, l31)
  allocate (erow(numat))
!$omp parallel private(a, k, nc, first, cand, mk)
  allocate (cand(numat), mk(numat))
  mk = 0
!$omp do schedule(dynamic, 16)
  do a = 1, numat
    erow(a) = 0.d0
    first = a + 1
    if (l_grad) first = 1
    call grid_near_ts (a, first, numat, cand, nc, mk)
    do k = 1, nc
      if (cand(k) < a) then
        erow(a) = erow(a) + PM7_disp_pair(cand(k), a, 2, disp_limit)
      else if (cand(k) > a) then
        if (l_grad) then
          erow(a) = erow(a) - PM7_disp_pair(a, cand(k), 1, disp_limit)
        else
          erow(a) = erow(a) - PM7_disp_pair(a, cand(k), 0, disp_limit)
        end if
      end if
    end do
  end do
!$omp end do
  deallocate (cand, mk)
!$omp end parallel
  call grid_free ()
  E_disp = 0.d0
  do a = 1, numat
    E_disp = E_disp + erow(a)
  end do
  deallocate (erow)
end subroutine PM7_disp_solid

double precision function PM7_disp_pair(i, j, side, disp_limit)
!
!  PM7 dispersion between atom i and atom j > i and its images, in a solid: minus the energy, in kcal/mol.
!  side = 0: energy only.  side = 1: also add the gradient of atom i, in the central cell, to dxyz.
!  side = 2: only add the gradient of atom j, in the images, to dxyz (the function is then 0).
!
  use common_arrays_C, only : nat, nbonds, tvec, coord, dxyz
  use molkst_C, only : l11, l21, l31, l1u, l2u, l3u, l123
  use pm6_dh_params_C, only : C, R, N
  implicit none
  integer, intent (in) :: i, j, side
  double precision, intent (in) :: disp_limit
  double precision, parameter :: alpha = 15.450118D0, s = 1.226593D0, cscale = 2.286419D0
  double precision :: C6i, C6j, C6, R0, V_ab(3), Rij, damp, fcut, dfcut, ddamp, dE_dR, g(3), sum
  integer :: ni, nj, i1, j1, k1, slot
  PM7_disp_pair = 0.d0
  ni = nat(i)
  nj = nat(j)
  if (ni > 86 .or. nj > 86) return
  if (R(ni) == 0.d0 .or. C(ni) == 0.d0 .or. N(ni) == 0.d0) return
  if (R(nj) == 0.d0 .or. C(nj) == 0.d0 .or. N(nj) == 0.d0) return
  C6i = C(ni)
  if (ni == 6 .and. nbonds(i) == 4) C6i = 0.95d0
  C6j = C(nj)
  if (nj == 6 .and. nbonds(j) == 4) C6j = 0.95d0
  C6 = 2.d0*(C6i**2*C6j**2*N(ni)*N(nj))**(1.d0/3.d0)/((C6i*N(nj)**2)**(1.d0/3.d0) + &
    (C6j*N(ni)**2)**(1.d0/3.d0))
  R0 = (R(ni)**3+R(nj)**3)/(R(ni)**2+R(nj)**2) /1000.d0*2.d0    ! pm to nm
  sum = 0.d0
  do i1 = -l11, l11
    do j1 = -l21, l21
      do k1 = -l31, l31
        V_ab = coord(:,i) - coord(:,j) + tvec(:,1)*i1 + tvec(:,2)*j1 + tvec(:,3)*k1
        Rij = sqrt(V_ab(1)**2 + V_ab(2)**2 + V_ab(3)**2)*0.1d0
        if (Rij*10.d0 >= disp_limit) cycle
        damp = 1.d0 / (1.d0 + exp(-alpha * (Rij/(s*R0) - 1.d0)))
!
!  The damping function *(1.d0 - exp(-(Rij*10.d0 - disp_limit)**2)) is used in solids because the number
!  of atoms increases as Rij**2.  This makes long-range interactions (6 Angstroms to infinity) more important.
!  In molecules, there is no equivalent increase.
!
        fcut = 1.d0 - exp(-(Rij*10.d0 - disp_limit)**2)
        sum = sum + C6/Rij**6*damp/(1000.d0*4.184d0)*fcut
        if (side == 0) cycle
!
!  Gradient of -cscale*(the term above).  V_ab = (atom i) - (atom j) + T, with T the translation
!  (i1, j1, k1), so atom i is in the central cell and atom j is in image -(i1, j1, k1).
!  Rij is in nm and V_ab in Angstroms, so dRij/dV_ab = 0.01*V_ab/Rij.
!
        dfcut = 20.d0*(Rij*10.d0 - disp_limit)*exp(-(Rij*10.d0 - disp_limit)**2)
        ddamp = damp*(1.d0 - damp)*alpha/(s*R0)
        dE_dR = C6/(1000.d0*4.184d0)*(-6.d0/Rij**7*damp*fcut + ddamp*fcut/Rij**6 + &
          damp*dfcut/Rij**6)
        g = -cscale*dE_dR*0.01d0*V_ab/Rij
        if (side == 1) then
          slot = (i - 1)*l123 + (l123 + 1)/2
          dxyz((slot - 1)*3 + 1:(slot - 1)*3 + 3) = dxyz((slot - 1)*3 + 1:(slot - 1)*3 + 3) + g
        else
          slot = (j - 1)*l123 + (l3u - k1) + (2*l3u + 1)*(l2u - j1 + (2*l2u + 1)*(l1u - i1)) + 1
          dxyz((slot - 1)*3 + 1:(slot - 1)*3 + 3) = dxyz((slot - 1)*3 + 1:(slot - 1)*3 + 3) - g
        end if
      end do
    end do
  end do
  if (side /= 2) PM7_disp_pair = sum*cscale
end function PM7_disp_pair

double precision function PM6_DH_Disp(set_a, nsa, l_grad_solid, xk, cp)
!
!  Based on materials provided by Jan Rezak, as described in:
!
!  "A Transferable H-bonding Correction For Semiempirical Quantum-Chemical Methods"
!  Martin Korth, Michal Pitonak, Jan Rezac and Pavel Hobza,
!
!  J Chem Theory and Computation 6:344-352 (2010)
!
  use common_arrays_C, only: nat, nbonds, tvec, coord, dxyz
  use molkst_C, only : Rij => Rab, method_PM7, numcal, line, id, l11, l21, l31, numat, &
    l1u, l2u, l3u, l123
  use chanel_C, only : iw
  use elemts_C, only : atom_names
  use pm6_dh_params_C, only : C, R, N
  implicit none
  integer :: nsa
  integer :: set_a
!
!  xk, cp (OpenMP only): atom set_a is at xk; atoms j < set_a are at cp(:,j),
!  the others at coord(:,j).  With nsa = 1 this is one atom's sum for the
!  finite-difference gradient; with nsa = -1 it is the row of pairs (set_a, j > set_a)
!  of the energy.  In this mode nothing outside the function is changed (no Rab,
!  no saved flags).
!
  double precision, optional, intent (in) :: xk(3), cp(:,:)
  logical :: lpar, lconn
  double precision :: xi(3), xj(3), rl, coord1(3), dmin, dsum
  integer :: ik, jk, kl, nloop
  logical :: l_grad_solid  ! if true (solids only), add the gradient to dxyz
  logical :: first_1 = .true., l_eles(110), first_2 = .true.
  double precision :: alpha, s, cscale, C6i, C6j, V_ab(3)   ! set on every call (no initial values, so not SAVEd)
  integer :: ii, i, j, ni, nj, j_start, icalcn = 0, i1, j1, k1
  double precision :: C6, R0, E_disp_tmp, damp, disp_limit = 6.5d0, sum, E_disp
  double precision :: fcut, dfcut, ddamp, dE_dR, g(3)
  integer :: ii_cell, jj_cell
  logical, external :: connected
  save :: icalcn, first_1, first_2

!
! dispersion energy
!
  lpar = present(xk)
  E_disp = 0.d0
  if (method_PM7) then
    alpha  = 15.450118D0
    s      = 1.226593D0
    cscale = 2.286419D0
  else
    alpha  = 20.d0
    s      = 1.04d0
    cscale = 0.89d0
  end if
  l_eles = .true.
  nloop = nsa
  if (nsa == -1) nloop = 1
  do ii = 1, nloop
    if (nsa == numat) then
      i = ii
    else
      i = set_a
    end if
    ni = nat(i)
    if (ni > 86) cycle
    if (R(ni) == 0.d0 .or. C(ni) == 0.d0 .or. N(ni) == 0.d0) then
      if (method_PM7) cycle
      if (icalcn /= numcal .and. l_eles(ni)) then
        l_eles(ni) = .false.
        line = atom_names(ni)
        do
          if (line(1:1) /= " ") exit
          line(1:) = line(2:)
        end do
        if (first_1) write(iw,'(///,6(a,/))') "          *********************************************", &
                                            "          *                                           *", &
                                            "          *                 WARNING                   *", &
                                            "          *                                           *", &
                                            "          *********************************************"
        if (first_2) write(iw,'(10x,a)') "Dispersion parameters missing for "//trim(line)
      end if
      if (.not. lpar) first_1 = .false.
      cycle
    end if
    if (nsa == numat) then
      j_start = ii + 1
    else if (nsa == -1) then
      j_start = set_a + 1
    else
      j_start = 1
    end if
    do j  = j_start, numat
      if (i == j) cycle
      nj = nat(j)
      if (nj > 86) cycle
      if (ni == 6) then
        if (nbonds(i) == 4) then
          C6i = 0.95d0
        else
          C6i = 1.65d0
        end if
      else
        C6i = C(ni)
      end if
      if (nj == 6) then
        if (nbonds(j) == 4) then
          C6j = 0.95d0
        else
          C6j = 1.65d0
        end if
      else
        C6j = C(nj)
      end if
      if (R(nj).eq.0.0.or.C(nj).eq.0.0 .or. N(nj).eq.0.0) cycle
      C6 = 2.d0*(C6i**2*C6j**2*N(ni)*N(nj))**(1.d0/3.d0)/((C6i*N(nj)**2)**(1.d0/3.d0) + &
        (C6j*N(ni)**2)**(1.d0/3.d0))
      R0 = (R(ni)**3+R(nj)**3)/(R(ni)**2+R(nj)**2) /1000.d0*2.d0    ! pm to nm
      if (lpar) then
        xi = xk
        if (j < set_a) then
          xj = cp(:,j)
        else
          xj = coord(:,j)
        end if
        !  same arithmetic as connected(i, j, 100.d0**2) and distance(i, j)
        if (id == 0) then
          V_ab = xi - xj
          rl = V_ab(1)**2 + V_ab(2)**2 + V_ab(3)**2
        else
          dmin = 1.d6
          do ik = -l1u, l1u
            do jk = -l2u, l2u
              do kl = -l3u, l3u
                coord1(:) = xi + tvec(:, 1)*ik + tvec(:, 2)*jk + tvec(:, 3)*kl
                dsum =  (coord1(1)-xj(1))**2 &
                     + (coord1(2)-xj(2))**2 &
                     + (coord1(3)-xj(3))**2
                if (dsum < dmin) dmin = dsum
              end do
            end do
          end do
          rl = sqrt(dmin)**2
        end if
        lconn = (rl < 100.d0**2)
        if (lconn) rl = sqrt(rl)
        if (lconn) then
          if (id == 0) then
            rl = rl*0.1d0
            damp = 1.d0 / (1.d0 + exp(-alpha * (rl/(s*R0) - 1.d0)))
            E_disp_tmp = C6/rl**6*damp/(1000.d0*4.184d0)
            E_disp = E_disp - E_disp_tmp
          else
            sum = 0.d0
            do i1 = -l11, l11
              do j1 = -l21, l21
                do k1 = -l31, l31
                  V_ab = xi - xj + tvec(:,1)*i1 + tvec(:,2)*j1 + tvec(:,3)*k1
                  rl = sqrt(V_ab(1)**2 + V_ab(2)**2 + V_ab(3)**2)*0.1d0
                  if (rl*10.d0 < disp_limit) then
                    damp = 1.d0 / (1.d0 + exp(-alpha * (rl/(s*R0) - 1.d0)))
                    E_disp_tmp = C6/rl**6*damp/(1000.d0*4.184d0)*(1.d0 - exp(-(rl*10.d0 - disp_limit)**2))
                    sum = sum + E_disp_tmp
                  end if
                end do
              end do
            end do
            E_disp = E_disp - sum
          end if
        end if
        cycle
      end if
      if (connected(i, j, 100.d0**2)) then
        if (id == 0) then
! atomic distance Rij, in nm
! i-j dispersion energy
          Rij = Rij*0.1d0
          damp = 1.d0 / (1.d0 + exp(-alpha * (Rij/(s*R0) - 1.d0)))
          E_disp_tmp = C6/Rij**6*damp/(1000.d0*4.184d0)
          E_disp = E_disp - E_disp_tmp
        else
          sum = 0.d0
          do i1 = -l11, l11
            do j1 = -l21, l21
              do k1 = -l31, l31
                V_ab = coord(:,i) - coord(:,j) + tvec(:,1)*i1 + tvec(:,2)*j1 + tvec(:,3)*k1
                Rij = sqrt(V_ab(1)**2 + V_ab(2)**2 + V_ab(3)**2)*0.1d0
                if (Rij*10.d0 < disp_limit) then
                  damp = 1.d0 / (1.d0 + exp(-alpha * (Rij/(s*R0) - 1.d0)))
!
!  The damping function *(1.d0 - exp(-(Rij*10.d0 - disp_limit)**2)) is used in solids because the number
!  of atoms increases as Rij**2.  This makes long-range interactions (6 Angstroms to infinity) more important.
!  In molecules, there is no equivalent increase.
!

                  fcut = 1.d0 - exp(-(Rij*10.d0 - disp_limit)**2)
                  E_disp_tmp = C6/Rij**6*damp/(1000.d0*4.184d0)*fcut
                    sum = sum + E_disp_tmp
                  if (l_grad_solid) then
!
!  Gradient of -cscale*E_disp_tmp.  V_ab = (atom i) - (atom j) + T, with T the translation
!  (i1, j1, k1), so atom i is in the central cell and atom j is in image -(i1, j1, k1).
!  Rij is in nm and V_ab in Angstroms, so dRij/dV_ab = 0.01*V_ab/Rij.
!
                    dfcut = 20.d0*(Rij*10.d0 - disp_limit)*exp(-(Rij*10.d0 - disp_limit)**2)
                    ddamp = damp*(1.d0 - damp)*alpha/(s*R0)
                    dE_dR = C6/(1000.d0*4.184d0)*(-6.d0/Rij**7*damp*fcut + ddamp*fcut/Rij**6 + &
                      damp*dfcut/Rij**6)
                    g = -cscale*dE_dR*0.01d0*V_ab/Rij
                    ii_cell = (i - 1)*l123 + (l123 + 1)/2
                    jj_cell = (j - 1)*l123 + (l3u - k1) + (2*l3u + 1)*(l2u - j1 + (2*l2u + 1)*(l1u - i1)) + 1
                    dxyz((ii_cell - 1)*3 + 1:(ii_cell - 1)*3 + 3) = dxyz((ii_cell - 1)*3 + 1:(ii_cell - 1)*3 + 3) + g
                    dxyz((jj_cell - 1)*3 + 1:(jj_cell - 1)*3 + 3) = dxyz((jj_cell - 1)*3 + 1:(jj_cell - 1)*3 + 3) - g
                  end if
                end if
              end do
            end do
          end do
          E_disp = E_disp - sum
        end if
      end if
    end do
  end do
  if (first_2 .and. .not. first_1) &
  write(iw,'(/,6(a,/))')   "          *********************************************", &
                            "          *                                           *", &
                            "          *              END OF WARNING               *", &
                            "          *                                           *", &
                            "          *********************************************"
  if (.not. lpar) then
    first_2 = .false.
    icalcn = numcal
  end if
  PM6_DH_Disp = E_disp*cscale
  return
end function PM6_DH_Disp

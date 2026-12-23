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

  double precision function EH_plus(i, hblist, max_h_bonds, nrbondsa, nrbondsb, x)
!
!  Third-Generation Hydrogen-Bonding Corrections for Semiempirical QM Methods and Force Fields
!  Martin Korth, J. Chem. Theory Comput., 2010, 6 (12), pp 3808-3816
!
!  x(:, m) is the position of atom hblist(i, m), in the image given by eh_plus_sites: all the
!  distances, angles and torsions are taken from x, so that in a solid they belong to one
!  H-bond, whichever cell faces it crosses.
!
    use common_arrays_C, only : nat
    use molkst_C, only : method_PM7
    use funcon_C, only : eV, fpc_9, a0, pi
  !  use parameters_C, only : par8, par9
    implicit none
    integer, intent (in) :: max_h_bonds, i, hblist(max_h_bonds,10), nrbondsa(max_h_bonds), nrbondsb(max_h_bonds)
    double precision, intent (in) :: x(3,9)
    double precision :: angle_cos, angle, torsion_check, & ! weight_956, &
      angle2_shift, angle2_shift_2, torsion_shift, angle2, torsion_check_bac, &
      angle2_cos, angle2_cos_2, torsion_correct, torsion_value, torsion_cos, torsion_value_2, &
      torsion_cos_2, angle2_cos_new, angle2_cos_2_new, torsion_cos_new, torsion_cos_2_new, &
      scale_a, scale_nsp3, scale_nsp2, scale_osp3, scale_osp2, scale_b, scale_c, &
      hb_dist, xc_dist, ha_dist, damping, hartree2kcal, XY_dist, short
    double precision :: shortcut = 2.4d0    !  2.4 Angstrom
    double precision :: longcut  = 7.0d0    !  7.0 Angstrom
    double precision :: covcut   = 1.2d0    !  1.2 Angstrom (hb mid point)
    double precision :: switch_on = 6.5d0   !  6.5 Angstrom: PM7 energy switched off from here to longcut
    double precision :: t
    logical :: torsion_check_set, torsion_check_set2
    double precision, external :: hb_angle, hb_torsion, hb_r
    torsion_value = 0.d0
    torsion_shift = 0.d0
    angle2_shift = 0.d0
    angle2_shift_2 = 0.d0
    if (method_PM7) then
       scale_nsp3 = -0.171271D0*a0**2
       scale_osp3 = -0.098822D0*a0**2
       scale_nsp2 = -0.171271D0*a0**2
    else
       scale_nsp3 = -0.16d0*a0**2
       scale_osp3 = -0.12d0*a0**2
       scale_nsp2 = scale_nsp3
    end if
    scale_osp2 = scale_osp3
    hartree2kcal = eV*fpc_9
    EH_plus = 0.d0
    if (hblist(i, 10) /= -666) then
! first angle
      angle_cos = -cos(hb_angle(x(:,1), x(:,9), x(:,5)))   !  cos(pi-angle)
      if (angle_cos <= 0) return
! get target angles for hblist(i, 1)
! - no explicit lone pair representation to keep gradient simpler
! - no coordinate dependent target shifts for the same reason (except NR3)
      torsion_check = 0.d0
      torsion_check_set = .false.
      torsion_check_set2 = .false.
      if (nat(hblist(i, 1)) == 8) then ! sulphur?
        if (nrbondsa(i) == 1) then
!
!  >C=O - - H-X
!
          angle2_shift = pi
          angle2_shift_2 = pi/(180.d0/120.d0)
          torsion_shift = 0.d0
          torsion_check_set2 = .true.! H...O = C -R1
        else
!
! >O - - H-X
!
          angle2_shift = pi/(180.d0/109.48)
          angle2_shift_2 = angle2_shift
          torsion_shift = pi/(180.d0/54.74)
        end if
      else if (nat(hblist(i, 1)) == 7) then
        if (nrbondsa(i) == 2) then
!
! >N - - H-X
!
          angle2_shift = pi/(180.d0/120.d0)
          angle2_shift_2 = angle2_shift
          torsion_shift = 0.d0
        else
!
! >N- - - H-X   WHAT ABOUT Cyanide?
!
          angle2_shift = pi/(180.d0/109.48)
          angle2_shift_2 = angle2_shift
          torsion_shift = pi/(180.d0/54.74)
          torsion_check_set = .true.! NR3 group
        end if
      end if
!
! extrapolation between tetragonal and planar NR3 group
!
      if (torsion_check_set) then
        torsion_check = hb_torsion(x(:,3), x(:,2), x(:,1), x(:,4))   !  torsion2
        if (torsion_check <= -pi) torsion_check = torsion_check  +  2.d0 * pi
        if (torsion_check > pi) torsion_check = torsion_check - 2.d0 * pi
        if (torsion_check < 0) then
          torsion_check = -pi -torsion_check
        else
          torsion_check = pi -torsion_check
        end if
        torsion_check_bac = torsion_check ! save sign
        if (torsion_check < 0) torsion_check = -1.d0 * torsion_check
        torsion_check = torsion_check*180.d0/pi
        torsion_shift = torsion_shift + pi/(180.d0/((54.74d0 - torsion_check)/54.74d0*35.26d0))
        angle2_shift = angle2_shift - pi/(180.d0/((54.74d0 - torsion_check)/54.74d0*19.48d0))
        angle2_shift_2 = angle2_shift
        torsion_check = torsion_check_bac ! restore sign
      end if
! second angle
      angle2 = hb_angle(x(:,2), x(:,1), x(:,9))  !angle2
      angle2_cos = cos(angle2_shift - angle2)
      angle2_cos_2 = cos(angle2_shift_2 - angle2)
      if (angle2_cos_2 > angle2_cos) angle2_cos = angle2_cos_2
      if (angle2_cos <= 0.d0) return
! torsion angle
      torsion_correct = hb_torsion(x(:,3), x(:,2), x(:,1), x(:,9))   !  torsion1
      if (torsion_correct <= -pi) torsion_correct = torsion_correct + 2.d0 * pi
      if (torsion_correct  >  pi) torsion_correct = torsion_correct - 2.d0 * pi
      if ((.not.torsion_check_set2) .or. (abs(torsion_correct*180.d0/pi) > 90.d0)) then
        if (torsion_correct < 0.d0) then
          torsion_correct = -pi - torsion_correct
        else
          torsion_correct =  pi - torsion_correct
        end if
      end if
!
! correction of NR3 torsion angle for through-bond case
!
      if (torsion_check < 0) then ! negative torsion angle occupied by -NR3 r3
        torsion_value = torsion_shift - torsion_correct
        if (torsion_value <= -pi) torsion_value = torsion_value + 2.d0 * pi
        if (torsion_value  >  pi) torsion_value = torsion_value - 2.d0 * pi
        torsion_cos = cos(torsion_value)
      else if (torsion_check > 0) then ! positive torsion angle occupied by -NR3 r3
        torsion_value = -torsion_shift - torsion_correct
        if (torsion_value <= -pi) torsion_value = torsion_value + 2.d0 * pi
        if (torsion_value  >  pi) torsion_value = torsion_value - 2.d0 * pi
        torsion_cos = cos(torsion_value)
      else ! planar -NR3 or general case
        torsion_value = torsion_shift - torsion_correct
        torsion_value_2 = -torsion_shift - torsion_correct
        if (torsion_value   <= -pi) torsion_value   = torsion_value   + 2.d0 * pi
        if (torsion_value   >   pi) torsion_value   = torsion_value   - 2.d0 * pi
        if (torsion_value_2 <= -pi) torsion_value_2 = torsion_value_2 + 2.d0 * pi
        if (torsion_value_2 >   pi) torsion_value_2 = torsion_value_2 - 2.d0 * pi
        torsion_cos = cos(torsion_value)
        torsion_cos_2 = cos(torsion_value_2)
        if (torsion_cos_2 > torsion_cos) torsion_cos = torsion_cos_2
      end if
      if (hb_r(x(:,9), x(:,1)) > hb_r(x(:,9), x(:,2)) .and. torsion_check_set2) &
        torsion_cos = 0.d0
      if (hblist(i, 3) == hblist(i, 4) .or. hblist(i, 9) == hblist(i, 4)) torsion_cos = 1.d0
      if (torsion_cos < 0) return
!
! get target angles for hblist(i, 5) - see comment above
!
      torsion_check      = 0.d0
      torsion_check_set  = .false.
      torsion_check_set2 = .false.
      if (nat(hblist(i, 5)) == 8) then ! sulphur?
        if (nrbondsb(i) == 1) then
          angle2_shift = pi
          angle2_shift_2 = pi/(180.d0/120.d0)
          torsion_shift = 0.d0
          torsion_check_set2 = .true.! H...O = C -R1
        else
          angle2_shift = pi/(180.d0/109.48d0)
          angle2_shift_2 = angle2_shift
          torsion_shift = pi/(180.d0/54.74d0)
        end if
      else if (nat(hblist(i, 5)) == 7) then
        if (nrbondsb(i) == 2) then
          angle2_shift = pi/(180.d0/120.d0)
          angle2_shift_2 = angle2_shift
          torsion_shift = 0.d0
        else
          angle2_shift = pi/(180.d0/109.48d0)
          angle2_shift_2 = angle2_shift
          torsion_shift = pi/(180.d0/54.74d0)
          torsion_check_set = .true.! NR3 group
        end if
      end if
! extrapolation between tetragonal and planar NR3 group
      if (torsion_check_set) then
        torsion_check = hb_torsion(x(:,7), x(:,6), x(:,5), x(:,8))  !torsion2_new
        if (torsion_check <= -pi) torsion_check = torsion_check + 2.d0 * pi
        if (torsion_check  >  pi) torsion_check = torsion_check - 2.d0 * pi
        if (torsion_check < 0) then
          torsion_check = -pi -torsion_check
        else
          torsion_check = pi -torsion_check
        end if
        torsion_check_bac = torsion_check ! save sign
        if (torsion_check < 0) torsion_check = -1.d0 * torsion_check
        torsion_check = torsion_check*180.d0/pi
        torsion_shift = torsion_shift + pi/(180.d0/((54.74d0 -torsion_check)/54.74d0*35.26d0))
        angle2_shift = angle2_shift -pi/(180.d0/((54.74d0 -torsion_check)/54.74d0*19.48d0))
        angle2_shift_2 = angle2_shift
        torsion_check = torsion_check_bac ! restore sign
      end if
! second angle
      angle2 = hb_angle(x(:,6), x(:,5), x(:,9))   ! angle2_new
!
!  Patch - as angle approaches 180 degrees, reduce the weight of this term.
!
!     weight_956 = 1.d0 - exp(-10.d0*(angle2 - pi)**2)
      angle2_cos_new = cos(angle2_shift -angle2)
      angle2_cos_2_new = cos(angle2_shift_2 -angle2)
      if (angle2_cos_2_new > angle2_cos_new) angle2_cos_new = angle2_cos_2_new
      if (angle2_cos_new <= 0.d0) return
! torsion angle
      torsion_correct = hb_torsion(x(:,7), x(:,6), x(:,5), x(:,9))   ! torsion1_new
      if (torsion_correct <= -pi) torsion_correct = torsion_correct  +  2.d0 * pi
      if (torsion_correct > pi) torsion_correct = torsion_correct - 2.d0 * pi
      if ((.not.torsion_check_set2) .or. (abs(torsion_correct*180.d0/pi) > 90.d0)) then
        if (torsion_correct < 0.d0) then
          torsion_correct = -pi -torsion_correct
        else
          torsion_correct = pi - torsion_correct
        end if
      end if
! correction of NR3 torsion angle for through-bond case
      if (torsion_check < 0.d0) then ! negative torsion angle occupied by -NR3 r3
        torsion_value = torsion_shift - torsion_correct
        if (torsion_value <= -pi) torsion_value = torsion_value + 2.d0 * pi
        if (torsion_value  >  pi) torsion_value = torsion_value - 2.d0 * pi
        torsion_cos_new = cos(torsion_value)
      else if (torsion_check > 0) then ! positive torsion angle occupied by -NR3 r3
        torsion_value = -torsion_shift - torsion_correct
        if (torsion_value <= -pi) torsion_value = torsion_value + 2.d0 * pi
        if (torsion_value  >  pi) torsion_value = torsion_value - 2.d0 * pi
        torsion_cos_new = cos(torsion_value)
      else ! planar -NR3 or general case
        torsion_value   =  torsion_shift - torsion_correct
        torsion_value_2 = -torsion_shift - torsion_correct
        if (torsion_value   <= -pi) torsion_value   = torsion_value   + 2.d0 * pi
        if (torsion_value    >  pi) torsion_value   = torsion_value   - 2.d0 * pi
        if (torsion_value_2 <= -pi) torsion_value_2 = torsion_value_2 + 2.d0 * pi
        if (torsion_value_2  >  pi) torsion_value_2 = torsion_value_2 - 2.d0 * pi
        torsion_cos_new   = cos(torsion_value)
        torsion_cos_2_new = cos(torsion_value_2)
        if (torsion_cos_2_new > torsion_cos_new)torsion_cos_new = torsion_cos_2_new
      end if
      if (hb_r(x(:,9), x(:,5)) > hb_r(x(:,9), x(:,6)) .and. torsion_check_set2) &
        torsion_cos_new = 0.d0
      if (hblist(i, 7) == hblist(i, 8) .or. hblist(i, 9) == hblist(i, 8)) torsion_cos_new = 1.d0
   !   if (torsion_cos_new < 0.d0) return
      torsion_cos_new=abs(torsion_cos_new)
! parameters
      if (nat(hblist(i, 1)) == 7) then ! nitrogen
        if (nrbondsa(i) >= 3) then
          scale_a = scale_nsp3
        else
          scale_a = scale_nsp2
        end if
      else ! oxygen
        if (nrbondsa(i) >= 2) then
          scale_a = scale_osp3
        else
          scale_a = scale_osp2
        end if
      end if ! sulphur?
      if (nat(hblist(i, 5)) == 7) then ! nitrogen
        if (nrbondsb(i) >= 3) then
          scale_b = scale_nsp3
        else
          scale_b = scale_nsp2
        end if
      else ! oxygen
        if (nrbondsb(i) >= 2) then
          scale_b = scale_osp3
        else
          scale_b = scale_osp2
        end if
      end if ! sulphur?
      scale_c = (scale_a + scale_b)/2.d0
!
! damping 1.d0/(1.d0 + exp( -60.d0*(x/2.65d0 - 1.d0)))
!
      ha_dist = hb_r(x(:,9), x(:,1))
      hb_dist = hb_r(x(:,9), x(:,5))
      xc_dist = min(ha_dist, hb_dist)

! energies
      if (method_PM7) then
        XY_dist = max(ha_dist, hb_dist) - xc_dist
        if (XY_dist > 0.5d0) then
!
! Make damping a function of the shorter X - H distance.
! Distances greater than covcut = 1.2 Angstroms reduce damping
! distances less than covcut are not affected
!
          damping = 1.d0 - 1.d0/(1.d0 + exp( -60.d0*(xc_dist/covcut - 1.0d0)))
        else
!
! In very strong X - H - Y systems the X - Y distance is small, so an increased
! X - H minimum distance is expected, therefore do not dampen the function.
!
          damping = 1.d0
        end if
! y-x damping
        xc_dist = hb_r(x(:,1), x(:,5))

!
! Make damping a function of the O - O distance
! Damping is decreased as the O - O distances approaches shortcut Angstroms
!
        damping = damping/(1.d0 + exp( -100.d0*(xc_dist/shortcut - 1.d0)))
!
! At very large O - O distances, make damping go to zero
!
        damping = damping*(1.d0 - 1.d0/(1.d0 + exp( -10.d0*(xc_dist/longcut - 1.d0))))
!
!  The H-bond search keeps a PM7 H-bond only while X...Y is shorter than longcut (7 Angstroms,
!  find_H__Y_bonds), where the damping above is still 0.5: the energy stepped by up to about
!  0.2 kcal/mol when an X...Y distance crossed 7 Angstroms.  Switch the energy off smoothly
!  between switch_on and longcut instead (a quintic, continuous in value and first and second
!  derivatives; the gradient follows, being a finite difference of EH_plus).
!
        if (xc_dist > switch_on) then
          t = min((xc_dist - switch_on)/(longcut - switch_on), 1.d0)
          damping = damping*(1.d0 - t**3*(10.d0 - 15.d0*t + 6.d0*t**2))
        end if
        XY_dist = hb_r(x(:,1), x(:,5))
!
!   angle_cos       = cos(angle between donor-hydrogen-acceptor)
!   angle2_cos      = cos(difference between optimum DA-D-H and actual DA-D-H angle)
!   torsion_cos     =
!   angle2_cos_new  = cos(difference between optimum AA-A-H and actual AA-A-H angle)
!   torsion_cos_new = cos(difference between optimum AA'-AA-A-H and actual AA'-AA-A-H torsion angle)
!
        EH_plus = scale_c/XY_dist**2.d0*angle_cos**2* &
          (1.d0 - (1.d0 - angle2_cos*torsion_cos*angle2_cos_new*torsion_cos_new)**2)*hartree2kcal*damping
  !      (1.d0 - (1.d0 - weight_956*angle2_cos*torsion_cos*angle2_cos_new*torsion_cos_new)**2)*hartree2kcal*damping
        if (nat(hblist(i, 1)) == 8 .and. nat(hblist(i, 5)) == 8) then
!
!  Add in extra stabilization as the O - O distance approaches 2.41 Angstroms.
!  As a guide, formic acid dimer has O - O: 2.67 Angstroms, stabilization should total 18.61 kcal/mol
!              the H5O2(+) ion has O - O: 2.38 - 2.43 Angstroms
!
          short = -2.5d0*exp(-80.d0*(max(XY_dist - 2.67d0, 0.d0))**2)*angle_cos**4
          EH_plus = EH_plus + short
        end if
      else
! y-h damping
      damping = 1.d0 - 1.d0/(1.d0 + exp( -60.d0*(xc_dist/covcut - 1.d0)))
! y-x damping
      xc_dist = hb_r(x(:,1), x(:,5))

! short range
      damping = damping/(1.d0 + exp( -100.d0*(xc_dist/shortcut - 1.d0)))
! long range
      damping = damping*(1.d0 - 1.d0/(1.d0 + exp( -10.d0*(xc_dist/longcut - 1.d0))))
        EH_plus = scale_c/hb_r(x(:,1), x(:,5))**2.d0* &
        angle_cos**2*angle2_cos**2*torsion_cos**2*angle2_cos_new**2*torsion_cos_new**2*hartree2kcal*damping
      end if
    end if
    return
  end function EH_plus
  subroutine eh_plus_sites(i, hblist, max_h_bonds, nrbondsa, nrbondsb, cell_y, x, cells)
!
!  The positions x(:, m) of the atoms hblist(i, m) of H-bond i that EH_plus uses, and their
!  cell images (0 in a molecule).  The donor X, hblist(i, 1), is in the central cell and the
!  acceptor Y (column 5) in image cell_y, the one the H-bond search found; every other atom
!  is the image nearest to the atom it is found from: H (9) and the neighbours of X (2-4)
!  from X, those of Y (6-8) from Y, and
!  the atoms in columns 3 and 7 from columns 2 and 6 when X or Y has only one neighbour
!  (then they are neighbours of that neighbour; see setup_DH_Plus).  These are the images in
!  which the H-bond search and setup_DH_Plus found them.
!
    use common_arrays_C, only : coord
    implicit none
    integer, intent (in) :: max_h_bonds, i, hblist(max_h_bonds,10), nrbondsa(max_h_bonds), nrbondsb(max_h_bonds), &
      cell_y(3)
    double precision, intent (out) :: x(3,9)
    integer, intent (out) :: cells(3,9)
    integer :: n, m, k, ref(9)
    integer, parameter :: order(7) = (/9, 2, 4, 3, 6, 8, 7/)
    ref = 1
    ref(6:8) = 5
    if (nrbondsa(i) == 1) ref(3) = 2
    if (nrbondsb(i) == 1) ref(7) = 6
    x = 0.d0
    cells = 0
    x(:,1) = coord(:, hblist(i, 1))
    cells(:,5) = cell_y
    call hb_pos(coord, hblist(i, 5), cell_y, x(:,5))
    do n = 1, 7
      m = order(n)
      k = hblist(i, m)
      if (k <= 0) cycle
      call hb_image(coord, k, x(:, ref(m)), cells(:, m), x(:, m))
    end do
  end subroutine eh_plus_sites

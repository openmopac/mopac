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

subroutine isitsc (escf, selcon, emin, iemin, iemax, okscf, niter, itrmax, tstart)
    use molkst_C, only: iscf, iflepo, tleft, keywrd
    use MOZYME_C, only : ovmax, energy_diff
    implicit none
    logical, intent (out) :: okscf
    integer, intent (in) :: itrmax, niter
    integer, intent (inout) :: iemax, iemin
    double precision, intent (in) :: emin, escf, selcon, tstart
    double precision, external :: seconds
    logical :: scf1 = .false., tlimit, stalled, user_scf
    !
    !  Default MOZYME criteria (scfcri, without PRECISE), and the window, in iterations, over
    !  which PLS must fall by 10% to count as still converging (see below).
    !
    double precision, parameter :: selcon_default = 1.d-2, fmo_default = 5.d0*selcon_default
    integer, parameter :: n_stall = 10
    integer :: i, iemax1, iemin1
    double precision :: pls_hist(2*n_stall) = 0.d0
    double precision :: energy_test, fmo_test, tnow
    double precision, dimension (10) :: escf0
    data escf0 / 10 * 0.d0 /
    save
   !
   ! Test the change in energy on successive iterations and the maximum
   ! element of the occ-vir block of the Fock matrix in the LMO basis
   !
    energy_test = selcon
    fmo_test = selcon * 5.0d0
    !
    !  With a criterion tighter than the default (PRECISE, SCFCRT, RELSCF), the 2 by 2 rotations
    !  of diagg2 can leave PLS, the largest occ-vir element, on a plateau above fmo_test
    !  (about 1.d-3; the largest element changes sign on every iteration).  The SCF is then as
    !  converged as diagg2 can make it: accept it once the smallest PLS of the last n_stall
    !  iterations is not 10% below the smallest of the n_stall before them, and the default
    !  criteria are satisfied, rather than iterate to itrmax and fail.  Iterations whose PLS is
    !  zero are not used: in a solid the first iterations print PLS = 0 before the occupied-virtual
    !  interactions exist, and a zero in the older window would make any later PLS look stalled.
    !  Iteration 1 is not used either: when the SCF starts from an earlier density, its PLS can be
    !  far below the later ones.
    !
    pls_hist(2:) = pls_hist(:2*n_stall - 1)
    pls_hist(1) = ovmax
    stalled = (selcon < selcon_default .and. niter > 2*n_stall .and. ovmax < fmo_default .and. &
      Abs (energy_diff) < selcon_default)
    if (stalled) stalled = (minval(pls_hist) > 0.d0)
    if (stalled) stalled = (minval(pls_hist(:n_stall)) > 0.9d0*minval(pls_hist(n_stall + 1:)))
    if (stalled) scf1 = .true.

    tlimit = index(keywrd,' CYCLES') + index(keywrd,' BIGCYCLES') == 0
    tnow = seconds(2)
    if (ovmax < fmo_test .and. Abs (energy_diff) < energy_test &
         & .and. scf1 .or. stalled .or. niter > itrmax &
         & .or. (tlimit .and. tnow - tstart >= tleft)) then
      okscf = .true.
      if (scf1) then
        iscf = 1
      else
        iscf = 2
        iflepo = 9
      end if
    else
      scf1 = (ovmax < fmo_test .and. Abs (energy_diff) < energy_test)
      !
      !  The fast exit below accepts an unconverged SCF once the energy is consistently below
      !  (or above) that of the previous geometry.  When the user asked for a tighter criterion
      !  (PRECISE, or SCFCRT or RELSCF below the default) they want a converged density, so
      !  that the gradient is right: no fast exit then.  In a large system the heat can change
      !  by hundreds of kcal/mol per step, and the fast exit would otherwise end every SCF of
      !  the optimization after a few iterations, whatever the criterion.  The API always sets
      !  RELSCF, usually to 1, and the internal tightening of LOCATE-TS is not a user request:
      !  neither turns the fast exit off.
      !
      user_scf = index(keywrd, " PRECISE") /= 0 .or. &
        (index(keywrd, " SCFCRT") + index(keywrd, " RELSCF") /= 0 .and. selcon < selcon_default)
      if (emin /= 0.d0 .and. .not. user_scf) then
        !*****************************************************************
        !
        !  THE FOLLOWING TESTS ARE INTENDED TO ALLOW A FAST EXIT FROM
        !  ITER IF THE RESULT IS 'GOOD ENOUGH' FOR THE CURRENT STEP IN
        !  THE GEOMETRY OPTIMIZATION
        !
        if (escf < emin) then
          !
          !  THE ENERGY IS LOWER THAN THE PREVIOUS MINIMUM.
          !  NOW CHECK THAT IT IS CONSISTENTLY LOWER.
          !
          iemax = 0
          iemin1 = iemin
          iemin = Min (5, iemin+1)
          if (iemin1 == 5) then
            do i = 2, 5
              escf0(i-1) = escf0(i)
            end do
          end if
          escf0(iemin) = escf
          !
          !  IS THE DIFFERENCE IN ENERGY BETWEEN TWO ITERATIONS LESS THAN 10%
          !  OF THE ENERGY GAIN FOR THIS GEOMETRY RELATIVE TO THE PREVIOUS
          !  MINIMUM.
          !
          if (iemin > 3) then
            do i = 2, iemin
              if (Abs (escf0(i)-escf0(i-1)) > 0.1d0*(emin-escf)) go to 1000
            end do
               !
               ! IS GOOD ENOUGH -- RAPID EXIT
               !
            okscf = .true.
            iscf = 1
            return
          end if
        else
            !
            !  THE ENERGY HAS RISEN ABOVE THAT OF THE PREVIOUS MINIMUM.
            !  WE NEED TO CHECK WHETHER THIS IS A FLUKE OR IS THIS REALLY
            !  A BAD GEOMETRY.
            !
          iemin = 0
          iemax1 = iemax
          iemax = Min (5, iemax+1)
          if (iemax1 == 5) then
            do i = 2, 5
              escf0(i-1) = escf0(i)
            end do
          end if
          escf0(iemax) = escf
          !
          !  IS THE DIFFERENCE IN ENERGY BETWEEN TWO ITERATIONS LESS THAN 10%
          !  OF THE ENERGY LOST FOR THIS GEOMETRY RELATIVE TO THE PREVIOUS
          !  MINIMUM.
          !
          if (iemax > 3) then
            do i = 2, iemax
              if (Abs (escf0(i)-escf0(i-1)) > 0.1d0*(escf-emin)) go to 1000
            end do
               !
               ! IS GOOD ENOUGH -- RAPID EXIT
               !
            okscf = .true.
            iscf = 1
            return
          end if
        end if
      end if
1000  okscf = .false.
    end if
  end subroutine isitsc
  logical function PLS_faulty()
!
!  When some systems are run using MOZYME, the DIAGG1 - DIAGG2 combination fails to converge,
!  and the ovmax converges to a non-zero minimum.  If the job is stopped and a <file>.den
!  is generated, then on restarting the same job, the fault is automatically corrected.
!
!  PLS_faulty detects the conditions of the failure, at run time, and silently writes out
!  the <file>.den, then after reading in the same file, it re-runs the SCF calculation.
!  This corrects the fault.
!
    use MOZYME_C, only : ovmax
    use molkst_C, only : escf
    implicit none
    integer :: loop = -1, j = 0
    integer, parameter :: loop_lim = 6
    double precision :: ovmax_old = 0.d0, array_ovmax(loop_lim), escf_old = 0.d0, array_escf(loop_lim)
    save
    if (loop == -1) then
      array_ovmax = 10.d0
      array_escf = 10.d0
      loop = 0
    else
      loop = loop + 1
      if (loop == loop_lim + 1) then
        do loop = 2, loop_lim
          array_ovmax(loop - 1) = array_ovmax(loop)
          array_escf(loop - 1) = array_escf(loop)
        end do
        loop = loop_lim
      end if
      array_ovmax(loop) = abs(ovmax - ovmax_old)
      ovmax_old = ovmax
      array_escf(loop) = abs(escf - escf_old)
      escf_old = escf
      do j = 1, loop
        if (array_ovmax(j) > 0.01d0) exit
      end do
      if (j <= loop) then
        do j = 1, loop
          if (array_escf(j) > 0.1d0) exit
        end do
      end if
    end if
!
!  Check to see if (a) ovmax (PLS) has converged, and (b) that ovmax is not near zero.
!
    PLS_faulty = (j > loop .and. ovmax > 0.1d0)
    if (j > loop  .and. ovmax > 0.1d0) then
!
!  Deliberately overwrite array_ovmax with different numbers.
!  This prevents the appearance of convergance, for loop_lim iterations.
!
      do j = 1, loop_lim
        array_ovmax(j) = j
        array_escf(j) = j
      end do
    end if
    return
  end function PLS_faulty

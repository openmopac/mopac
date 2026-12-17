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

module ewald_MOZYME_C
!
!  Long-range electrostatics for keyword EWALD in MOZYME (3-D solids).
!
!  With q_A = Z_A - P_A (core charge minus electron population), the Ewald energy
!     E_LR = 1/2 q.Phi.q = 1/2 Z.Phi.Z - Z.Phi.P + 1/2 P.Phi.P
!  splits like an NDDO pair:
!     1/2 Z.Phi.Z  core-core          -> ENUCLR                (HCORE, once per geometry)
!     -Phi.Z       electron-nuclear   -> diagonal of H         (HCORE)
!     Phi.P        electron-electron  -> diagonal of F         (every Fock build)
!  so that 1/2 sum P(H+F) + ENUCLR contains E_LR exactly.
!
  implicit none
  double precision, allocatable, save :: ew_vz(:)   ! eV: potential of the core charges, Phi.Z
  double precision, save :: ew_elr = 0.d0           ! eV: Ewald energy of the last Fock build
  integer, save :: ew_icalcn = -1
end module ewald_MOZYME_C

subroutine ewald_hcore_MOZYME()
  use ewald_MOZYME_C, only : ew_vz, ew_icalcn
  use ewald_C, only : ewald_setup, ewald_potential, ew_tol, ew_alpha, ew_rcut, ew_kcut, &
    ew_nk, ew_npair, ew_rsr2
  use molkst_C, only : numat, enuclr, numcal, numcal_silent, keywrd
  use common_arrays_C, only : coord, tvec, nat, h
  use parameters_C, only : tore
  use MOZYME_C, only : iorbs
  use funcon_C, only : a0, ev
  use chanel_C, only : iw
  implicit none
  integer :: i, k, l
  double precision, allocatable :: z(:)
  integer, external :: ijbo
  call ewald_setup(numat, coord, tvec, ew_tol, 0.d0, 0.d0)
  if (ew_icalcn /= numcal - numcal_silent) then
    ew_icalcn = numcal - numcal_silent
    if (index(keywrd, " SILENT") == 0 .and. index(keywrd, " LARGE") + index(keywrd, " HCORE") /= 0) then
      write (iw, "(A,F12.6,A)") " Ewald sum: short-range (NDDO minus point-charge) cutoff:", &
        sqrt(ew_rsr2), " Angstroms"
      write (iw, "(A,ES10.2,A,F9.5,A,F8.3,A,F8.3,A)") "            tolerance:", ew_tol, ", alpha:", ew_alpha, &
        "/Angstrom, real-space cutoff:", ew_rcut, " Angstroms, k cutoff:", ew_kcut, "/Angstrom"
      write (iw, "(A,I10,A,I12)") "            k-vectors (half space):", ew_nk, ", real-space pairs:", ew_npair
    end if
  end if
  if (allocated(ew_vz)) deallocate(ew_vz)
  allocate(ew_vz(numat), z(numat))
  z = tore(nat(:numat))
  call ewald_potential(numat, z, ew_vz)
  ew_vz = ew_vz*ev*a0
  enuclr = enuclr + 0.5d0*sum(z*ew_vz)
  do i = 1, numat
    k = ijbo(i, i)
    do l = 1, iorbs(i)
      h(k + (l*(l + 1))/2) = h(k + (l*(l + 1))/2) - ew_vz(i)
    end do
  end do
  deallocate(z)
end subroutine ewald_hcore_MOZYME

subroutine ewald_fock_MOZYME(f, qe)
!
!  Add Phi.P, the Ewald potential of the electron populations qe, to the diagonal of F
!
  use ewald_MOZYME_C, only : ew_vz, ew_elr
  use ewald_C, only : ewald_potential
  use molkst_C, only : numat
  use common_arrays_C, only : nat
  use parameters_C, only : tore
  use MOZYME_C, only : iorbs
  use funcon_C, only : a0, ev
  implicit none
  double precision, intent(inout) :: f(*)
  double precision, intent(in) :: qe(numat)
  integer :: i, k, l
  double precision, allocatable :: v(:)
  integer, external :: ijbo
  allocate(v(numat))
  call ewald_potential(numat, qe, v)
  v = v*ev*a0
  do i = 1, numat
    k = ijbo(i, i)
    do l = 1, iorbs(i)
      f(k + (l*(l + 1))/2) = f(k + (l*(l + 1))/2) + v(i)
    end do
  end do
!  E_LR = 1/2 (Z - P).Phi.(Z - P) = 1/2 (Z - P).(vz - v)
  ew_elr = 0.5d0*sum((tore(nat(:numat)) - qe(:numat))*(ew_vz - v))
  deallocate(v)
end subroutine ewald_fock_MOZYME

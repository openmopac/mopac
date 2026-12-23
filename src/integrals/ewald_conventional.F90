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
!
!  Long-range electrostatics for keyword EWALD in conventional (non-MOZYME) 3-D solids.
!  The scheme is that of MOZYME (ewald_for_MOZYME.F90):
!
!  With q_A = Z_A - P_A (core charge minus electron population), the Ewald energy
!     E_LR = 1/2 q.Phi.q = 1/2 Z.Phi.Z - Z.Phi.P + 1/2 P.Phi.P
!  splits like an NDDO pair:
!     1/2 Z.Phi.Z  core-core          -> ENUCLR                (HCORE, once per geometry)
!     -Phi.Z       electron-nuclear   -> diagonal of H         (HCORE)
!     Phi.P        electron-electron  -> diagonal of F         (FOCK2, every Fock build)
!  so that 1/2 sum P(H+F) + ENUCLR contains E_LR exactly.  The short-range part,
!  NDDO minus the point charges of each pair, is in SOLROT_EWALD.
!
subroutine ewald_cutoff_conventional()
!
!  Square of the cutoff for the short-range (NDDO minus point-charge) terms:
!  9.9 Angstroms, or CUTOF2 / CUTOFF - 0.1 if given (as in MOZYME, FILLIJ)
!
  use ewald_C, only : ew_rsr2
  use molkst_C, only : keywrd
  implicit none
  integer :: i
  double precision, external :: reada
  ew_rsr2 = 9.9d0**2
  i = Index (keywrd, " CUTOFF=")
  if (i /= 0) then
    ew_rsr2 = (reada (keywrd, i + 8) - 1.d-1)**2
  else
    i = Index (keywrd, " CUTOF2=")
    if (i /= 0) ew_rsr2 = reada (keywrd, i + 8)**2
  end if
end subroutine ewald_cutoff_conventional

subroutine print_ewald_conventional()
!
!  For EWALD in a conventional solid, say once, before the calculation starts, how the
!  electrostatics are treated (the Ewald parameters are printed by ewald_hcore_conventional
!  with LARGE or HCORE)
!
  use ewald_C, only : ew_rsr2, ew_tol
  use molkst_C, only : keywrd
  use chanel_C, only : iw
  implicit none
  if (index(keywrd, " SILENT") /= 0) return
  call ewald_cutoff_conventional()
  write (iw, "(/10x,a,f6.2,a)") "Electrostatics: NDDO integrals within", sqrt(ew_rsr2), &
    " A, point charges beyond"
  write (iw, "(26x,a,es8.1,a)") "long-range electrostatics by Ewald summation (tolerance", ew_tol, &
    "; details with LARGE)"
end subroutine print_ewald_conventional

subroutine ewald_hcore_conventional()
!
!  Ewald set-up for this geometry; subtract Phi.Z from the diagonal of H and add
!  1/2 Z.Phi.Z to ENUCLR
!
  use ewald_C, only : ewald_setup, ewald_potential, ew_tol, ew_alpha, ew_rcut, ew_kcut, &
    ew_nk, ew_npair, ew_rsr2
  use molkst_C, only : numat, enuclr, numcal, keywrd
  use common_arrays_C, only : coord, tvec, nat, h, nfirst, nlast
  use parameters_C, only : tore
  use funcon_C, only : a0, ev
  use chanel_C, only : iw
  implicit none
  integer :: i, k
  integer, save :: icalcn = -1
  double precision, allocatable :: z(:), vz(:)
  call ewald_setup(numat, coord, tvec, ew_tol, 0.d0, 0.d0)
  if (icalcn /= numcal) then
    icalcn = numcal
    if (index(keywrd, " SILENT") == 0 .and. index(keywrd, " LARGE") + index(keywrd, " HCORE") /= 0) then
      write (iw, "(A,F12.6,A)") " Ewald sum: short-range (NDDO minus point-charge) cutoff:", &
        sqrt(ew_rsr2), " Angstroms"
      write (iw, "(A,ES10.2,A,F9.5,A,F8.3,A,F8.3,A)") "            tolerance:", ew_tol, ", alpha:", ew_alpha, &
        "/Angstrom, real-space cutoff:", ew_rcut, " Angstroms, k cutoff:", ew_kcut, "/Angstrom"
      write (iw, "(A,I10,A,I12)") "            k-vectors (half space):", ew_nk, ", real-space pairs:", ew_npair
    end if
  end if
  allocate(vz(numat), z(numat))
  z = tore(nat(:numat))
  call ewald_potential(numat, z, vz)
  vz = vz*ev*a0
  enuclr = enuclr + 0.5d0*sum(z*vz)
  do i = 1, numat
    do k = nfirst(i), nlast(i)
      h((k*(k + 1))/2) = h((k*(k + 1))/2) - vz(i)
    end do
  end do
  deallocate(z, vz)
end subroutine ewald_hcore_conventional

subroutine ewald_fock_conventional(f, ptot, n, nfirst, nlast)
!
!  Add Phi.P, the Ewald potential of the electron populations, to the diagonal of F
!
  use ewald_C, only : ewald_potential
  use molkst_C, only : mpack
  use funcon_C, only : a0, ev
  implicit none
  integer, intent(in) :: n, nfirst(n), nlast(n)
  double precision, intent(inout) :: f(mpack)
  double precision, intent(in) :: ptot(mpack)
  integer :: i, k
  double precision, allocatable :: qe(:), v(:)
  allocate(qe(n), v(n))
  do i = 1, n
    qe(i) = 0.d0
    do k = nfirst(i), nlast(i)
      qe(i) = qe(i) + ptot((k*(k + 1))/2)
    end do
  end do
  call ewald_potential(n, qe, v)
  v = v*ev*a0
  do i = 1, n
    do k = nfirst(i), nlast(i)
      f((k*(k + 1))/2) = f((k*(k + 1))/2) + v(i)
    end do
  end do
  deallocate(qe, v)
end subroutine ewald_fock_conventional

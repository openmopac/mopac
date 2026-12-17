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

subroutine diagg (fao, nocc, nvir, idiagg, partp, indi)
!**********************************************************************
!
!  This is the most important operation of MOZYME - the matrix elements
!  involving occupied and virtual LMO's are annihilated by a single pass
!  Euler rotation.
!
!**********************************************************************
    use MOZYME_C, only: icocc_dim, fmo, ifmo, fmo_dim
    use common_arrays_C, only: eigs, p
    use molkst_C, only : mpack, norbs, numat
!
    implicit none
    integer, intent (in) :: idiagg, nocc, nvir, indi
    double precision, dimension (mpack), intent (inout) :: partp
    double precision, dimension (mpack), intent (in) :: fao
!
    integer :: nij, alloc_stat
    logical, dimension (:), allocatable :: latoms
    integer, dimension (:), allocatable :: iused
    double precision, dimension(:), allocatable :: storei, storej, ws, aov, aocc, avir
    allocate (storei(norbs), storej(norbs), ws(norbs), aov(numat), &
         & avir(norbs), aocc(Max(1, icocc_dim)), iused(numat), latoms(numat), &
         & stat=alloc_stat)
    if (alloc_stat /= 0) then
      call mopend("Insufficient memory to run DIAGG")
      return
    end if
    nij = fmo_dim
    call times_mark (" DIAGG allocated")
!**********************************************************************
!
!  In diagg1, all significant matrix elements are constructed.  These
!  nij elements are stored in fmo, and their indices are stored in ifmo.
!
!**********************************************************************

!
    call diagg1 (fao, nocc, nvir,  eigs(nocc+1:), ws, latoms,  ifmo, fmo, &
     & fmo_dim, nij, idiagg, avir, aocc, aov)
!
!**********************************************************************
!
!  In diagg2, the significant matrix elements are annihilated by a two by
!  two rotation.
!
!**********************************************************************

    call diagg2 (nocc, nvir, eigs(nocc+1:), iused, latoms, nij, idiagg, storei, storej)
!
    call density_for_MOZYME (p, indi, nocc, partp)
    call times_mark (" After DENSITY")
!
    deallocate (storei, storej, ws, aov, avir, aocc, iused, latoms)
    return
end subroutine diagg

subroutine times_mark (label)
!  Finer TIMES timers (diagnostic): call timer only when the TIMES keyword is set.
  use molkst_C, only : keywrd, numcal
  implicit none
  character (len=*), intent (in) :: label
  logical, save :: on = .false.
  integer, save :: icalcn = -1
  if (icalcn /= numcal) then
    icalcn = numcal
    on = (index(keywrd, " TIMES") /= 0)
  end if
  if (on) call timer (label)
end subroutine times_mark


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

subroutine eimp ()
!
!   Store in the s-s location of array p the value of the Fock terms relating
!   atom A and atom B, for all pairs of atoms.  This quantity will be used by
!   the diagonalizer
!
  use molkst_C, only: numat
  use common_arrays_C, only : p, f
  use MOZYME_C, only : iorbs, lijbo, pl_ptr, pl_j, pl_ij
  implicit none
  integer :: i, j, k, l, m, n
  double precision :: sum
  integer, external :: ijbo
  !
  !  OpenMP: each (i, j) block writes only its own element p(k+1).
  !
  if (lijbo) then
    !  Only the pairs with ijbo(i,j) >= 0 (pair lists from mozyme_pair_lists)
!$omp parallel do schedule(dynamic, 16) private(i, k, l, m, n, sum)
    do i = 1, numat
      do n = pl_ptr(i), pl_ptr(i+1) - 1
        k = pl_ij(n)
        l = iorbs(i) * iorbs(pl_j(n))
        if (l /= 0) then
          l = k + l
          sum = 0.d0
          do m = k + 1, l
            sum = sum + f(m) ** 2
          end do
          p(k+1) = sum
        end if
      end do
    end do
!$omp end parallel do
    return
  end if
!$omp parallel do schedule(dynamic, 16) private(i, j, k, l, m, sum)
  do i = 1, numat
    do j = 1, i - 1
      k = ijbo (i, j)
      if (k >= 0) then
        l = iorbs(i) * iorbs(j)
        if (l /= 0) then
          l = k + l
          sum = 0.d0
          do m = k + 1, l
            sum = sum + f(m) ** 2
          end do
          p(k+1) = sum
        end if
      end if
    end do
  end do
!$omp end parallel do
end subroutine eimp

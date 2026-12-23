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

double precision function helecz ()
!
!   Return the total electronic energy,
!   from e = 0.5P(H + F)
!
    use molkst_C, only: numat
    use MOZYME_C, only : iorbs, lijbo, nijbo, pl_ptr, pl_j, pl_ij
    use common_arrays_C, only : p, h, f
!$  use omp_lib
    use molkst_C, only: omp_paths
    implicit none
    integer :: i, j, k, l, l1, l2, m, n
    double precision :: ed, ee
    double precision, allocatable :: ee_a(:), ed_a(:)
    integer :: nt
    integer, external :: ijbo
    nt = 1
!$  nt = omp_get_max_threads()
    if (.not. omp_paths) then
    ed = 0.0d00
    ee = 0.0d00
    do i = 1, numat
      if (lijbo) then
        !  Only the pairs with ijbo(i,j) >= 0, in the same (ascending j) order
        do n = pl_ptr(i), pl_ptr(i+1) - 1
          k = pl_ij(n)
          l = k + iorbs(i) * iorbs(pl_j(n))
          do m = k + 1, l
            ee = ee + p(m) * (h(m)+f(m))
          end do
        end do
        k = nijbo (i, i)
      else
      do j = 1, i - 1
          k = ijbo (i, j)
          if (k >= 0) then
            l = k + iorbs(i) * iorbs(j)
            do m = k + 1, l
              ee = ee + p(m) * (h(m)+f(m))
            end do
          end if
      end do
        k = ijbo (i, i)
      end if
        do l1 = 1, iorbs(i)
          do l2 = 1, l1 - 1
            k = k + 1
            ee = ee + p(k) * (h(k)+f(k))
          end do
          k = k + 1
          ed = ed + p(k) * (h(k)+f(k))
        end do
    end do
    else
    !
    !  OpenMP: each atom's terms are summed on their own, then added in atom
    !  order, so the result does not depend on the number of threads.
    !
    allocate (ee_a(numat), ed_a(numat))
!$omp parallel do schedule(dynamic, 16) private(i, j, k, l, l1, l2, m, n, ee, ed)
    do i = 1, numat
      ed = 0.0d00
      ee = 0.0d00
      if (lijbo) then
        do n = pl_ptr(i), pl_ptr(i+1) - 1
          k = pl_ij(n)
          l = k + iorbs(i) * iorbs(pl_j(n))
          do m = k + 1, l
            ee = ee + p(m) * (h(m)+f(m))
          end do
        end do
        k = nijbo (i, i)
      else
      do j = 1, i - 1
          k = ijbo (i, j)
          if (k >= 0) then
            l = k + iorbs(i) * iorbs(j)
            do m = k + 1, l
              ee = ee + p(m) * (h(m)+f(m))
            end do
          end if
      end do
        k = ijbo (i, i)
      end if
        do l1 = 1, iorbs(i)
          do l2 = 1, l1 - 1
            k = k + 1
            ee = ee + p(k) * (h(k)+f(k))
          end do
          k = k + 1
          ed = ed + p(k) * (h(k)+f(k))
        end do
      ee_a(i) = ee
      ed_a(i) = ed
    end do
!$omp end parallel do
    ed = 0.0d00
    ee = 0.0d00
    do i = 1, numat
      ee = ee + ee_a(i)
      ed = ed + ed_a(i)
    end do
    deallocate (ee_a, ed_a)
    end if
    ee = ee + .5d00 * ed
    helecz = ee
end function helecz

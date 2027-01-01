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

program auto_threads_test
!
!  The number of threads that THREADS=AUTO chooses, and the number of cores it finds
!
  use auto_threads_C, only : threads_for, cores_available, lib_mkl, lib_openblas, lib_accelerate
  implicit none
  integer, external :: omp_get_num_procs
  integer :: i, n, last, bad
!                                 orbitals: 6   99  100  192  499  500  768 2048 4999 5000 24576 1000000
  integer, parameter :: norbs(12)     = [   6,  99, 100, 192, 499, 500, 768, 2048, 4999, 5000, 24576, 1000000]
  integer, parameter :: mozyme(12)    = [   1,   1,   8,  10,  13,  13,  16,   22,   29,   29,    49,      64]
  integer, parameter :: dense(12)     = [   1,   1,   4,   4,   4,   8,   8,    8,    8,   16,    16,      16]
  integer, parameter :: openblas(12)  = [   1,   1,   4,   4,   4,   4,   4,    4,    4,   16,    16,      16]
  integer, parameter :: accelerate(12)= [   1,   1,   2,   2,   2,   2,   2,    2,    2,    2,     2,       2]
  bad = 0
  do i = 1, size(norbs)
    call check ("MOZYME", norbs(i), threads_for(norbs(i), .true., lib_mkl), mozyme(i))
    call check ("MOZYME, Accelerate", norbs(i), threads_for(norbs(i), .true., lib_accelerate), mozyme(i))
    call check ("conventional", norbs(i), threads_for(norbs(i), .false., lib_mkl), dense(i))
    call check ("MOZYME, OpenBLAS", norbs(i), threads_for(norbs(i), .true., lib_openblas), mozyme(i))
    call check ("conventional, OpenBLAS", norbs(i), threads_for(norbs(i), .false., lib_openblas), openblas(i))
    call check ("conventional, Accelerate", norbs(i), threads_for(norbs(i), .false., lib_accelerate), accelerate(i))
  end do
!
!  A larger system never gets fewer threads
!
  last = 1
  do i = 1, 200000, 7
    n = threads_for(i, .true., lib_mkl)
    if (n < last) bad = bad + 1
    last = n
  end do
  n = cores_available()
  write (*, '(a,i0,a,i0,a)') "cores available: ", n, " (", omp_get_num_procs(), " logical processors)"
  if (n < 1 .or. n > omp_get_num_procs()) bad = bad + 1
  if (cores_available() /= n) bad = bad + 1
  if (bad > 0) then
    write (*, '(i0,a)') bad, " ERRORS"
    stop 1
  end if
  write (*, '(a)') "all passed"
contains
  subroutine check (name, norb, found, expected)
    character (len=*), intent (in) :: name
    integer, intent (in) :: norb, found, expected
    if (found == expected) return
    write (*, '(a,": ",i0," orbitals: ",i0," threads, expected ",i0)') name, norb, found, expected
    bad = bad + 1
  end subroutine check
end program auto_threads_test

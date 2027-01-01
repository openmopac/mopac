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

subroutine set_auto_threads
!
!  Set the number of threads for a job with THREADS=AUTO, once the number of orbitals is known
!
  use molkst_C, only : norbs, mozyme
  use chanel_C, only : iw
  use auto_threads_C, only : threads_for, cores_available, env_limit, lib_mkl, lib_openblas, lib_accelerate
  implicit none
#ifdef _OPENMP
  logical, external :: openblas_found
  integer :: n, library
  library = lib_mkl
#ifdef MOPAC_ACCELERATE
  library = lib_accelerate
#endif
  if (openblas_found()) library = lib_openblas
  n = min(threads_for(norbs, mozyme, library), cores_available(), env_limit)
  call omp_set_num_threads(n)
  call openblas_threads(n)
#ifdef MKL
  call mkl_set_num_threads(n)
#endif
  write (iw, '(10x, "THREADS=AUTO: NUMBER OF THREADS =", i0, " (", i0, " ORBITALS, ", i0, " CORES AVAILABLE)",/)') &
    n, norbs, cores_available()
#endif
end subroutine set_auto_threads

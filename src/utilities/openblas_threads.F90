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

subroutine openblas_threads(num_threads)
!
!  Tell OpenBLAS to use num_threads threads.
!
!  OpenBLAS can be built with its own (pthreads) threads instead of OpenMP, as it is for Linux by conda-forge
!  and by Debian and Ubuntu.  It then ignores omp_set_num_threads, and uses all the cores unless an environment
!  variable limits it.
!
!  If the user has set OPENBLAS_NUM_THREADS, that is left in charge of OpenBLAS.
!
  use iso_c_binding, only : c_int, c_funptr, c_associated, c_f_procpointer
  implicit none
  integer, intent (in) :: num_threads
  interface
    subroutine set_num_threads(n) bind(c)
      import :: c_int
      integer (c_int), value :: n
    end subroutine set_num_threads
    subroutine find_openblas(address)
      import :: c_funptr
      type (c_funptr), intent (out) :: address
    end subroutine find_openblas
  end interface
  type (c_funptr) :: address
  procedure (set_num_threads), pointer :: openblas_set_num_threads
  integer :: length
  call get_environment_variable("OPENBLAS_NUM_THREADS", length=length)
  if (length > 0) return
  call find_openblas (address)
  if (.not. c_associated(address)) return
  call c_f_procpointer(address, openblas_set_num_threads)
  call openblas_set_num_threads(int(num_threads, c_int))
end subroutine openblas_threads

logical function openblas_found()
!
!  True if the matrix library is OpenBLAS, as far as that can be found out
!
  use iso_c_binding, only : c_funptr, c_associated
  implicit none
  interface
    subroutine find_openblas(address)
      import :: c_funptr
      type (c_funptr), intent (out) :: address
    end subroutine find_openblas
  end interface
  type (c_funptr) :: address
  call find_openblas (address)
  openblas_found = c_associated(address)
end function openblas_found

subroutine find_openblas(address)
!
!  The address of OpenBLAS' function openblas_set_num_threads, or null if it is not there.
!
!  Which BLAS library is used can be decided after MOPAC is built (conda-forge lets the user choose), so look
!  for the function when MOPAC runs.
!
  use iso_c_binding, only : c_intptr_t, c_funptr, c_null_funptr, c_char, c_null_char
  implicit none
  type (c_funptr), intent (out) :: address
#ifdef MOPAC_DLSYM
  interface
    function dlsym(handle, name) bind(c, name="dlsym")
      import :: c_intptr_t, c_char, c_funptr
      integer (c_intptr_t), value :: handle
      character (kind=c_char), intent (in) :: name(*)
      type (c_funptr) :: dlsym
    end function dlsym
  end interface
!
!  RTLD_DEFAULT: search all the libraries that MOPAC uses
!
#ifdef MOPAC_DLSYM_APPLE
  integer (c_intptr_t), parameter :: rtld_default = -2_c_intptr_t
#else
  integer (c_intptr_t), parameter :: rtld_default = 0_c_intptr_t
#endif
  address = dlsym(rtld_default, "openblas_set_num_threads"//c_null_char)
#else
  address = c_null_funptr
#endif
end subroutine find_openblas

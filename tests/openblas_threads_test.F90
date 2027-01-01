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

program openblas_threads_test
!
!  Run the MOPAC input file named on the command line, then check that OpenBLAS was left with the number of
!  threads in the environment variable EXPECTED_THREADS.  Without OpenBLAS there is nothing to check.
!
  use iso_c_binding, only : c_int, c_intptr_t, c_funptr, c_associated, c_f_procpointer, c_char, c_null_char
  implicit none
  interface
    subroutine run_mopac() bind(c)
    end subroutine run_mopac
    function dlsym(handle, name) bind(c, name="dlsym")
      import :: c_intptr_t, c_char, c_funptr
      integer (c_intptr_t), value :: handle
      character (kind=c_char), intent (in) :: name(*)
      type (c_funptr) :: dlsym
    end function dlsym
    function get_num_threads() bind(c)
      import :: c_int
      integer (c_int) :: get_num_threads
    end function get_num_threads
  end interface
#ifdef MOPAC_DLSYM_APPLE
  integer (c_intptr_t), parameter :: rtld_default = -2_c_intptr_t
#else
  integer (c_intptr_t), parameter :: rtld_default = 0_c_intptr_t
#endif
  type (c_funptr) :: address
  procedure (get_num_threads), pointer :: openblas_get_num_threads
  character (len=20) :: text
  integer :: before, after, expected
  logical, external :: openblas_found
  call get_environment_variable("EXPECTED_THREADS", text)
  read (text, *) expected
  address = dlsym(rtld_default, "openblas_get_num_threads"//c_null_char)
  if (openblas_found() .neqv. c_associated(address)) then     ! THREADS=AUTO depends on it
    write (*,'(a,l2,a,l2)') "openblas_found: ", openblas_found(), ", expected: ", c_associated(address)
    error stop 1
  end if
  if (.not. c_associated(address)) then
    write (*,'(a)') "This MOPAC does not use OpenBLAS: nothing to check"
    stop
  end if
  call c_f_procpointer(address, openblas_get_num_threads)
  before = openblas_get_num_threads()
  call run_mopac
  after = openblas_get_num_threads()
  write (*,'(3(a,i0))') "OpenBLAS threads before the job: ", before, ", after: ", after, ", expected: ", expected
  if (after /= expected) error stop 1
end program openblas_threads_test

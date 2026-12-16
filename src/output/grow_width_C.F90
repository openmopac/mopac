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

module grow_width_C
!
!  Columns of numbers that widen when a number needs more room but never narrow,
!  so that the lines of a table (e.g. the SCF iterations printed with PL) stay
!  aligned without wide fixed fields or fields of asterisks.
!
!  The caller keeps one integer per column holding its current width; set it to 0
!  to start a new table.
!
  implicit none
  private
  public :: grow_f
contains
  function grow_f(x, ndec, width) result(s)
!
!  x written with ndec decimals, right-justified in a field of "width" characters.
!  If x needs more room, "width" grows to fit it, and stays at that size.
!
    double precision, intent(in) :: x
    integer, intent(in) :: ndec
    integer, intent(inout) :: width
    character(len=:), allocatable :: s
    character(len=64) :: buf
    character(len=16) :: fmt
    integer :: n
    write (fmt, "('(f64.',i0,')')") ndec
    write (buf, fmt) x
    buf = adjustl(buf)
    n = len_trim(buf)
    width = max(width, n)
    s = repeat(' ', width - n)//buf(:n)
  end function grow_f
end module grow_width_C

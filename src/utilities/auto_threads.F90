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

module auto_threads_C
!
!  THREADS=AUTO: choose the number of threads from the size and kind of the calculation.
!
!  threads_for      the rule: a number of threads that gives most of the speed without wasting many cores
!  cores_available  the number of physical cores this job may use
!  env_limit        OMP_NUM_THREADS, if it is set: THREADS=AUTO never uses more threads than that
!
  implicit none
  private
  public :: threads_for, cores_available, env_limit
  integer, save :: env_limit = huge(1)
  integer, save :: ncores = 0
  integer, parameter :: max_cpu = 8192
!
!  The matrix library: its speed on several threads matters for a conventional SCF
!
  integer, parameter, public :: lib_mkl = 1, lib_openblas = 2, lib_accelerate = 3
contains

  integer function threads_for(norbs, mozyme, library)
!
!  Fitted to timings of water clusters, periodic water, crystals and a protein, 96 to 12,288 atoms, on a
!  64-core AMD EPYC 7763 (December 2026), with the MKL library and each thread tied to a core.
!
!  - Below 100 orbitals a calculation takes too little time to be worth sharing out.
!  - MOZYME: the useful number of threads grows slowly, about as the cube root of the size.
!  - Conventional SCF: the time goes into dense matrices.  Below about 2,000 orbitals more than 8 threads
!    hardly make it faster.  With MKL, 8 threads are about 3 to 3.6 times as fast as one.  OpenBLAS gains
!    less: 8 threads are 1.9 to 2.6 times as fast as one, and 14 to 32% faster than 4 threads, so it gets 4.
!    At 6,144 orbitals its 16 threads are 3.9 times as fast as one and 1.7 times as fast as 4.
!    Apple's Accelerate library uses the matrix units of the processor, which the cores share, so there
!    more than 2 threads hardly help.
!
!  A library that is not known is treated as MKL.
!
    integer, intent (in) :: norbs, library
    logical, intent (in) :: mozyme
    if (norbs < 100) then
      threads_for = 1
    else if (mozyme) then
      threads_for = min(64, nint(1.7d0*dble(norbs)**(1.d0/3.d0)))
    else if (library == lib_accelerate) then
      threads_for = 2
    else if (norbs < 500) then
      threads_for = 4
    else if (norbs < 5000) then
      threads_for = 8
      if (library == lib_openblas) threads_for = 4
    else
      threads_for = 16
    end if
  end function threads_for

  integer function cores_available()
!
!  Found once, and before the first parallel region: after it, this thread can be tied to one core
!  (OMP_PROC_BIND), and the operating system would then report only that one.
!
#ifdef _OPENMP
    integer, external :: omp_get_num_procs, omp_get_thread_limit
#endif
    integer :: ncpu, nlisted, nphys, smt
    if (ncores == 0) then
      call find_cores (nlisted, nphys, smt)
      ncpu = max(1, nlisted)
#ifdef _OPENMP
      ncpu = max(1, omp_get_num_procs())
#endif
      if (nphys == 0) then
        ncores = ncpu                          ! not known: count every logical processor as a core
      else if (nlisted > 0 .and. nlisted < ncpu) then
        ncores = max(1, ncpu/max(1, smt))      ! this thread is already tied to some of the processors
      else
        ncores = min(nphys, ncpu)
      end if
      ncores = max(1, min(ncores, container_limit()))
#ifdef _OPENMP
      ncores = max(1, min(ncores, omp_get_thread_limit()))
#endif
    end if
    cores_available = ncores
  end function cores_available

#if defined(MOPAC_MAC)
  subroutine find_cores (nlisted, nphys, smt)
!
!  Performance cores if the processor has two kinds (Apple silicon), otherwise all physical cores
!
    use iso_c_binding, only : c_int, c_size_t, c_ptr, c_char, c_null_char, c_null_ptr
    integer, intent (out) :: nlisted, nphys, smt
    interface
      function sysctlbyname(name, val, length, newp, newlen) bind(c, name="sysctlbyname")
        import :: c_int, c_size_t, c_ptr, c_char
        character (kind=c_char), intent (in) :: name(*)
        integer (c_int), intent (inout) :: val
        integer (c_size_t), intent (inout) :: length
        type (c_ptr), value :: newp
        integer (c_size_t), value :: newlen
        integer (c_int) :: sysctlbyname
      end function sysctlbyname
    end interface
    integer (c_int) :: n
    integer (c_size_t) :: length
    nlisted = 0
    smt = 1
    n = 0
    length = 4
    if (sysctlbyname("hw.perflevel0.physicalcpu"//c_null_char, n, length, c_null_ptr, 0_c_size_t) /= 0) n = 0
    if (n < 1) then
      length = 4
      if (sysctlbyname("hw.physicalcpu"//c_null_char, n, length, c_null_ptr, 0_c_size_t) /= 0) n = 0
    end if
    nphys = max(0, int(n))
  end subroutine find_cores
#elif defined(WIN32)
  subroutine find_cores (nlisted, nphys, smt)
!
!  Count the processor cores that Windows lists
!
    use iso_c_binding, only : c_int, c_intptr_t, c_int64_t
    integer, intent (out) :: nlisted, nphys, smt
    type, bind(c) :: processor_information
      integer (c_intptr_t) :: mask
      integer (c_int) :: relationship
      integer (c_int) :: padding
      integer (c_int64_t) :: details(2)
    end type processor_information
    interface
      function GetLogicalProcessorInformation(buffer, length) bind(c, name="GetLogicalProcessorInformation")
        import :: c_int, processor_information
        type (processor_information), intent (inout) :: buffer(*)
        integer (c_int), intent (inout) :: length
        integer (c_int) :: GetLogicalProcessorInformation
      end function GetLogicalProcessorInformation
    end interface
    integer, parameter :: entry_bytes = 32, max_entries = 4096
    type (processor_information), allocatable :: info(:)
    integer (c_int) :: length
    nlisted = 0
    smt = 1
    nphys = 0
    allocate (info(max_entries))
    length = entry_bytes*max_entries
    if (GetLogicalProcessorInformation(info, length) /= 0) &
      nphys = count(info(1:min(max_entries, length/entry_bytes))%relationship == 0)
    deallocate (info)
  end subroutine find_cores
#else
  subroutine find_cores (nlisted, nphys, smt)
!
!  Linux: the processors this job may use (a batch system can allow only some of them), and how they pair
!  up into cores.  Everything is 0 (smt: 1) if that cannot be read.
!
    integer, intent (out) :: nlisted, nphys, smt
    logical, allocatable :: allowed(:), siblings(:)
    character (len=max_cpu) :: line
    character (len=80) :: path
    integer :: i, j, lu, ios
    nlisted = 0
    nphys = 0
    smt = 1
    allocate (allowed(0:max_cpu - 1), siblings(0:max_cpu - 1))
    allowed = .false.
    open (newunit=lu, file="/proc/self/status", status="old", action="read", iostat=ios)
    if (ios /= 0) return
    do
      read (lu, '(a)', iostat=ios) line
      if (ios /= 0) exit
      if (line(:18) == "Cpus_allowed_list:") then
        call read_list (line(19:), allowed)
        exit
      end if
    end do
    close (lu)
    nlisted = count(allowed)
    do i = 0, max_cpu - 1
      if (.not. allowed(i)) cycle
      write (path, '(a,i0,a)') "/sys/devices/system/cpu/cpu", i, "/topology/thread_siblings_list"
      open (newunit=lu, file=trim(path), status="old", action="read", iostat=ios)
      if (ios == 0) then
        read (lu, '(a)', iostat=ios) line
        close (lu)
      end if
      if (ios /= 0) then
        nphys = 0
        return
      end if
      siblings = .false.
      call read_list (line, siblings)
      smt = max(smt, count(siblings))
!
!  Count a core at the first of its processors that is allowed
!
      do j = 0, i
        if (siblings(j) .and. allowed(j)) exit
      end do
      if (j >= i) nphys = nphys + 1
    end do
  end subroutine find_cores

  subroutine read_list (text, set)
!
!  Read a list of processors such as 0-7,64-71 or 0,2,5
!
    character (len=*), intent (in) :: text
    logical, intent (inout) :: set(0:)
    integer :: i, k, n, first
    logical :: digits, range
    n = 0
    first = 0
    digits = .false.
    range = .false.
    do i = 1, len_trim(text) + 1
      k = -1
      if (i <= len_trim(text)) k = index("0123456789", text(i:i)) - 1
      if (k >= 0) then
        n = min(10*n + k, max_cpu)
        digits = .true.
      else
        if (i <= len_trim(text)) then
          if (text(i:i) == "-" .and. digits) then
            first = n
            range = .true.
            n = 0
            digits = .false.
            cycle
          end if
        end if
        if (digits) then
          if (.not. range) first = n
          set(min(first, size(set)):min(n, size(set) - 1)) = .true.
        end if
        n = 0
        digits = .false.
        range = .false.
      end if
    end do
  end subroutine read_list
#endif

  integer function container_limit()
!
!  A container can be limited to a share of the processors' time: the file then holds the time allowed in
!  each period and the period, for example "200000 100000" for two cores, or "max 100000" for no limit.
!
    character (len=80) :: line
    integer :: lu, ios
    double precision :: quota, period
    container_limit = huge(1)
    open (newunit=lu, file="/sys/fs/cgroup/cpu.max", status="old", action="read", iostat=ios)
    if (ios /= 0) return
    read (lu, '(a)', iostat=ios) line
    close (lu)
    if (ios /= 0 .or. index(line, "max") > 0) return
    read (line, *, iostat=ios) quota, period
    if (ios == 0 .and. quota > 0.d0 .and. period > 0.d0) container_limit = max(1, int(min(quota/period, 1.d6)))
  end function container_limit
end module auto_threads_C

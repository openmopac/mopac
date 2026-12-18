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

subroutine tidy (nmos_loc, nc, ic, n01, c, n02, nnc_loc, ncmo, ln, mn, mode)
    use MOZYME_C, only: iorbs, jopt, thresh, numred
    use molkst_C, only: numat, step_num, step_num0, norbs, moperr, keywrd, numcal, use_disk
    use chanel_C, only: iw
    implicit none
    integer, intent (in) :: mode,  n02, nmos_loc
    integer, intent (inout) :: n01
    integer, intent (out) :: ln, mn
    integer, dimension (n01), intent (inout) :: ic
    integer, dimension (nmos_loc), intent (inout) :: nc, ncmo, nnc_loc
    double precision, dimension (n02), intent (inout) :: c
!
    integer :: alloc_stat
    logical, save :: debug, large
    integer :: icalcn = 0
    integer, save :: ireset
    integer :: i, in, isnew, ispace, j, j1, jdash, jsav, jspace, jtop, &
         & k, ll, mdash, mm, momax, momin, msav, mtop, n
    integer :: nmol = 0
    double precision :: sum
    integer, dimension(:), allocatable :: iused, jused, kused, lused
    !
    !  Scratch for the threaded compression, kept between calls (grown when needed)
    !
    integer, dimension(:), allocatable, save :: ic_s, nkeep, nckeep, new_nnc, new_ncmo
    double precision, dimension(:), allocatable, save :: c_s
    integer, dimension (2) :: imode
    data imode / 2 * 0 /
    allocate (iused(norbs), jused(norbs), kused(norbs), lused(norbs), &
         & stat=alloc_stat)
    if (alloc_stat /= 0) then
      call memory_error ("tidy")
      goto 100
    end if
   !
    if (numcal /= icalcn) then
      icalcn = numcal
      debug = (Index (keywrd, " TIDY") /= 0)
      large = (Index (keywrd, " LARGE") /= 0)
    end if
    if (nmos_loc == 0) return
    isnew = 0
    if (nmol /= numcal) then
      !
      !  A new molecule.  Therefore, set IMODE to step_num to prevent
      !  SELMOS from being called.
      !
      imode(1) = step_num
      imode(2) = step_num
      ireset = 0
    end if
    do
      !
      !  COMPRESS  IC AND C
      !
      !  Each LMO is compressed independently, in two threaded passes: count the atoms
      !  (and coefficients) kept, then copy them, at offsets from a prefix sum, into the
      !  scratch arrays ic_s and c_s.  The arithmetic, and so the result, is the same as
      !  compressing in place one LMO after another.
      !
      ireset = ireset - 1
      if (ireset == 0) then
        thresh = thresh * 100.d0
      end if
      momax = 0
      momin = 10000
      do i = 1, nmos_loc
        momax = Max (momax, nc(i))
        momin = Min (momin, nc(i))
      end do
      call tidy_grow_int (nkeep, nmos_loc)
      call tidy_grow_int (nckeep, nmos_loc)
      call tidy_grow_int (new_nnc, nmos_loc)
      call tidy_grow_int (new_ncmo, nmos_loc)
!$omp parallel do schedule(dynamic, 256) private(i, j, j1, k, ll, mm, n, in, sum)
      do i = 1, nmos_loc
        ll = nnc_loc(i)
        mm = ncmo(i)
        in = 0
        n = 0
        do j1 = 1, nc(i)
          j = ic(ll + j1)
          sum = 0.d0
          do k = 1, iorbs(j)
            sum = sum + c(mm + k) ** 2
          end do
          mm = mm + iorbs(j)
          if (sum > thresh) then
            in = in + 1
            n = n + iorbs(j)
          end if
        end do
        nkeep(i) = in
        nckeep(i) = n
      end do
!$omp end parallel do
      ln = 0
      mn = 0
      do i = 1, nmos_loc
        new_nnc(i) = ln
        new_ncmo(i) = mn
        ln = ln + nkeep(i)
        mn = mn + nckeep(i)
        iused(i) = mn
      end do
      call tidy_grow_int (ic_s, ln)
      call tidy_grow_dble (c_s, mn)
!$omp parallel do schedule(dynamic, 256) private(i, j, j1, k, ll, mm, n, in, sum)
      do i = 1, nmos_loc
        ll = nnc_loc(i)
        mm = ncmo(i)
        in = new_nnc(i)
        n = new_ncmo(i)
        do j1 = 1, nc(i)
          j = ic(ll + j1)
          sum = 0.d0
          do k = 1, iorbs(j)
            sum = sum + c(mm + k) ** 2
          end do
          if (sum > thresh) then
            in = in + 1
            ic_s(in) = j
            do k = 1, iorbs(j)
              c_s(n + k) = c(mm + k)
            end do
            n = n + iorbs(j)
          end if
          mm = mm + iorbs(j)
        end do
      end do
!$omp end parallel do
      do i = 1, nmos_loc
        nnc_loc(i) = new_nnc(i)
        ncmo(i) = new_ncmo(i)
        nc(i) = nkeep(i)
      end do
      !
      !   Do the LMOs of the SCF need to be put at the start of the storage?
      !
      if (isnew /= 0 .or. step_num <= 1+step_num0 .or. step_num == imode(mode)) exit
      isnew = 2
      if (numred >= numat-1) then
        isnew = 1
      end if
      imode(mode) = step_num
      if (isnew == 2) then
         !
         !   Move LMO's for atoms in JOPT to start of storage space
         !
        call tidy_copy_back ()
        call selmos (nmos_loc, nc, ic, n01, c, n02, nnc_loc, ncmo, ln, mn, &
       & iused, jopt, jused, kused, lused, mode)
      else
        exit
      end if
    end do
   !
   !   DIVIDE AVAILABLE SPACE EQUALLY AMONG THE LMO'S
   !
    ispace = (n01-ln) / nmos_loc
    jspace = (n02-mn) / nmos_loc
   !
   !   LN     = Highest address in IC used
   !            (the end of the compressed LMOs)
   !   LN/NMOS= Average number of atoms in a LMO.
   !   ISPACE = Average amount of free space that LMOs can expand into.
   !
   !   Is there enough space for LMOs to expand?  If not, stop the run
   !
   !  In order to ensure that the next annihilation step can be run,
   !  the amount of storage for each LMO, (LN/NMOS+ISPACE), should be
   !  more than NUMAT, or ISPACE must be greater than the larger of
   !  20% of the available space and 20. That is, there must be at least
   !  20% unused space for a LMO to expand into.
   !
    i = n01 / nmos_loc
    if (i + ispace < numat .and. ispace < Max (i/5, 20)) then
      call tidy_copy_back ()
      if (use_disk) call pinout (1, .false.)
  !    write (iw, "(/,A,/,A,I8)") &
  !   & " There is not enough unused space left to ensure ", &
  !   & " that the next iteration can be done.  New memory being allocated:", &
  !   & Nint (n01*0.2)
      moperr = .true.
      return
    end if
    if (ispace > numat .and. jspace > nmos_loc) then
      !
      !   There is more than enough space to guarantee that every LMO can
      !   be filled completely, therefore:
      ispace = 0
      jspace = 0
      if (debug) then
        write (iw, "(6(A,I5))") " MAX.:", momax, " MIN.:", momin, " AVE. IC:", &
       & ln / nmos_loc, " AVE. C:", mn / nmos_loc
      end if
    else if (debug) then
      write (iw, "(6(A,I5))") " MAX.:", momax, " MIN.:", momin, " AVE. IC:", &
           & ln / nmos_loc, " AVE. C:", mn / nmos_loc, " FREE IC:", &
           & ispace, " FREE C:", jspace
    end if
    !
    !  Spread the compressed LMOs over the whole of IC and C.  The new addresses are
    !  found first (a cheap scalar loop, from the last LMO down, as before); then each
    !  LMO is copied from the scratch arrays to its place, in parallel.
    !
    jtop = n01
    mtop = n02
    jsav = n01 - ln - ispace * nmos_loc
    msav = n02 - mn - jspace * nmos_loc
    do i = nmos_loc, 2, -1
      j = Min (nc(i)+ispace, numat)
      if (j < nc(i)+ispace) then
         !
         !   Some space is unused - save it for later
         !
        jsav = jsav + nc(i) + ispace - j
        jtop = jtop - j
      else
         !
         !  USE UP SOME OF THE SAVED SPACE
         !
        jdash = Min (numat, Max (jsav, 0)+j)
        jtop = jtop - jdash
        jsav = jsav - jdash + j
      end if
      nnc_loc(i) = jtop
      n = iused(i) - iused(i-1)
      j = Min (n+jspace, norbs)
      if (j < n+jspace) then
         !
         !   Some space is unused - save it for later
         !
        msav = msav + n + jspace - j
        mtop = mtop - j
      else
         !
         !  USE UP SOME OF THE SAVED SPACE
         !
        mdash = Min (norbs, Max (msav, 0)+j)
        mtop = mtop - mdash
        msav = msav - mdash + j
      end if
      ncmo(i) = mtop
    end do
!$omp parallel do schedule(dynamic, 256) private(i, k)
    do i = 1, nmos_loc
      do k = 1, nc(i)
        ic(nnc_loc(i) + k) = ic_s(new_nnc(i) + k)
      end do
      do k = 1, nckeep(i)
        c(ncmo(i) + k) = c_s(new_ncmo(i) + k)
      end do
    end do
!$omp end parallel do
    if (debug .and. large) then
      !
      !   PRINT ADDRESSES SET UP BY TIDY
      !
      write (iw,*) " ADDRESSES IN TIDY"
      write (iw, "(A)") "               NNC       NC     NCMO "
      do i = 1, nmos_loc
        write (iw, "(7I9)") i, nnc_loc (i), nc (i), ncmo (i)
      end do
      write (iw,*) " Contents of IC"
      do i = 1, nmos_loc
        write (iw, "(I4,I7,18I4,10(/,I11,18I4))") i, (ic(j), j=nnc_loc(i)+1, &
       & nnc_loc(i)+nc(i))
      end do
    end if
    if (mode == 2) then
      nmol = numcal
    end if
   !
    deallocate (iused, jused, kused, lused)
100 continue
  contains
    subroutine tidy_copy_back ()
    !
    !  Put the compressed LMOs (in the scratch arrays) at the start of IC and C, as the
    !  in-place compression did, for SELMOS and for the caller when space runs out.
    !
      integer :: ii
!$omp parallel do schedule(static)
      do ii = 1, ln
        ic(ii) = ic_s(ii)
      end do
!$omp end parallel do
!$omp parallel do schedule(static)
      do ii = 1, mn
        c(ii) = c_s(ii)
      end do
!$omp end parallel do
    end subroutine tidy_copy_back
    subroutine tidy_grow_int (a, n)
  integer, dimension(:), allocatable, intent (inout) :: a
  integer, intent (in) :: n
  if (allocated(a)) then
    if (size(a) >= n) return
    deallocate (a)
  end if
  allocate (a(max(n + n/4, 1)))
    end subroutine tidy_grow_int
    subroutine tidy_grow_dble (a, n)
  double precision, dimension(:), allocatable, intent (inout) :: a
  integer, intent (in) :: n
  if (allocated(a)) then
    if (size(a) >= n) return
    deallocate (a)
  end if
  allocate (a(max(n + n/4, 1)))
    end subroutine tidy_grow_dble
end subroutine tidy

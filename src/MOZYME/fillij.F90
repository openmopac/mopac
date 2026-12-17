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

  subroutine fillij (count)
      use molkst_C, only: numat, natoms, cutofp, id, n2elec, l1u, l2u, l3u, keywrd, mpack, l_ewald, &
        ispd, line
      use common_arrays_C, only : tvec, coord
      use chanel_C, only: iw
      use MOZYME_C, only : cutofs, direct, semidr, &
        nijbo, lijbo, iijj, iij, ij_dim, ijall, numij, morb, iorbs
      use overlaps_C, only : cutof1, cutof2
      use ewald_C, only : ew_rsr2
!
      implicit none
      !
      !***********************************************************************
      !
      ! fillij creates either the array ijbo, if there is enough memory, or
      ! the arrays iijj, ijall, and iij, if there is not enough memory.
      !
      !***********************************************************************
      logical :: count
!
      integer :: i, ii, iloop, io, ip, j, jloop, jo, jp, &
           & kp, lp, ix
      double precision :: r, rmin, rr, x1, x2, x3
      ! OpenMP (periodic systems): the minimum-image distances of a block of
      ! rows are worked out in parallel before the serial loop uses them.
      integer, parameter :: pair_cap = 4000000
      integer :: blk_end, nb, row
      integer, allocatable :: boff(:)
      double precision, allocatable :: rbuf(:)
      save :: ix
      logical :: first
      double precision, dimension (3) :: xj, df
      double precision :: hinv(3,3), det, spacing
      logical :: wrap
      double precision, external :: reada
      logical :: reset
!
      if (.not. allocated(nijbo)) then
        ix = 0
        n2elec = 0
        mpack = 0
        first = .true.
        morb = 4
        if (ispd > 0) morb = 9
      else
!
!   Array nijbo was already allocated, therefore it was filled.  Do not reset mpack1, instead add any new interactions
!   to array nijbo
!
        first = .false.
      end if
!
      if (.not. count) then
        ! Allocate either nijbo or iijj and ijall
        if ( .not. allocated(nijbo)) then
          i = 1
          if (lijbo) then
!
!  Try to allocate memory for a simple square array
!
            allocate (nijbo(numat, numat), stat = i)
            if (i == 0) nijbo(:, :) = 0
          end if
          if (i /= 0) then

!
!  Array nijbo could not be created.  Therefore set lijbo false and
!  create smaller, but more CPU intensive, arrays
!
            lijbo = .false.
            allocate (iijj(ij_dim), ijall(ij_dim), iij(natoms), numij(natoms), &
               & stat = i)
            if (i /= 0) then
              call mopend("There is not enough memory to create the ijbo-type arrays")
              return
            end if
            iijj(:) = 0
            ijall(:) = 0
            iij(:) = 0
            numij(:) = 0
          end if
        end if
      else
        lijbo = .true.
      end if
      !
      !   Set CUTOF values  CUTOF2 = First cutoff (NDDO-dipolar)
      !                     CUTOF1 = Second cutoff (dipolar-point charge)
      !

      call mozyme_cutoffs (cutof1, cutof2, cutofs, reset)
      if (reset) write (iw, "(/,A,F12.4,/)") " CUTOF1 WAS SET SMALLER THAN CUTOF2," // &
             & " RESET TO", Sqrt (cutof1)
      !#aab
      !
      !  With EWALD, the short-range NDDO terms of a pair are summed over the images
      !  within ew_rsr2 (CUTOF2, but at most 9.9 Angstroms when CUTOF2 is unlimited).
      !  Pairs beyond CUTOF2 are pure point charges, which the Ewald sum handles, so
      !  no integrals are stored for them (semidr).
      !
      ew_rsr2 = cutof2
      if (ew_rsr2 > 1.d5) ew_rsr2 = 9.9d0**2
      if (id /= 0 .and. l_ewald) then
        direct = .false.
        semidr = .true.
      else if ((Index (keywrd, " NODIRECT") /= 0) .or. (id /= 0) ) then
        direct = .false.
        semidr = .false.
      else if (Index (keywrd, " SEMIDIRECT") /= 0) then
        direct = .false.
        semidr = .true.
      else
        direct = .true.
        semidr = .true.
      end if
      !#aab - end
      !
      rmin = 100.d0
      !
      !  EWALD: if every distance between opposite faces of the cell is more than twice
      !  CUTOF1, the nearest image of any pair closer than CUTOF1 is found by wrapping the
      !  fractional separation into [-1/2, 1/2), so the image search is not needed.
      !
      wrap = .false.
      if (id == 3 .and. l_ewald) then
        hinv(1,1) = tvec(2,2)*tvec(3,3) - tvec(2,3)*tvec(3,2)
        hinv(1,2) = tvec(1,3)*tvec(3,2) - tvec(1,2)*tvec(3,3)
        hinv(1,3) = tvec(1,2)*tvec(2,3) - tvec(1,3)*tvec(2,2)
        hinv(2,1) = tvec(2,3)*tvec(3,1) - tvec(2,1)*tvec(3,3)
        hinv(2,2) = tvec(1,1)*tvec(3,3) - tvec(1,3)*tvec(3,1)
        hinv(2,3) = tvec(1,3)*tvec(2,1) - tvec(1,1)*tvec(2,3)
        hinv(3,1) = tvec(2,1)*tvec(3,2) - tvec(2,2)*tvec(3,1)
        hinv(3,2) = tvec(1,2)*tvec(3,1) - tvec(1,1)*tvec(3,2)
        hinv(3,3) = tvec(1,1)*tvec(2,2) - tvec(1,2)*tvec(2,1)
        det = tvec(1,1)*hinv(1,1) + tvec(1,2)*hinv(2,1) + tvec(1,3)*hinv(3,1)
        hinv = hinv/det
        wrap = .true.
        do lp = 1, 3
          spacing = 1.d0/sqrt(hinv(lp,1)**2 + hinv(lp,2)**2 + hinv(lp,3)**2)
          if (spacing**2 < 4.d0*cutof1) wrap = .false.
        end do
      end if
      !
      !     Identify atom pairs involved in calculation.  This is done based
      !     on interatomic distance.
      !
      i = 0
      if (id /= 0) allocate (boff(numat), rbuf(Max(pair_cap, numat)))
      blk_end = 0
      do iloop = 1, numat
          if (id /= 0 .and. .not. wrap .and. iloop > blk_end) then
            nb = 0
            row = iloop
            do while (row <= numat)
              if (nb + row - 1 > pair_cap .and. row > iloop) exit
              boff(row) = nb
              nb = nb + row - 1
              row = row + 1
            end do
            blk_end = row - 1
!$omp parallel do schedule(dynamic, 8) private(row, jloop, x1, x2, x3, r, ip, jp, kp, lp, xj, rr)
            do row = iloop, blk_end
              x1 = coord(1, row)
              x2 = coord(2, row)
              x3 = coord(3, row)
              do jloop = 1, row - 1
                r = 1.d10
                do ip = -l1u, l1u
                  do jp = -l2u, l2u
                    do kp = -l3u, l3u
                      do lp = 1, 3
                        xj(lp) = coord(lp, jloop) + tvec(lp, 1) * ip &
                             & + tvec(lp, 2) * jp + tvec(lp, 3) * kp
                      end do
                      rr = (x1-xj(1)) ** 2 + (x2-xj(2)) ** 2 + (x3-xj(3)) ** 2
                      r = Min (r, rr)
                    end do
                  end do
                end do
                rbuf(boff(row)+jloop) = r
              end do
            end do
!$omp end parallel do
          end if
          io = iorbs(iloop)
          i = i + 1
          x1 = coord(1, i)
          x2 = coord(2, i)
          x3 = coord(3, i)
          ii = (io*(io+1)) / 2
          if (first) n2elec = n2elec + ii * ii ! for one-centre two-electron integrals
          if (.not. lijbo .and. .not. count) then
            iij(i) = ix + 1
          end if
          j = 0
          do jloop = 1, iloop - 1
              jo = iorbs(jloop)
              j = j + 1
              if (id == 0) then
                r = (x1-coord(1, j)) ** 2 + (x2-coord(2, j)) ** 2 &
                     & + (x3-coord(3, j)) ** 2
              else if (wrap) then
                xj(1) = coord(1, j) - x1
                xj(2) = coord(2, j) - x2
                xj(3) = coord(3, j) - x3
                do lp = 1, 3
                  df(lp) = hinv(lp,1)*xj(1) + hinv(lp,2)*xj(2) + hinv(lp,3)*xj(3)
                  df(lp) = df(lp) - anint(df(lp))
                end do
                do lp = 1, 3
                  xj(lp) = tvec(lp,1)*df(1) + tvec(lp,2)*df(2) + tvec(lp,3)*df(3)
                end do
                r = xj(1)**2 + xj(2)**2 + xj(3)**2
              else
                r = rbuf(boff(iloop)+jloop)
              end if

              if (r < cutof2) then
                ix = ix + 1
                if (.not. count) then
                  if (lijbo) then
                    if (first .or. nijbo(i,j) < 0) then
                      nijbo(i, j) = mpack
                      nijbo(j, i) = mpack
                    else
                      mpack = mpack - io * jo  !  prevent mpack from being incremented - the element of
                                                 !  nijbo was already set.
                    end if
                  else
                    iijj(ix) = mpack
                    ijall(ix) = j
                  end if
                end if
                mpack = mpack + io * jo
                !
                if ( .not. direct) then
                  n2elec = n2elec + (jo*(jo+1)) / 2 * ii
                end if
                if (r < rmin) then
                  rmin = r
                end if
              else if (r < cutof1) then
                !
                !   USE CHARGES AND DIPOLES
                !
                if ( .not. semidr) then
                  !
                  if (io > 1) then
                    if (jo > 1) then
                      n2elec = n2elec + 7
                    else
                      n2elec = n2elec + 4
                    end if
                  else if (jo > 1) then
                    n2elec = n2elec + 4
                  else
                    n2elec = n2elec + 1
                  end if
                end if !#aab - end
                !
                if (lijbo .and. (.not. count)) then
                  if (first .or. nijbo(i,j) == -1) then
                    nijbo(i, j) = -2
                    nijbo(j, i) = -2
                  end if
                end if
                !#aab
              else
                !
                !  USE POINT CHARGE APPROXIMATION
                !
                if ( .not. semidr) then
                  n2elec = n2elec + 1
                end if
                !
                if (lijbo .and. (.not. count)) then
                  if (first) then
                    nijbo(i, j) = -1
                    nijbo(j, i) = -1
                  end if
                end if
                !#aab
            end if
          end do
          !
          ix = ix + 1
          if (.not. count) then
            if (lijbo) then
              if (first) then
                nijbo(i, i) = mpack
              else
                mpack = mpack - (io*(io+1)) / 2  !  prevent mpack from being incremented - the element of
                                                   !  nijbo was already set.
              end if
            else
              iijj(ix) = mpack
              ijall(ix) = i
              numij(i) = ix
            end if
          end if
          if (id /= 0) then
            n2elec = n2elec + ((io*(io+1))/2) ** 2
          end if
          mpack = mpack + (io*(io+1)) / 2
      end do
      !
      if (id /= 0) deallocate (boff, rbuf)
      if (count) then
        ij_dim = ix
      end if
      !
      !  Leave room for dummy atom integrals and for gradients
      !
      if (n2elec < 2025) then
        n2elec = 2025
      end if
      if (first) then
        n2elec = n2elec + 10
        if (direct .and. ispd == 0) n2elec = n2elec + 100
        if (direct .and. ispd /= 0) n2elec = n2elec + 2025
      end if
      if (id /= 0) then
        n2elec = n2elec * 2
      end if
    end subroutine fillij

  subroutine mozyme_cutoffs (c1, c2, cs, reset)
!
!  MOZYME cutoffs, as squares of distances in Angstroms:
!    c2  CUTOF2: NDDO integrals within this distance, dipolar beyond
!    c1  CUTOF1: dipolar integrals within this distance, point charges beyond
!    cs  CUTOFS: overlaps (one-electron integrals) within this distance
!  reset is .true. if c1 was set smaller than c2 and was raised to c2.
!  Used by FILLIJ, and by print_mozyme_cutoffs to describe them before the calculation.
!
    use molkst_C, only: numat, cutofp, keywrd, l_ewald
    implicit none
    double precision, intent(out) :: c1, c2, cs
    logical, intent(out) :: reset
    character(len=len(keywrd)) :: line
    integer :: i, j
    double precision, external :: reada
    c1 = 10.d0 ** 2
    if (cutofp < 100.d0 .and. .not. l_ewald) c1 = cutofp ** 2 + 1.d-4
    if (numat < 30)      c1 = 1.d6 + 10
    c2 = 9.9d0 ** 2
    if (cutofp < 100.d0 .and. .not. l_ewald) c2 = cutofp ** 2
    if (numat < 30)      c2 = 1.d6
    line = trim(keywrd)
    if (index(line," GEO_DAT") /= 0) then
      i = index(line," GEO_DAT") + 9
      j = index(line(i + 10:),'" ') + i + 9
      line(i:j) = " "
    end if
    i = Index (line, " CUTOFF=")
    if (i /= 0) then
      c1 = reada (line, i+8)
      c2 = (c1 - 1.d-1)**2
      c1 = c1**2
    else
      i = Index (line, " CUTOF1=")
      if (i /= 0) c1 = reada (keywrd, i+8) ** 2
      i = Index (line, " CUTOF2=")
      if (i /= 0) c2 = reada (keywrd, i+8) ** 2
    end if
    i = Index (line, " CUTOFS=")
    if (i /= 0) then
      cs = reada (line, i+8) ** 2
    else
      cs = 7.d0 ** 2
    end if
    reset = (c1 < c2)
    if (reset) c1 = c2 + 1.d-4
  end subroutine mozyme_cutoffs

  subroutine print_mozyme_cutoffs ()
!
!  For a MOZYME solid, say once, before the calculation starts, which interactions are
!  treated how.  (The full list, CUTOFS, CUTOF2, CUTOF1 and CUTOFP, is printed by
!  hcore_for_MOZYME with the keyword HCORE; with EWALD, the Ewald parameters by
!  ewald_for_MOZYME with LARGE or HCORE.)
!
    use molkst_C, only: id, cutofp, keywrd, l_ewald
    use chanel_C, only: iw
    use ewald_C, only : ew_tol
    implicit none
    double precision :: c1, c2, cs
    logical :: reset
    if (id == 0 .or. index(keywrd, " SILENT") /= 0) return
    call mozyme_cutoffs (c1, c2, cs, reset)
    if (c2 > 1.d5) then
      write (iw, "(/10x,a,f6.2,a)") "Cutoffs: none for NDDO and dipolar integrals (fewer than 30 atoms); overlaps within", &
        sqrt(cs), " A (CUTOFS)"
    else
      write (iw, "(/10x,a,f6.2,a,f6.2,a,f6.2,a)") "Cutoffs: NDDO integrals within", sqrt(c2), &
        " A (CUTOF2), dipoles to", sqrt(c1), " A (CUTOF1), overlaps within", sqrt(cs), " A (CUTOFS)"
    end if
    if (l_ewald) then
      write (iw, "(19x,a,es8.1,a)") "long-range electrostatics by Ewald summation (tolerance", ew_tol, &
        "; details with LARGE)"
    else
      write (iw, "(19x,a,f6.2,a)") "long-range electrostatics truncated at", cutofp, " A (CUTOFP)"
    end if
  end subroutine print_mozyme_cutoffs

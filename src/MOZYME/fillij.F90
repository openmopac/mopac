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
      integer :: blk_end, nb, row, blk_beg
      integer, allocatable :: dmp(:), dix(:), dn2(:), mp0(:), ix0(:)
      double precision, allocatable :: rmn(:)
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
            if (i == 0) then
!$omp parallel do schedule(static) private(j)
              do j = 1, numat
                nijbo(:, j) = 0
              end do
!$omp end parallel do
            end if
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
      !  The rows (atom i, partners j < i) are taken in blocks.  For each block
      !  the squared distances are found (periodic systems: into rbuf), then
      !  each row's increments of mpack, ix and n2elec and its smallest r are
      !  found in parallel (row_pass, mode 1); the rows' starting values of
      !  mpack and ix follow by a sum in row order; and the rows are filled in
      !  parallel (row_pass, mode 2).  Every offset and count is the one the
      !  loop over the rows in order gives, so the arrays are as before.
      !
      if (id /= 0) allocate (boff(numat), rbuf(Max(pair_cap, numat)))
      allocate (dmp(numat), dix(numat), dn2(numat), mp0(numat), ix0(numat), rmn(numat))
      blk_beg = 1
      do while (blk_beg <= numat)
        if (id /= 0 .and. .not. wrap) then
          nb = 0
          row = blk_beg
          do while (row <= numat)
            if (nb + row - 1 > pair_cap .and. row > blk_beg) exit
            boff(row) = nb
            nb = nb + row - 1
            row = row + 1
          end do
          blk_end = row - 1
!$omp parallel do schedule(dynamic, 8) private(row, jloop, x1, x2, x3, r, ip, jp, kp, lp, xj, rr)
          do row = blk_beg, blk_end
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
        else
          blk_end = numat
        end if
!$omp parallel do schedule(dynamic, 8) private(row)
        do row = blk_beg, blk_end
          call row_pass (row, 1)
        end do
!$omp end parallel do
        do row = blk_beg, blk_end
          mp0(row) = mpack
          ix0(row) = ix
          mpack = mpack + dmp(row)
          ix = ix + dix(row)
          n2elec = n2elec + dn2(row)
          rmin = Min (rmin, rmn(row))
        end do
        if (.not. count) then
!$omp parallel do schedule(dynamic, 8) private(row)
          do row = blk_beg, blk_end
            call row_pass (row, 2)
          end do
!$omp end parallel do
        end if
        blk_beg = blk_end + 1
      end do
      deallocate (dmp, dix, dn2, mp0, ix0, rmn)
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
      if (lijbo .and. .not. count) call mozyme_pair_lists ()
    contains
    subroutine row_pass (ia, mode)
!
!  Row ia of the loop over atom pairs (ia, ja < ia), then the atom ia itself.
!  mode 1: the row's increments of mpack (dmp), ix (dix) and n2elec (dn2) and
!          its smallest r below cutof2 (rmn).  Nothing is stored.
!  mode 2: store the row's entries, with mpack and ix starting from mp0(ia)
!          and ix0(ia).  (The serial loop's statements, in its order.)
!
      integer, intent (in) :: ia, mode
      integer :: ja, iob, job, iib, mp, ixr, n2
      double precision :: rr2, rm, y1, y2, y3, xw(3), dfw(3)
      integer :: lw
      logical :: assign
      iob = iorbs(ia)
      iib = (iob*(iob+1)) / 2
      mp = 0
      ixr = 0
      n2 = 0
      rm = 100.d0
      if (mode == 2) then
        mp = mp0(ia)
        ixr = ix0(ia)
      end if
      if (first) n2 = n2 + iib * iib ! for one-centre two-electron integrals
      if (mode == 2 .and. .not. lijbo) iij(ia) = ixr + 1
      y1 = coord(1, ia)
      y2 = coord(2, ia)
      y3 = coord(3, ia)
      do ja = 1, ia - 1
        job = iorbs(ja)
        if (id == 0) then
          rr2 = (y1-coord(1, ja)) ** 2 + (y2-coord(2, ja)) ** 2 &
               & + (y3-coord(3, ja)) ** 2
        else if (wrap) then
          xw(1) = coord(1, ja) - y1
          xw(2) = coord(2, ja) - y2
          xw(3) = coord(3, ja) - y3
          do lw = 1, 3
            dfw(lw) = hinv(lw,1)*xw(1) + hinv(lw,2)*xw(2) + hinv(lw,3)*xw(3)
            dfw(lw) = dfw(lw) - anint(dfw(lw))
          end do
          do lw = 1, 3
            xw(lw) = tvec(lw,1)*dfw(1) + tvec(lw,2)*dfw(2) + tvec(lw,3)*dfw(3)
          end do
          rr2 = xw(1)**2 + xw(2)**2 + xw(3)**2
        else
          rr2 = rbuf(boff(ia)+ja)
        end if
        if (rr2 < cutof2) then
          ixr = ixr + 1
          assign = .true.
          if (.not. count .and. lijbo) assign = (first .or. nijbo(ia,ja) < 0)
          if (mode == 2) then
            if (lijbo) then
              if (assign) then
                nijbo(ia, ja) = mp
                nijbo(ja, ia) = mp
              end if
            else
              iijj(ixr) = mp
              ijall(ixr) = ja
            end if
          end if
          if (assign) mp = mp + iob * job
          if ( .not. direct) then
            n2 = n2 + (job*(job+1)) / 2 * iib
          end if
          if (rr2 < rm) then
            rm = rr2
          end if
        else if (rr2 < cutof1) then
          if ( .not. semidr) then
            if (iob > 1) then
              if (job > 1) then
                n2 = n2 + 7
              else
                n2 = n2 + 4
              end if
            else if (job > 1) then
              n2 = n2 + 4
            else
              n2 = n2 + 1
            end if
          end if
          if (mode == 2 .and. lijbo .and. (.not. count)) then
            if (first .or. nijbo(ia,ja) == -1) then
              nijbo(ia, ja) = -2
              nijbo(ja, ia) = -2
            end if
          end if
        else
          if ( .not. semidr) then
            n2 = n2 + 1
          end if
          if (mode == 2 .and. lijbo .and. (.not. count)) then
            if (first) then
              nijbo(ia, ja) = -1
              nijbo(ja, ia) = -1
            end if
          end if
        end if
      end do
      ixr = ixr + 1
      assign = .true.
      if (.not. count .and. lijbo) assign = first
      if (mode == 2) then
        if (lijbo) then
          if (first) nijbo(ia, ia) = mp
        else
          iijj(ixr) = mp
          ijall(ixr) = ia
          numij(ia) = ixr
        end if
      end if
      if (id /= 0) then
        n2 = n2 + ((iob*(iob+1))/2) ** 2
      end if
      if (assign) mp = mp + iib
      if (mode == 1) then
        dmp(ia) = mp
        dix(ia) = ixr
        dn2(ia) = n2
        rmn(ia) = rm
      end if
    end subroutine row_pass
    end subroutine fillij
!
  subroutine mozyme_pair_lists ()
!
!   Build the per-atom lists of the atoms j < i with nijbo(i,j) >= 0 (see MOZYME_C).
!   They must be rebuilt whenever nijbo changes: by fillij, and when big_swap
!   copies a saved nijbo back.  Column i of nijbo is read (nijbo is symmetric),
!   so the scan is contiguous.
!
      use molkst_C, only: numat
      use MOZYME_C, only : nijbo, pl_ptr, pl_j, pl_ij, nf_ptr, nf_j, nf_ij
      implicit none
      integer :: i, j, n
      integer, allocatable :: fill(:)
      if (allocated(pl_ptr)) deallocate (pl_ptr)
      if (allocated(pl_j))   deallocate (pl_j)
      if (allocated(pl_ij))  deallocate (pl_ij)
      if (allocated(nf_ptr)) deallocate (nf_ptr)
      if (allocated(nf_j))   deallocate (nf_j)
      if (allocated(nf_ij))  deallocate (nf_ij)
      allocate (pl_ptr(numat + 1), fill(numat))
!  Count each row's partners (in parallel), then fill the rows (in parallel)
!$omp parallel do schedule(dynamic, 64) private(i, j, n)
      do i = 1, numat
        n = 0
        do j = 1, i - 1
          if (nijbo(j, i) >= 0) n = n + 1
        end do
        fill(i) = n
      end do
!$omp end parallel do
      n = 0
      do i = 1, numat
        pl_ptr(i) = n + 1
        n = n + fill(i)
      end do
      pl_ptr(numat + 1) = n + 1
      deallocate (fill)
      allocate (pl_j(Max(n, 1)), pl_ij(Max(n, 1)))
!$omp parallel do schedule(dynamic, 64) private(i, j, n)
      do i = 1, numat
        n = pl_ptr(i) - 1
        do j = 1, i - 1
          if (nijbo(j, i) >= 0) then
            n = n + 1
            pl_j(n) = j
            pl_ij(n) = nijbo(j, i)
          end if
        end do
      end do
!$omp end parallel do
!
!  Full lists: for atom i, the partners j < i, then i, then the partners j > i,
!  each part in ascending order.
!
      allocate (nf_ptr(numat + 1), fill(numat))
      fill = 0
      do i = 1, numat
        do n = pl_ptr(i), pl_ptr(i+1) - 1
          fill(pl_j(n)) = fill(pl_j(n)) + 1
        end do
      end do
      nf_ptr(1) = 1
      do i = 1, numat
        nf_ptr(i+1) = nf_ptr(i) + (pl_ptr(i+1) - pl_ptr(i)) + 1 + fill(i)
      end do
      allocate (nf_j(nf_ptr(numat+1) - 1), nf_ij(nf_ptr(numat+1) - 1))
      do i = 1, numat
        n = nf_ptr(i)
        do j = pl_ptr(i), pl_ptr(i+1) - 1
          nf_j(n) = pl_j(j)
          nf_ij(n) = pl_ij(j)
          n = n + 1
        end do
        nf_j(n) = i
        nf_ij(n) = nijbo(i, i)
        fill(i) = n + 1
      end do
      do i = 1, numat
        do n = pl_ptr(i), pl_ptr(i+1) - 1
          j = pl_j(n)
          nf_j(fill(j)) = i
          nf_ij(fill(j)) = pl_ij(n)
          fill(j) = fill(j) + 1
        end do
      end do
      deallocate (fill)
    end subroutine mozyme_pair_lists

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

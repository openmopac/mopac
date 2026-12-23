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
        lijbo, iijj, iij, ij_dim, ijall, numij, morb, iorbs, sp_ptr, sp_j, sp_v, sp_diag
      use overlaps_C, only : cutof1, cutof2
      use ewald_C, only : ew_rsr2
!
      implicit none
      !
      !***********************************************************************
      !
      ! fillij works out which pairs of atoms are treated by NDDO, which by
      ! point charge plus dipole, and which by point charges, and the
      ! addresses of the NDDO pairs' blocks in the packed arrays: nijbo, stored
      ! as a sparse matrix (sp_ptr, sp_j, sp_v, sp_diag in MOZYME_C).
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
      ! Sparse nijbo: the new rows' parts j < i (lo_j, lo_v; row i starts after
      ! lo0(i) and has dcnt(i) entries), built block by block, and the new
      ! diagonal; wold is each thread's copy of the old row (-1 elsewhere).
      integer, allocatable :: dcnt(:), lo0(:), lo_j(:), lo_v(:), new_diag(:), wold(:), itmp(:)
      integer :: nlo, k
      logical :: reset
!
      if (.not. allocated(sp_diag)) then
        ix = 0
        n2elec = 0
        mpack = 0
        first = .true.
        morb = 4
        if (ispd > 0) morb = 9
      else
!
!   nijbo was already filled.  Do not reset mpack, instead add any new interactions
!   to nijbo
!
        first = .false.
      end if
!
      lijbo = .true.
      if (.not. count) then
        allocate (new_diag(numat), lo0(numat), dcnt(numat))
        nlo = 0
        allocate (lo_j(Max(16*numat, 1)), lo_v(Max(16*numat, 1)))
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
!$omp parallel private(row, wold)
        allocate (wold(numat))
        wold = -1
!$omp do schedule(dynamic, 8)
        do row = blk_beg, blk_end
          call row_pass (row, 1, wold)
        end do
!$omp end do
        deallocate (wold)
!$omp end parallel
        do row = blk_beg, blk_end
          if (int(mpack, 8) + dmp(row) > huge(mpack) .or. int(ix, 8) + dix(row) > huge(ix) .or. &
            2_8*(int(n2elec, 8) + dn2(row)) + 6100 > huge(n2elec)) then
            call too_big ()
            return
          end if
          mp0(row) = mpack
          ix0(row) = ix
          mpack = mpack + dmp(row)
          ix = ix + dix(row)
          n2elec = n2elec + dn2(row)
          rmin = Min (rmin, rmn(row))
        end do
        if (.not. count) then
          do row = blk_beg, blk_end
            lo0(row) = nlo
            nlo = nlo + dcnt(row)
          end do
          if (nlo > size(lo_j)) then
            k = Max (nlo, Nint(1.5d0*size(lo_j)))
            allocate (itmp(k)); itmp(1:lo0(blk_beg)) = lo_j(1:lo0(blk_beg)); call move_alloc (itmp, lo_j)
            allocate (itmp(k)); itmp(1:lo0(blk_beg)) = lo_v(1:lo0(blk_beg)); call move_alloc (itmp, lo_v)
          end if
!$omp parallel private(row, wold)
          allocate (wold(numat))
          wold = -1
!$omp do schedule(dynamic, 8)
          do row = blk_beg, blk_end
            call row_pass (row, 2, wold)
          end do
!$omp end do
          deallocate (wold)
!$omp end parallel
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
      if (.not. count) then
        call sparse_rows ()
        call mozyme_pair_lists ()
      end if
    contains
    subroutine too_big ()
      use molkst_C, only : moperr
      write (iw, '(/10x,a,i0,a)') "The system, ", numat, " atoms, is too large for MOZYME:"
      write (iw, '(10x,a)') "the NDDO interactions need an array of more than 2,147,483,647 elements."
      write (iw, '(10x,a)') "(A smaller CUTOFF reduces the number of interactions.)"
      call mopend ("System too large for MOZYME")
      moperr = .true.
    end subroutine too_big
    subroutine sparse_rows ()
!
!  The new nijbo as full rows: row i is its part j < i (lo_j, lo_v), then i
!  itself, then the pairs (k > i, i) of the rows k > i, in increasing k.
!
      integer :: i, k, n
      integer, allocatable :: nptr(:), nj(:), nv(:), fill(:)
      allocate (nptr(numat + 1), fill(numat))
      fill = 0
      do i = 1, numat
        do k = lo0(i) + 1, lo0(i) + dcnt(i)
          fill(lo_j(k)) = fill(lo_j(k)) + 1
        end do
      end do
      nptr(1) = 1
      do i = 1, numat
        nptr(i+1) = nptr(i) + dcnt(i) + 1 + fill(i)
      end do
      allocate (nj(nptr(numat+1) - 1), nv(nptr(numat+1) - 1))
      do i = 1, numat
        n = nptr(i)
        do k = lo0(i) + 1, lo0(i) + dcnt(i)
          nj(n) = lo_j(k)
          nv(n) = lo_v(k)
          n = n + 1
        end do
        nj(n) = i
        nv(n) = new_diag(i)
        fill(i) = n + 1
      end do
      do i = 1, numat
        do k = lo0(i) + 1, lo0(i) + dcnt(i)
          n = lo_j(k)
          nj(fill(n)) = i
          nv(fill(n)) = lo_v(k)
          fill(n) = fill(n) + 1
        end do
      end do
      if (allocated(sp_ptr)) deallocate (sp_ptr, sp_j, sp_v, sp_diag)
      call move_alloc (nptr, sp_ptr)
      call move_alloc (nj, sp_j)
      call move_alloc (nv, sp_v)
      call move_alloc (new_diag, sp_diag)
      deallocate (fill, lo0, dcnt, lo_j, lo_v)
    end subroutine sparse_rows
    subroutine row_pass (ia, mode, wold)
!
!  Row ia of the loop over atom pairs (ia, ja < ia), then the atom ia itself.
!  mode 1: the row's increments of mpack (dmp), ix (dix) and n2elec (dn2) and
!          its smallest r below cutof2 (rmn).  Nothing is stored.
!  mode 2: store the row's entries, with mpack and ix starting from mp0(ia)
!          and ix0(ia).  (The serial loop's statements, in its order.)
!
      integer, intent (in) :: ia, mode
      integer, intent (inout) :: wold(numat)
      integer :: ja, iob, job, iib, mp, ixr, n2, nst, v, k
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
!
!  wold(ja) = the old nijbo(ia, ja), ja < ia (-1 if not listed, and everywhere when
!  first).  nst counts the row's new entries j < ia (nijbo /= -1); mode 2 stores them
!  after lo0(ia).
!
      nst = 0
      if (.not. count .and. .not. first) then
        do k = sp_ptr(ia), sp_ptr(ia+1) - 1
          if (sp_j(k) >= ia) exit
          wold(sp_j(k)) = sp_v(k)
        end do
      end if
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
          if (.not. count .and. lijbo) assign = (first .or. wold(ja) < 0)
          if (.not. count) then
            nst = nst + 1
            if (mode == 2) then
              lo_j(lo0(ia) + nst) = ja
              if (assign) then
                lo_v(lo0(ia) + nst) = mp
              else
                lo_v(lo0(ia) + nst) = wold(ja)
              end if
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
          if (.not. count) then
            nst = nst + 1
            if (mode == 2) then
              lo_j(lo0(ia) + nst) = ja
              if (first .or. wold(ja) == -1) then
                lo_v(lo0(ia) + nst) = -2
              else
                lo_v(lo0(ia) + nst) = wold(ja)
              end if
            end if
          end if
        else
          if ( .not. semidr) then
            n2 = n2 + 1
          end if
          if (.not. count .and. .not. first) then
            v = wold(ja)
            if (v /= -1) then
              nst = nst + 1
              if (mode == 2) then
                lo_j(lo0(ia) + nst) = ja
                lo_v(lo0(ia) + nst) = v
              end if
            end if
          end if
        end if
      end do
      ixr = ixr + 1
      assign = .true.
      if (.not. count .and. lijbo) assign = first
      if (mode == 2) then
        if (lijbo) then
          if (first) then
            new_diag(ia) = mp
          else
            new_diag(ia) = sp_diag(ia)
          end if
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
        if (.not. count) dcnt(ia) = nst
      end if
      if (.not. count .and. .not. first) then
        do k = sp_ptr(ia), sp_ptr(ia+1) - 1
          if (sp_j(k) >= ia) exit
          wold(sp_j(k)) = -1
        end do
      end if
    end subroutine row_pass
    end subroutine fillij
!
  subroutine mozyme_pair_lists ()
!
!   Build, from the sparse nijbo (sp_*), the per-atom lists of the atoms j < i with
!   nijbo(i,j) >= 0 (pl_*) and the full lists of every j with nijbo(i,j) >= 0 (nf_*),
!   see MOZYME_C.  They must be rebuilt whenever nijbo changes: by fillij, and when
!   big_swap copies a saved nijbo back.
!
      use molkst_C, only: numat
      use MOZYME_C, only : sp_ptr, sp_j, sp_v, pl_ptr, pl_j, pl_ij, nf_ptr, nf_j, nf_ij
      implicit none
      integer :: i, k, n, m
      if (allocated(pl_ptr)) deallocate (pl_ptr)
      if (allocated(pl_j))   deallocate (pl_j)
      if (allocated(pl_ij))  deallocate (pl_ij)
      if (allocated(nf_ptr)) deallocate (nf_ptr)
      if (allocated(nf_j))   deallocate (nf_j)
      if (allocated(nf_ij))  deallocate (nf_ij)
      allocate (pl_ptr(numat + 1), nf_ptr(numat + 1))
      n = 0
      m = 0
      do i = 1, numat
        pl_ptr(i) = n + 1
        nf_ptr(i) = m + 1
        do k = sp_ptr(i), sp_ptr(i+1) - 1
          if (sp_v(k) < 0) cycle
          m = m + 1
          if (sp_j(k) < i) n = n + 1
        end do
      end do
      pl_ptr(numat + 1) = n + 1
      nf_ptr(numat + 1) = m + 1
      allocate (pl_j(Max(n, 1)), pl_ij(Max(n, 1)), nf_j(Max(m, 1)), nf_ij(Max(m, 1)))
!$omp parallel do schedule(dynamic, 64) private(i, k, n, m)
      do i = 1, numat
        n = pl_ptr(i)
        m = nf_ptr(i)
        do k = sp_ptr(i), sp_ptr(i+1) - 1
          if (sp_v(k) < 0) cycle
          nf_j(m) = sp_j(k)
          nf_ij(m) = sp_v(k)
          m = m + 1
          if (sp_j(k) < i) then
            pl_j(n) = sp_j(k)
            pl_ij(n) = sp_v(k)
            n = n + 1
          end if
        end do
      end do
!$omp end parallel do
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

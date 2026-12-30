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

subroutine diagg1 (fao, nocc, nvir, eigv, ws, latoms, ifmo, fmo, fmo_dim, nij, idiagg,  avir, aocc, aov)
   !**********************************************************************
   !
   !  FAO:      FOCK MATRIX OVER ATOMIC ORBITALS
   !  FMO:      FOCK MATRIX OVER MOLECULAR ORBITALS
   !  VECTOR:   EIGENVECTORS OF M.O.S
   !  FILLED:   OCCUPIED M.O.S
   !  eigs:     EIGENVALUES OF OCCUPIED M.O.S
   !  EMPTY:    VIRTUAL M.O.S
   !  EIGV:     EIGENVALUES OF VIRTUAL M.O.S
   !  NOCC:     NUMBER OF OCCUPIED M.O.S
   !  EIG:      ALL THE EIGENVALUES
   !  N:        NUMBER OF M.O.S = NUMBER OF A.O.S*
   !
   !**********************************************************************
   !
   !  ALL OCCUPIED AND UNOCCUPIED LMO ENERGY LEVELS ARE CALCULATED, AS WELL
   !  AS ALL MATRIX ELEMENTS WHICH CAN BE NON ZERO CONNECTING THE OCCUPIED
   !  AND VIRTUAL SETS OF LMO'S.
   !
   !**********************************************************************
   !
    use molkst_C, only: numat, norbs, mpack, numcal, keywrd
    use MOZYME_C, only : nvirtual, icocc_dim, &
       & nfmo, lijbo, nf_ptr, nf_j, nf_ij, &
       tiny, sumt, ijc, ovmax, ncf, nce, nncf, nnce, ncocc, ncvir, &
     & iorbs, icocc, icvir, cocc, cvir
    use common_arrays_C, only : eigs, nfirst, nlast, p
!$  use omp_lib
    implicit none
    integer, intent (in) :: idiagg, nocc, nvir, fmo_dim
    integer, intent (inout) :: nij
    logical, dimension (numat), intent (out) :: latoms
    integer, dimension (2, fmo_dim), intent (inout) :: ifmo
    double precision, dimension (fmo_dim), intent (out) :: fmo
    double precision, dimension (numat), intent (out) :: aov
    double precision, dimension (norbs), intent (out) :: avir, ws
    double precision, dimension (mpack), intent (in) :: fao
    double precision, dimension (nvirtual), intent (inout) :: eigv
    double precision, dimension (icocc_dim), intent (out) :: aocc
    integer, save :: nf, icalcn = 0, mydisp = 0, ij0
    integer :: i, i1, i2, i4, ii, j, j1, j2, j4, &
         & jj, jl, jx, k, k1, kk, kl, l, loopi, loopj, kj, i1j1, &
         & i1j2, i2j1, i2j2, k1j1
    logical :: lij
    logical, save :: times
    double precision :: cutlim, flim
    double precision, save :: fref, oldlim, safety
    double precision :: cutoff, sum, sum1
    integer, external :: ijbo
    ! OpenMP work arrays
    integer :: it, nt, nmy, nb, m, n_i, s_i, kcap, istar, ir
    !  Work array of each thread (lijbo): row j of nijbo, -1 where nijbo(.,j) < 0 (see MOZYME_C)
    integer, allocatable :: off_t(:), off2_t(:)
    integer, allocatable :: off(:), nfi(:), myi(:), mys(:), tj(:)
    double precision, allocatable :: tinyi(:), sumti(:), &
      tv(:), tt(:), ts(:)
    double precision, allocatable :: ws_t(:), aov_t(:), avir_t(:)
    !  Occupied LMOs indexed by their first two atoms (lo_ptr, lo_j), and per-thread
    !  work arrays to collect, for a virtual LMO, the occupied LMOs that pass the
    !  nijbo test (stamp_t, cand_t)
    logical :: use_lists
    integer, allocatable :: lo_ptr(:), lo_j(:), lo_fill(:), stamp_t(:), cand_t(:)
    !  Output buffers of each thread: kept from call to call (they only grow),
    !  so that they are not allocated and first touched again on every call.
    integer, allocatable, save :: bj(:)
    double precision, allocatable, save :: bv(:), btiny(:), bsumt(:)
!$omp threadprivate (bj, bv, btiny, bsumt)
    logical :: modef, over
    if (numcal /= icalcn) then
      icalcn = numcal
      fref = 10.0d0
      safety = 1.0d0
      oldlim = 0.0d0
      nf = 0
      times = (Index (keywrd, " TIMES") /= 0)
      if (Index (keywrd, " OLDENS") /= 0) then
        fref = 0.d0
      end if
    end if
    !
    !
    aocc(:) = 0.d0
!$omp parallel do schedule(dynamic, 64) private(j, loopj, kl, kk, k1, sum, k)
    !
    !   IF THE CONTRIBUTION OF AN ATOM IN AN OCCUPIED LMO IS VERY SMALL
    !   THEN DO NOT USE THAT ATOM IN CALCULATING THE OCCUPIED-VIRTUAL
    !   INTERACTION.  PUT THE CONTRIBUTIONS INTO AN ARRAY 'AOCC'.
    !
    do j = 1, nocc
        loopj = ncocc(j)
        kl = 0
        do kk = nncf(j) + 1, nncf(j) + ncf(j)
          k1 = icocc(kk)
          sum = 0.d0
          do k = nfirst(k1), nlast(k1)
            kl = kl + 1
            sum = sum + cocc(kl+loopj) ** 2
          end do
          !
          !   AOCC(KK) HOLDS THE SQUARE OF THE CONTRIBUTION OF THE KK'TH ATOM
          !   IN THE OCCUPIED SET.  NOTE:  THIS IS NOT ATOM KK.
          !
          aocc(kk) = sum
          !
        end do
      !
    end do
!$omp end parallel do
    !
    !
    !    CUTLIM    PRECISION OF PL
    !
    !    1.D-6      0.004
    !    1.D-7      0.00004
    !
    cutlim = 1.d-8
    cutoff = Max (cutlim, tiny*10.d0*cutlim)
    flim = Min (3.d0, fref*0.5d0)
    fref = 0.d0
    if (idiagg <= 5) then
      cutoff = cutlim
    end if
    sumt = 0.d0
    ijc = 0
    tiny = 0.d0
    !
    !
    !
    !  OpenMP: each virtual LMO i is processed independently with
    !  thread-private work arrays (vir_row).  In the "full" mode the new
    !  (i, j) elements go into thread buffers and are then copied to
    !  ifmo/fmo in serial (i) order; if the list would overflow fmo_dim the
    !  serial truncation rules are reproduced exactly (tiny and sumt up to the
    !  last stored element).  In the "reuse" mode element positions are fixed
    !  by the prefix sum of nfmo.
    !
    modef = (idiagg <= 5 .or. Mod (idiagg, 2) == 0)
    allocate (nfi(nvir), tinyi(nvir), sumti(nvir), off(nvir+1))
    nfi = 0
    off(1) = 0
    if (.not. modef) then
      do i = 1, nvir
        off(i+1) = off(i) + nfmo(i)
      end do
    end if
    over = .false.
    kcap = nij
    !
    !  In the "full" mode, the occupied LMOs j that pass the fast nijbo test for a
    !  virtual LMO i are those whose first or second atom is a neighbour (nijbo >= 0)
    !  of the first or second atom of i.  Index the occupied LMOs by those two atoms,
    !  so that vir_row visits only them (in increasing j, as the loop over all j did).
    !
    use_lists = (lijbo .and. modef)
    if (use_lists) then
      allocate (lo_ptr(numat+1), lo_fill(numat))
      lo_fill = 0
      do j = 1, nocc
        j1 = icocc(nncf(j)+1)
        j2 = j1
        if (ncf(j) > 1) j2 = icocc(nncf(j)+2)
        lo_fill(j1) = lo_fill(j1) + 1
        if (j2 /= j1) lo_fill(j2) = lo_fill(j2) + 1
      end do
      lo_ptr(1) = 1
      do k = 1, numat
        lo_ptr(k+1) = lo_ptr(k) + lo_fill(k)
        lo_fill(k) = lo_ptr(k)
      end do
      allocate (lo_j(Max(lo_ptr(numat+1) - 1, 1)))
      do j = 1, nocc
        j1 = icocc(nncf(j)+1)
        j2 = j1
        if (ncf(j) > 1) j2 = icocc(nncf(j)+2)
        lo_j(lo_fill(j1)) = j
        lo_fill(j1) = lo_fill(j1) + 1
        if (j2 /= j1) then
          lo_j(lo_fill(j2)) = j
          lo_fill(j2) = lo_fill(j2) + 1
        end if
      end do
      deallocate (lo_fill)
    end if
!$omp parallel default(shared) private(it, nt, i, ws_t, aov_t, avir_t, nmy, nb, myi, mys, &
!$omp   m, n_i, s_i, stamp_t, cand_t, off_t, off2_t)
    allocate (ws_t(norbs), aov_t(numat), avir_t(norbs), myi(nvir), mys(nvir))
    !  vir_row sets aov_t only on the atoms of its LMO, and resets them
    aov_t = 0.d0
    if (use_lists) then
      allocate (stamp_t(nocc), cand_t(1024))
      stamp_t = 0
    else
      allocate (stamp_t(1), cand_t(1))
    end if
    if (lijbo) then
      allocate (off_t(numat), off2_t(numat))
      off_t = -1
      off2_t = -1
    else
      allocate (off_t(1), off2_t(1))
    end if
    if (.not. allocated(bj)) allocate (bj(4096), bv(4096), btiny(4096), bsumt(4096))
    nmy = 0
    nb = 0
!$omp do schedule(dynamic, 4)
    do i = 1, nvir
      nmy = nmy + 1
      myi(nmy) = i
      mys(nmy) = nb
      call vir_row (i, ws_t, aov_t, avir_t, nb, bj, bv, btiny, bsumt, stamp_t, cand_t, off_t, off2_t)
    end do
!$omp end do
!$omp single
    if (modef) then
      do i = 1, nvir
        off(i+1) = off(i) + nfi(i)
      end do
      over = (off(nvir+1) > kcap)
      if (over) then
        allocate (tj(off(nvir+1)), tv(off(nvir+1)), tt(off(nvir+1)), ts(off(nvir+1)))
      end if
    end if
!$omp end single
    if (modef) then
      do m = 1, nmy
        i = myi(m)
        s_i = mys(m)
        n_i = nfi(i)
        if (over) then
          tj(off(i)+1:off(i)+n_i) = bj(s_i+1:s_i+n_i)
          tv(off(i)+1:off(i)+n_i) = bv(s_i+1:s_i+n_i)
          tt(off(i)+1:off(i)+n_i) = btiny(s_i+1:s_i+n_i)
          ts(off(i)+1:off(i)+n_i) = bsumt(s_i+1:s_i+n_i)
        else
          ifmo(1, off(i)+1:off(i)+n_i) = i
          ifmo(2, off(i)+1:off(i)+n_i) = bj(s_i+1:s_i+n_i)
          fmo(off(i)+1:off(i)+n_i) = bv(s_i+1:s_i+n_i)
        end if
      end do
    end if
    deallocate (ws_t, aov_t, avir_t, myi, mys, stamp_t, cand_t, off_t, off2_t)
!$omp end parallel
    if (use_lists) deallocate (lo_ptr, lo_j)
    !
    !  Combine tiny, sumt and ijc in serial (i) order
    !
    if (.not. over) then
      do i = 1, nvir
        tiny = Max (tiny, tinyi(i))
        sumt = sumt + sumti(i)
      end do
      if (modef) then
        ijc = off(nvir+1)
        nfmo(1:nvir) = nfi(1:nvir)
      else
        ijc = Min (off(nvir+1), kcap)
      end if
    else
      !
      !  The list overflowed: keep the first kcap elements, as the serial code.
      !  Find the virtual LMO istar in which element kcap falls.
      !
      istar = nvir
      do i = 1, nvir
        if (off(i+1) >= kcap) then
          istar = i
          exit
        end if
      end do
      do i = 1, istar - 1
        tiny = Max (tiny, tinyi(i))
        sumt = sumt + sumti(i)
        nfmo(i) = nfi(i)
      end do
      tiny = Max (tiny, tt(kcap))
      sumt = sumt + ts(kcap)
      nfmo(istar) = kcap - off(istar)
      nfmo(istar+1:nvir) = 0
      do m = 1, kcap
        ifmo(2, m) = tj(m)
        fmo(m) = tv(m)
      end do
      do i = 1, istar
        ifmo(1, off(i)+1:Min(off(i+1), kcap)) = i
      end do
      ijc = kcap
      deallocate (tj, tv, tt, ts)
    end if
    deallocate (nfi, tinyi, sumti, off)
    !
    if (ijc == nij) then
      !
      !   THERE WAS NOT ENOUGH STORAGE TO HOLD ALL THE INTEGRALS.
      !   THEREFORE, ON THE NEXT ITERATION, CALCULATE FEWER INTEGRALS.
      !
      safety = safety * 2.d0
    else
      !
      !  THERE IS ENOUGH STORAGE FOR ALL THE INTEGRALS.  IF NECESSARY,
      !  CALCULATE MORE INTEGRALS.
      !
      safety = Max (safety*0.5d0, 1.d0)
    end if

    nij = ijc
    if (idiagg > 2 .and. Mod (idiagg, 4) /= 0) then
      fref = tiny ** 4
      if (times) then
        call timer (" AFTER DIAGG1 IN ITER")
      end if
        !
    else
      !
      !  EVALUATE THE OCCUPIED ENERGY LEVELS
      !
        !
!$omp parallel default(shared) private(i, loopi, l, j, j1, sum, k, jl, kl, k1, k1j1, jx, sum1, i4, ii, j4, avir_t, &
!$omp   off_t, ir)
      allocate (avir_t(numat))
      if (lijbo) then
        allocate (off_t(numat))
        off_t = -1
      end if
!$omp do schedule(dynamic, 16)
      do i = 1, nocc
        !
          loopi = ncocc(i)
          l = 0
          do j = nncf(i) + 1, nncf(i) + ncf(i)
            j1 = icocc(j)
            sum = 0.d0
            do k = l + 1, l + iorbs(j1)
              sum = sum + cocc(k+loopi) ** 2
            end do
            l = l + iorbs(j1)
            !
            !   AOCC(KK) HOLDS THE SQUARE OF THE CONTRIBUTION OF THE KK'TH ATOM
            !   IN THE OCCUPIED SET.  NOTE:  THIS IS NOT ATOM KK.
            !
            !   AVIR(J1) HOLDS THE SQUARE OF THE CONTRIBUTION OF ATOM J1
            !   IN THE OCCUPIED SET.  NOTE:  THIS IS NOT THE J1'th ATOM.
            !
            avir_t(j1) = sum
            !
            !   AOCC(KK) HOLDS THE SQUARE OF THE CONTRIBUTION OF THE KK'TH ATOM
            !   IN THE OCCUPIED SET.  NOTE:  THIS IS NOT ATOM KK.
            !
            !   AVIR(J1) HOLDS THE SQUARE OF THE CONTRIBUTION OF ATOM J1
            !   IN THE OCCUPIED SET.  NOTE:  THIS IS NOT THE J1'th ATOM.
            !
          end do
          sum = 0.d0
          jl = loopi
          !
          if (lijbo) then
            do j = nncf(i) + 1, nncf(i) + ncf(i)
              j1 = icocc(j)
              do ir = nf_ptr(j1), nf_ptr(j1+1) - 1
                off_t(nf_j(ir)) = nf_ij(ir)
              end do
              call lmo_energy_atom (j1, iorbs(j1), ncf(i), icocc(nncf(i)+1), iorbs, off_t, avir_t, &
                aocc(nncf(i)+1), cutoff, p, fao, mpack, cocc(loopi+1), cocc(jl+1), sum)
              do ir = nf_ptr(j1), nf_ptr(j1+1) - 1
                off_t(nf_j(ir)) = -1
              end do
              !
              jl = jl + iorbs(j1)
            end do
          else
            do j = nncf(i) + 1, nncf(i) + ncf(i)
              j1 = icocc(j)
              kl = loopi
              do k = nncf(i) + 1, nncf(i) + ncf(i)
                k1 = icocc(k)
                k1j1 = ijbo (k1, j1)
                if (k1j1 >= 0) then
                  if (avir_t(k1)*p(k1j1+1)*aocc(k) >= cutoff) then
                    !
                    !  EXTRACT THE ATOM-ATOM INTERSECTION OF FAO
                    !
                    if (k1 > j1) then
                      !
                      !   LOWER TRIANGLE
                      !
                      do jx = 1, iorbs(j1)
                        sum1 = 0.d0
                        do i4 = 1, iorbs(k1)
                          ii = k1j1 + (i4-1) * iorbs(j1) + jx
                          sum1 = sum1 + fao(ii) * cocc(kl+i4)
                        end do
                        sum = sum + cocc(jl+jx) * sum1
                      end do
                    else if (k1 < j1) then
                      !
                      !   UPPER TRIANGLE
                      !
                      do jx = 1, iorbs(j1)
                        sum1 = 0.d0
                        do i4 = 1, iorbs(k1)
                          ii = k1j1 + (jx-1) * iorbs(k1) + i4
                          sum1 = sum1 + fao(ii) * cocc(kl+i4)
                        end do
                        sum = sum + cocc(jl+jx) * sum1
                      end do
                    else
                      !
                      !   DIAGONAL TERM
                      !
                      do jx = 1, iorbs(j1)
                        sum1 = 0.d0
                        do j4 = 1, jx
                          ii = k1j1 + (jx*(jx-1)) / 2 + j4
                          sum1 = sum1 + fao(ii) * cocc(kl+j4)
                        end do
                        ii = k1j1 + (jx*(jx+1)) / 2
                        do i4 = jx + 1, iorbs(k1)
                          ii = k1j1 + (i4*(i4-1)) / 2 + jx
                          sum1 = sum1 + fao(ii) * cocc(kl+i4)
                        end do
                        sum = sum + cocc(jl+jx) * sum1
                      end do
                    end if
                  end if
                end if
                kl = kl + iorbs(k1)
              end do
              !
              jl = jl + iorbs(j1)
            end do
          end if
          !
          eigs(i) = sum
          !
      end do
!$omp end do
      deallocate (avir_t)
      if (lijbo) deallocate (off_t)
!$omp end parallel
            oldlim = tiny * safety * 1.d-3
      fref = tiny ** 4
      if (times) then
        call timer (" AFTER DIAGG1 IN ITER")
      end if
    end if

    ovmax = tiny

contains

  subroutine grow_buf (bj, bv, btiny, bsumt)
    integer, allocatable, intent (inout) :: bj(:)
    double precision, allocatable, intent (inout) :: bv(:), btiny(:), bsumt(:)
    integer, allocatable :: ti(:)
    double precision, allocatable :: td(:)
    integer :: n
    n = size(bj)
    allocate (ti(2*n)); ti(1:n) = bj; call move_alloc (ti, bj)
    allocate (td(2*n)); td(1:n) = bv; call move_alloc (td, bv)
    allocate (td(2*n)); td(1:n) = btiny; call move_alloc (td, btiny)
    allocate (td(2*n)); td(1:n) = bsumt; call move_alloc (td, bsumt)
  end subroutine grow_buf

  subroutine vir_row (i, ws_t, aov_t, avir_t, nb, bj, bv, btiny, bsumt, stamp_t, cand_t, off_t, off2_t)
    !
    !  The work of the serial loop for one virtual LMO i (unchanged
    !  arithmetic), with thread-private work arrays and output buffers.
    !
    integer, intent (in) :: i
    double precision, intent (inout) :: ws_t(norbs), aov_t(numat), avir_t(norbs)
    integer, intent (inout) :: nb
    integer, allocatable, intent (inout) :: bj(:)
    double precision, allocatable, intent (inout) :: bv(:), btiny(:), bsumt(:)
    integer, intent (inout) :: stamp_t(:)
    integer, allocatable, intent (inout) :: cand_t(:)
    integer, intent (inout) :: off_t(:), off2_t(:)
    integer :: i1, i2, i4, ii, j, j1, j2, jj, jx, k, k1, kk, kl, l, loopi, loopj, kj, &
      i1j1, i1j2, i2j1, i2j2, nfl, ij0, nc, jc, ia, ib, q, r
    integer, allocatable :: itmp(:)
    logical :: lij
    double precision :: sum, tiny_l, sumt_l
      tiny_l = 0.d0
      sumt_l = 0.d0
      !
      loopi = ncvir(i)
      !  aov_t is zero on entry (see the reset at the end)
      l = 0
      do j = nnce(i) + 1, nnce(i) + nce(i)
        j1 = icvir(j)
        sum = 0.d0
        do k = l + 1, l + iorbs(j1)
          sum = sum + cvir(k+loopi) ** 2
        end do
        l = l + iorbs(j1)
        !
        !   AVIR(J1) HOLDS THE SQUARE OF THE CONTRIBUTION OF THE ATOM J1
        !   IN THE VIRTUAL LMO 'I'.
        !
        avir_t(j1) = sum
      end do
      !
      if (lijbo) then
        do jj = nnce(i) + 1, nnce(i) + nce(i)
          j1 = icvir(jj)
          !  nijbo(k1, j1) for every atom k1 (see MOZYME_C)
          do r = nf_ptr(j1), nf_ptr(j1+1) - 1
            off_t(nf_j(r)) = nf_ij(r)
          end do
          call fock_times_lmo (j1, iorbs(j1), nce(i), icvir(nnce(i)+1), iorbs, off_t, avir_t, cutoff, &
            p, fao, mpack, cvir(loopi+1), ws_t(nfirst(j1)))
          do r = nf_ptr(j1), nf_ptr(j1+1) - 1
            off_t(nf_j(r)) = -1
          end do
        end do
      else
        do jj = nnce(i) + 1, nnce(i) + nce(i)
          j1 = icvir(jj)
          do jx = 1, iorbs(j1)
            ws_t(nfirst(j1)+jx-1) = 0.0d00
          end do
          !
          kl = loopi
          do kk = nnce(i) + 1, nnce(i) + nce(i)
            k1 = icvir(kk)
            kj = ijbo (k1, j1)
            if (kj >= 0) then
              if (avir_t(k1)*p(kj+1) > cutoff) then
                !
                !  EXTRACT THE ATOM-ATOM INTERSECTION OF FAO
                !
                if (iorbs(k1) == 1 .and. iorbs(j1) == 1) then
                  ws_t(nfirst(j1)) = ws_t(nfirst(j1)) + fao(kj+1) * cvir(kl+1)
                else
                  if (k1 > j1) then
                    ii = kj
                    do i4 = 1, iorbs(k1)
                      do jx = 1, iorbs(j1)
                        ii = ii + 1
                        ws_t(nfirst(j1)+jx-1) = ws_t(nfirst(j1)+jx-1) + fao(ii) &
                             & * cvir(kl+i4)
                      end do
                    end do
                  else if (k1 < j1) then
                    ii = kj
                    do jx = 1, iorbs(j1)
                      do i4 = 1, iorbs(k1)
                        ii = ii + 1
                        ws_t(nfirst(j1)+jx-1) = ws_t(nfirst(j1)+jx-1) + fao(ii) &
                             & * cvir(kl+i4)
                      end do
                    end do
                  else
                    do jx = 1, iorbs(j1)
                      do i4 = 1, iorbs(j1)
                        if (i4 > jx) then
                          ii = kj + (i4*(i4-1)) / 2 + jx
                        else
                          ii = kj + (jx*(jx-1)) / 2 + i4
                        end if
                        ws_t(nfirst(j1)+jx-1) = ws_t(nfirst(j1)+jx-1) + fao(ii) &
                             & * cvir(kl+i4)
                      end do
                    end do
                  end if
                end if
              end if
            end if
            kl = kl + iorbs(k1)
          end do
        end do
      end if
      !
      !  Only the atoms of LMO i; aov_t stays zero on all other atoms
      do jj = nnce(i) + 1, nnce(i) + nce(i)
        j = icvir(jj)
          sum = 0.d0
          do k = nfirst(j), nlast(j)
            sum = sum + ws_t(k) ** 2
          end do
          !
          !   AOV(J) HOLDS THE SQUARE OF THE ENERGY CONTRIBUTION OF THE
          !   ATOM J IN THE VIRTUAL LMO 'I'.
          !
          aov_t(j) = sum
      end do
      !
      !   EVALUATE THE VIRTUAL ENERGY LEVELS
      !
      sum = 0.d0
      kl = loopi
      do kk = nnce(i) + 1, nnce(i) + nce(i)
        k1 = icvir(kk)
        if (aov_t(k1)*avir_t(k1) > cutoff) then
          do k = nfirst(k1), nlast(k1)
            kl = kl + 1
            sum = sum + ws_t(k) * cvir(kl)
          end do
        else
          kl = kl + iorbs(k1)
        end if
      end do
      !
      eigv(i) = sum
      !
      !  EVALUATE THE OCCUPIED-VIRTUAL LMO INTERACTION ENERGIES
      !
      if (idiagg <= 5 .or. Mod (idiagg, 2) == 0) then
        nfl = 0
        i1 = icvir(nnce(i)+1)
        if (nce(i) > 1) then
          i2 = icvir(nnce(i)+2)
        else
          i2 = i1
        end if
        if (lijbo) then
          !
          !  The occupied LMOs that can pass the test below, in increasing order
          !
          nc = 0
          do q = 1, 2
            ia = i1
            if (q == 2) then
              if (i2 == i1) exit
              ia = i2
            end if
            do r = nf_ptr(ia), nf_ptr(ia+1) - 1
              ib = nf_j(r)
              do k = lo_ptr(ib), lo_ptr(ib+1) - 1
                j = lo_j(k)
                if (stamp_t(j) /= i) then
                  stamp_t(j) = i
                  nc = nc + 1
                  if (nc > size(cand_t)) then
                    allocate (itmp(2*size(cand_t)))
                    itmp(1:nc-1) = cand_t(1:nc-1)
                    call move_alloc (itmp, cand_t)
                  end if
                  cand_t(nc) = j
                end if
              end do
            end do
          end do
          call sort_int (cand_t, nc)
          !  nijbo(i1, .) in off_t and nijbo(i2, .) in off2_t (see MOZYME_C)
          do r = nf_ptr(i1), nf_ptr(i1+1) - 1
            off_t(nf_j(r)) = nf_ij(r)
          end do
          do r = nf_ptr(i2), nf_ptr(i2+1) - 1
            off2_t(nf_j(r)) = nf_ij(r)
          end do
          do jc = 1, nc
            j = cand_t(jc)
            if (.true.) then
              !
              !  FAST TEST TO SEE IF THE INTEGRAL IS WORTH EVALUATING
              !
              j1 = icocc(nncf(j)+1)
              if (ncf(j) > 1) then
                j2 = icocc(nncf(j)+2)
              else
                j2 = j1
              end if
              !
              i1j1 = off_t(j1)
              i1j2 = off_t(j2)
              i2j1 = off2_t(j1)
              i2j2 = off2_t(j2)
              !
              if (i1j1 >= 0 .or. i1j2 >= 0 .or. i2j1 >= 0 .or. i2j2 >= 0) then
                sum = 0.d0
                if (i1j1 >= 0) then
                  sum = Abs (fao(i1j1+1))
                end if
                if (i1j2 >= 0) then
                  sum = sum + Abs (fao(i1j2+1))
                end if
                if (i2j1 >= 0) then
                  sum = sum + Abs (fao(i2j1+1))
                end if
                if (i2j2 >= 0) then
                  sum = sum + Abs (fao(i2j2+1))
                end if
                if (sum >= flim) then
                  loopj = ncocc(j)
                  call lmo_dot (ncf(j), icocc(nncf(j)+1), aocc(nncf(j)+1), cocc(loopj+1), iorbs, nfirst, &
                    aov_t, ws_t, cutoff, sum, lij)
                  sumt_l = sumt_l + Abs (sum)
                  tiny_l = Max (tiny_l, Abs (sum))
                  if (lij) then
                    if (Abs (sum) > oldlim) then
                      nfl = nfl + 1
                      nb = nb + 1
                      if (nb > size(bj)) call grow_buf (bj, bv, btiny, bsumt)
                      bj(nb) = j
                      bv(nb) = sum
                      btiny(nb) = tiny_l
                      bsumt(nb) = sumt_l
                    end if
                  end if
                end if
              end if
            end if
          end do
          do r = nf_ptr(i1), nf_ptr(i1+1) - 1
            off_t(nf_j(r)) = -1
          end do
          do r = nf_ptr(i2), nf_ptr(i2+1) - 1
            off2_t(nf_j(r)) = -1
          end do
        else
          do j = 1, nocc
            if (.true.) then
              !
              !  FAST TEST TO SEE IF THE INTEGRAL IS WORTH EVALUATING
              !
              j1 = icocc(nncf(j)+1)
              if (ncf(j) > 1) then
                j2 = icocc(nncf(j)+2)
              else
                j2 = j1
              end if
              !
              i1j1 = ijbo (i1, j1)
              i1j2 = ijbo (i1, j2)
              i2j1 = ijbo (i2, j1)
              i2j2 = ijbo (i2, j2)
              !
              if (i1j1 >= 0 .or. i1j2 >= 0 .or. i2j1 >= 0 .or. i2j2 >= 0) &
                   & then
                sum = 0.d0
                if (i1j1 >= 0) then
                  sum = Abs (fao(i1j1+1))
                end if
                if (i1j2 >= 0) then
                  sum = sum + Abs (fao(i1j2+1))
                end if
                if (i2j1 >= 0) then
                  sum = sum + Abs (fao(i2j1+1))
                end if
                if (i2j2 >= 0) then
                  sum = sum + Abs (fao(i2j2+1))
                end if
                if (sum >= flim) then
                  loopj = ncocc(j)
                  call lmo_dot (ncf(j), icocc(nncf(j)+1), aocc(nncf(j)+1), cocc(loopj+1), iorbs, nfirst, &
                    aov_t, ws_t, cutoff, sum, lij)
                  sumt_l = sumt_l + Abs (sum)
                  tiny_l = Max (tiny_l, Abs (sum))
                  if (lij) then
                    if (Abs (sum) > oldlim) then
                      nfl = nfl + 1
                      nb = nb + 1
                      if (nb > size(bj)) call grow_buf (bj, bv, btiny, bsumt)
                      bj(nb) = j
                      bv(nb) = sum
                      btiny(nb) = tiny_l
                      bsumt(nb) = sumt_l
                    end if
                  end if
                end if
              end if
            end if
          end do
        end if
        nfi(i) = nfl
      else
        ij0 = off(i)
        do jj = 1, nfmo(i)
          if (ij0+jj > nij) exit
          j = ifmo(2, ij0+jj)
          loopj = ncocc(j)
          call lmo_dot (ncf(j), icocc(nncf(j)+1), aocc(nncf(j)+1), cocc(loopj+1), iorbs, nfirst, &
            aov_t, ws_t, cutoff, sum, lij)
          sumt_l = sumt_l + Abs (sum)
          tiny_l = Max (tiny_l, Abs (sum))
          fmo(ij0+jj) = sum
        end do
      end if
      tinyi(i) = tiny_l
      sumti(i) = sumt_l
      do jj = nnce(i) + 1, nnce(i) + nce(i)
        aov_t(icvir(jj)) = 0.d0
      end do
  end subroutine vir_row
  !
  subroutine sort_int (a, n)
    !  Heapsort of a(1:n) into increasing order
    integer, intent (inout) :: a(:)
    integer, intent (in) :: n
    integer :: i, t
    do i = n/2, 1, -1
      call sift (a, i, n)
    end do
    do i = n, 2, -1
      t = a(1); a(1) = a(i); a(i) = t
      call sift (a, 1, i - 1)
    end do
  end subroutine sort_int
  !
  subroutine sift (a, start, n)
    integer, intent (inout) :: a(:)
    integer, intent (in) :: start, n
    integer :: root, child, t
    root = start
    do while (2*root <= n)
      child = 2*root
      if (child < n) then
        if (a(child) < a(child+1)) child = child + 1
      end if
      if (a(root) < a(child)) then
        t = a(root); a(root) = a(child); a(child) = t
        root = child
      else
        return
      end if
    end do
  end subroutine sift
end subroutine diagg1

!***********************************************************************
!
!  Inner loops of DIAGG1.  Their arrays are arguments so that the compiler
!  knows that the results do not overlap the data; inside the OpenMP regions
!  of DIAGG1 it has to assume that they may.  Atoms with four orbitals, the
!  most common case, are written out.  The order of the additions is that of
!  the general loops, so the results are the same.
!
!***********************************************************************
subroutine fock_times_lmo (j1, nj, n, atoms, iorbs, off, c2, cutoff, p, fao, np, c, ws)
   !
   !  WS(1:nj) = the elements of F*C on atom j1, for the LMO C on the n atoms ATOMS.
   !  off(k): start of block (k, j1) in the packed matrices, or -1.  c2(k): square of C on atom k.
   !
    implicit none
    integer, intent (in) :: j1, nj, n, np, atoms(n), iorbs(*), off(*)
    double precision, intent (in) :: c2(*), cutoff, p(np), fao(np), c(*)
    double precision, intent (out) :: ws(nj)
    integer :: i4, ii, jx, k1, kj, kk, kl, nk
    double precision :: w(9)
    w(1:nj) = 0.d0
    kl = 0
    do kk = 1, n
      k1 = atoms(kk)
      nk = iorbs(k1)
      kj = off(k1)
      if (kj >= 0) then
        if (c2(k1)*p(kj+1) > cutoff) then
          if (k1 == j1) then
            do i4 = 1, nj
              do jx = 1, nj
                if (i4 > jx) then
                  ii = kj + (i4*(i4-1)) / 2 + jx
                else
                  ii = kj + (jx*(jx-1)) / 2 + i4
                end if
                w(jx) = w(jx) + fao(ii) * c(kl+i4)
              end do
            end do
          else if (nk == 1) then
            do jx = 1, nj
              w(jx) = w(jx) + fao(kj+jx) * c(kl+1)
            end do
          else if (nk == 4 .and. nj == 4) then
            if (k1 > j1) then
              do i4 = 1, 4
                do jx = 1, 4
                  w(jx) = w(jx) + fao(kj+4*i4-4+jx) * c(kl+i4)
                end do
              end do
            else
              do i4 = 1, 4
                do jx = 1, 4
                  w(jx) = w(jx) + fao(kj+4*jx-4+i4) * c(kl+i4)
                end do
              end do
            end if
          else if (k1 > j1) then
            ii = kj
            do i4 = 1, nk
              do jx = 1, nj
                w(jx) = w(jx) + fao(ii+jx) * c(kl+i4)
              end do
              ii = ii + nj
            end do
          else
            ii = kj
            do jx = 1, nj
              do i4 = 1, nk
                w(jx) = w(jx) + fao(ii+i4) * c(kl+i4)
              end do
              ii = ii + nk
            end do
          end if
        end if
      end if
      kl = kl + nk
    end do
    ws(1:nj) = w(1:nj)
end subroutine fock_times_lmo

subroutine lmo_dot (n, atoms, a2, c, iorbs, nfirst, aov, ws, cutoff, sum, used)
   !
   !  SUM = C . WS for the occupied LMO C on the n atoms ATOMS, leaving out the atoms whose
   !  contribution is below the cutoff.  AOV is zero on atoms that WS does not contain.
   !  USED: at least one atom contributed.
   !
    implicit none
    integer, intent (in) :: n, atoms(n), iorbs(*), nfirst(*)
    double precision, intent (in) :: a2(n), c(*), aov(*), ws(*), cutoff
    double precision, intent (out) :: sum
    logical, intent (out) :: used
    integer :: k, k1, kk, kl, kw, nk
    used = .false.
    sum = 0.d0
    kl = 0
    do kk = 1, n
      k1 = atoms(kk)
      nk = iorbs(k1)
      if (a2(kk)*aov(k1) >= cutoff) then
        used = .true.
        kw = nfirst(k1) - 1
        do k = 1, nk
          sum = sum + ws(kw+k) * c(kl+k)
        end do
      end if
      kl = kl + nk
    end do
end subroutine lmo_dot

subroutine lmo_energy_atom (j1, nj, n, atoms, iorbs, off, c2, a2, cutoff, p, fao, np, c, cj, sum)
   !
   !  Adds to SUM the contribution of atom j1 to the energy C.F.C of the LMO C on the n atoms
   !  ATOMS.  CJ: the coefficients of atom j1; the other arguments as in FOCK_TIMES_LMO.
   !
    implicit none
    integer, intent (in) :: j1, nj, n, np, atoms(n), iorbs(*), off(*)
    double precision, intent (in) :: c2(*), a2(n), cutoff, p(np), fao(np), c(*), cj(nj)
    double precision, intent (inout) :: sum
    integer :: i4, ii, jx, k1, kj, kk, kl, nk
    double precision :: sum1
    kl = 0
    do kk = 1, n
      k1 = atoms(kk)
      nk = iorbs(k1)
      kj = off(k1)
      if (kj >= 0) then
        if (c2(k1)*p(kj+1)*a2(kk) >= cutoff) then
          if (k1 == j1) then
            do jx = 1, nj
              sum1 = 0.d0
              do i4 = 1, nj
                if (i4 > jx) then
                  ii = kj + (i4*(i4-1)) / 2 + jx
                else
                  ii = kj + (jx*(jx-1)) / 2 + i4
                end if
                sum1 = sum1 + fao(ii) * c(kl+i4)
              end do
              sum = sum + cj(jx) * sum1
            end do
          else if (k1 > j1) then
            do jx = 1, nj
              sum1 = 0.d0
              do i4 = 1, nk
                sum1 = sum1 + fao(kj+(i4-1)*nj+jx) * c(kl+i4)
              end do
              sum = sum + cj(jx) * sum1
            end do
          else
            do jx = 1, nj
              sum1 = 0.d0
              do i4 = 1, nk
                sum1 = sum1 + fao(kj+(jx-1)*nk+i4) * c(kl+i4)
              end do
              sum = sum + cj(jx) * sum1
            end do
          end if
        end if
      end if
      kl = kl + nk
    end do
end subroutine lmo_energy_atom

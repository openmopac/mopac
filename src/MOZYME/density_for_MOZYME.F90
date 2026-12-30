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

subroutine density_for_MOZYME (p, mode, nclose_loc, partp)
   !***********************************************************************
   !
   !   DENSIT COMPUTES THE DENSITY MATRIX GIVEN THE EIGENVECTOR MATRIX, AND
   !          INFORMATION ABOUT THE M.O. OCCUPANCY.
   !
   !  INPUT:  COCC  = COMPRESSED OCCUPIED EIGENVECTOR MATRIX
   !
   !   ON EXIT: P   = DENSITY MATRIX
   !
   !***********************************************************************
    use molkst_C, only: numat, mpack, keywrd
    use MOZYME_C, only : lijbo, sp_diag, ncf, ncocc, &
      nncf, iorbs, cocc, icocc, nf_ptr, nf_j, nf_ij
    use chanel_C, only: iw
!$  use omp_lib
    use molkst_C, only: omp_paths
    implicit none
    integer, intent (in) :: mode, nclose_loc
    double precision, dimension (mpack), intent (in) :: partp
    double precision, dimension (mpack), intent (inout) :: p
    logical :: first = .true.
    logical, save :: prnt
    integer :: i, j, j1, ja, jj, k, k1, k2, ka, kk, l, loop, nj, nt, ie, r
    integer, allocatable :: cnt(:), elmo(:), eoff(:), fill(:)
    !  Work array of each thread (lijbo): row j of nijbo, -1 where nijbo(j,.) < 0 (see MOZYME_C)
    integer, allocatable :: off_t(:)
    double precision :: spinfa, sum
    integer, external :: ijbo
    if (first) then
      first = .false.
      prnt = Index (keywrd, " DIAG ") /= 0
    end if
    !
    !  OpenMP: P is initialised in parallel.  In the LMO loop the atoms j are
    !  shared out (through a list, for each atom, of the LMOs that contain it);
    !  atom j writes only the blocks (j, k<=j), so no two threads write the
    !  same element and every element receives its contributions in the same
    !  LMO order as the serial code.
    !
!$omp parallel do schedule(static) private(i)
    do i = 1, mpack
      if (mode == 0) then
      !
      !  INITIALIZE P:  FULL DENSITY CALCULATION
      !
        p(i) = 0.d0
      else if (mode ==-1) then
      !
      !   FULL DENSITY MATRIX IS IN PARTP, REMOVE DENSITY DUE TO
      !   OLD LMO's USED IN SCF
      !
        p(i) = -0.5d0 * partp(i)
      else
      !
      !   PARTIAL DENSITY MATRIX IS IN PARTP, BUILD THE REST OF P
      !
        p(i) = 0.5d0 * partp(i)
      end if
    end do
!$omp end parallel do

    nt = 1
!$  nt = omp_get_max_threads()
    if (.not. omp_paths) then
    if (lijbo) then
      allocate (off_t(numat))
      off_t = -1
    end if
    do i = 1, nclose_loc
      loop = ncocc(i)
      ja = 0
      if (lijbo) then
        do jj = nncf(i) + 1, nncf(i) + ncf(i)
          j = icocc(jj)
          nj = iorbs(j)
          ka = loop
          call nijbo_row_in (j, off_t)
          do kk = nncf(i) + 1, nncf(i) + ncf(i)
            k = icocc(kk)
            if (j == k) then
              l = off_t(k)
              do j1 = 1, nj
                sum = cocc(ja+j1+loop)
                do k1 = 1, j1
                  k2 = ka + k1
                  l = l + 1
                  p(l) = p(l) + cocc(k2) * sum
                end do
              end do
            else if (j > k .and. off_t(k) >= 0) then
              l = off_t(k)
              do j1 = 1, nj
                sum = cocc(ja+j1+loop)
                do k1 = 1, iorbs(k)
                  k2 = ka + k1
                  l = l + 1
                  p(l) = p(l) + cocc(k2) * sum
                end do
              end do
            end if
            ka = ka + iorbs(k)
          end do
          call nijbo_row_out (j, off_t)
          ja = ja + nj
        end do
      else
        do jj = nncf(i) + 1, nncf(i) + ncf(i)
          j = icocc(jj)
          nj = iorbs(j)
          ka = loop
          do kk = nncf(i) + 1, nncf(i) + ncf(i)
            k = icocc(kk)
            l = ijbo (j, k)
            if (j == k) then
              do j1 = 1, nj
                sum = cocc(ja+j1+loop)
                do k1 = 1, j1
                  k2 = ka + k1
                  l = l + 1
                  p(l) = p(l) + cocc(k2) * sum
                end do
              end do
            else if (j > k .and. l >= 0) then
              do j1 = 1, nj
                sum = cocc(ja+j1+loop)
                do k1 = 1, iorbs(k)
                  k2 = ka + k1
                  l = l + 1
                  p(l) = p(l) + cocc(k2) * sum
                end do
              end do
            end if
            ka = ka + iorbs(k)
          end do
          ja = ja + nj
        end do
      end if
    end do
    else
      !
      !  Several threads: for every atom j, the list of the LMOs that contain
      !  it (in increasing LMO order) and the offset of j's coefficients in
      !  each.  The atoms are shared out; atom j writes only the blocks
      !  (j, k<=j), adding the LMO contributions in the serial order.
      !
      allocate (cnt(numat+1))
      cnt = 0
      do i = 1, nclose_loc
        do jj = nncf(i) + 1, nncf(i) + ncf(i)
          j = icocc(jj)
          cnt(j+1) = cnt(j+1) + 1
        end do
      end do
      cnt(1) = 0
      do j = 1, numat
        cnt(j+1) = cnt(j+1) + cnt(j)
      end do
      allocate (elmo(Max(cnt(numat+1),1)), eoff(Max(cnt(numat+1),1)), fill(numat))
      fill(1:numat) = cnt(1:numat)
      do i = 1, nclose_loc
        ja = 0
        do jj = nncf(i) + 1, nncf(i) + ncf(i)
          j = icocc(jj)
          fill(j) = fill(j) + 1
          elmo(fill(j)) = i
          eoff(fill(j)) = ja
          ja = ja + iorbs(j)
        end do
      end do
!$omp parallel private(i, j, j1, ja, jj, k, k1, k2, ka, kk, l, loop, nj, sum, ie, r, off_t)
      if (lijbo) then
        allocate (off_t(numat))
        off_t = -1
      end if
!$omp do schedule(dynamic, 4)
      do j = 1, numat
        nj = iorbs(j)
        if (cnt(j+1) == cnt(j)) cycle
        if (lijbo) then
          !  Only the atoms k <= j: the others stay at -1 and are skipped
          do r = nf_ptr(j), nf_ptr(j+1) - 1
            if (nf_j(r) <= j) off_t(nf_j(r)) = nf_ij(r)
          end do
          call density_atom (j, nj, cnt(j+1) - cnt(j), elmo(cnt(j)+1), eoff(cnt(j)+1), off_t, p, mpack, &
            nncf, ncf, ncocc, icocc, iorbs, cocc)
          do r = nf_ptr(j), nf_ptr(j+1) - 1
            off_t(nf_j(r)) = -1
          end do
          cycle
        end if
        do ie = cnt(j) + 1, cnt(j+1)
          i = elmo(ie)
          ja = eoff(ie)
          loop = ncocc(i)
          ka = loop
          do kk = nncf(i) + 1, nncf(i) + ncf(i)
            k = icocc(kk)
            l = ijbo (j, k)
            if (j == k) then
              do j1 = 1, nj
                sum = cocc(ja+j1+loop)
                do k1 = 1, j1
                  k2 = ka + k1
                  l = l + 1
                  p(l) = p(l) + cocc(k2) * sum
                end do
              end do
            else if (j > k .and. l >= 0) then
              do j1 = 1, nj
                sum = cocc(ja+j1+loop)
                do k1 = 1, iorbs(k)
                  k2 = ka + k1
                  l = l + 1
                  p(l) = p(l) + cocc(k2) * sum
                end do
              end do
            end if
            ka = ka + iorbs(k)
          end do
        end do
      end do
!$omp end do
      if (lijbo) deallocate (off_t)
!$omp end parallel
      deallocate (cnt, elmo, eoff, fill)
    end if
    if (mode == 0 .or. mode == 1) then
      !
      !    FULL DENSITY CALCULATION.  MULTIPLY BY 2 FOR SPIN
      !
      spinfa = 2.d0
    else if (mode ==-1) then
      !
      !   MAKING PARTIAL DENSITY MATRIX. REVERSE SIGN ONCE MORE
      !
      spinfa = -2.d0
    else
      spinfa = 1.d0
    end if
   !
    if (Abs(spinfa - 1.d0) > 1.d-10) then
!$omp parallel do schedule(static) private(i)
      do i = 1, mpack
        p(i) = spinfa * p(i)
      end do
!$omp end parallel do
    end if
    if (prnt) then
      sum = 0.d0
      if (lijbo) then
        do i = 1, numat
          j = sp_diag(i) + 1
          if (iorbs(i) > 0) then
            sum = sum + p(j)
          end if
          if (iorbs(i) == 4) then
            sum = sum + p(j+2) + p(j+5) + p(j+9)
          end if
        end do
      else
        do i = 1, numat
          j = ijbo (i, i) + 1
          if (iorbs(i) > 0) then
            sum = sum + p(j)
          end if
          if (iorbs(i) == 4) then
            sum = sum + p(j+2) + p(j+5) + p(j+9)
          end if
        end do
      end if
      write (iw,*) " COMPUTED NUMBER OF ELECTRONS:", sum
    end if
end subroutine density_for_MOZYME

subroutine density_atom (j, nj, nlmo, elmo, eoff, off, p, np, nncf, ncf, ncocc, icocc, iorbs, cocc)
   !***********************************************************************
   !
   !   Adds to P the blocks (j, k<=j) of atom j from the nlmo LMOs that
   !   contain it: elmo holds the LMOs, eoff the offsets of atom j in them,
   !   off(k) the start of block (j, k) in P, or -1 if there is none or k > j.
   !
   !   The arrays are arguments so that the compiler knows that P does not
   !   overlap them; inside the OpenMP region it has to assume that it may.
   !
   !***********************************************************************
    implicit none
    integer, intent (in) :: j, nj, nlmo, np
    integer, intent (in) :: elmo(nlmo), eoff(nlmo), off(*), nncf(*), ncf(*), ncocc(*), icocc(*), iorbs(*)
    double precision, intent (in) :: cocc(*)
    double precision, intent (inout) :: p(np)
    integer :: i, ie, j1, k, k1, ka, kk, l, loop, nk
    double precision :: c(9), c1, c2, c3, c4
    do ie = 1, nlmo
      i = elmo(ie)
      loop = ncocc(i)
      c(1:nj) = cocc(loop+eoff(ie)+1:loop+eoff(ie)+nj)
      ka = loop
      do kk = nncf(i) + 1, nncf(i) + ncf(i)
        k = icocc(kk)
        nk = iorbs(k)
        l = off(k)
        if (l >= 0) then
          if (k == j) then
            do j1 = 1, nj
              do k1 = 1, j1
                p(l+k1) = p(l+k1) + cocc(ka+k1) * c(j1)
              end do
              l = l + j1
            end do
          else if (nk == 4) then
            c1 = cocc(ka+1)
            c2 = cocc(ka+2)
            c3 = cocc(ka+3)
            c4 = cocc(ka+4)
            do j1 = 1, nj
              p(l+1) = p(l+1) + c1 * c(j1)
              p(l+2) = p(l+2) + c2 * c(j1)
              p(l+3) = p(l+3) + c3 * c(j1)
              p(l+4) = p(l+4) + c4 * c(j1)
              l = l + 4
            end do
          else if (nk == 1) then
            c1 = cocc(ka+1)
            do j1 = 1, nj
              p(l+j1) = p(l+j1) + c1 * c(j1)
            end do
          else
            do j1 = 1, nj
              do k1 = 1, nk
                p(l+k1) = p(l+k1) + cocc(ka+k1) * c(j1)
              end do
              l = l + nk
            end do
          end if
        end if
        ka = ka + nk
      end do
    end do
end subroutine density_atom

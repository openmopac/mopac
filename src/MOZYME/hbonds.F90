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

subroutine hbonds (fao, nocc, nvir, iused, nij_loc, cutoff)
   !**********************************************************************
   !                                                                     *
   !   HBONDS IDENTIFIES HYDROGEN BONDS WHICH HAVE NOT BEEN CREATED IN   *
   !          EARLIER STEPS                                              *
   !                                                                     *
   !**********************************************************************
   !                                                                     *
   !  FAO:      Fock matrix over atomic orbitals                         *
   !  FMO:      Fock matrix over molecular orbitals                      *
   !  VECTOR:   Eigenvectors of M.O.s                                    *
   !  FILLED:   Occupied M.O.s                                           *
   !  EMPTY:    Virtual M.O.s                                            *
   !  NOCC:     Number of occupied M.O.s                                 *
   !  EIG:      All the eigenvalues                                      *
   !  N:        Number of M.O.s = number of A.O.s*                       *
   !                                                                     *
   !  On exit:  NIJ = NUMBER OF HYDROGEN BONDS WHICH NEED TO BE CREATED  *
   !                                                                     *
   !**********************************************************************
    use molkst_C, only: numat, norbs, mpack
    use MOZYME_C, only : nncf, ncf, nnce, nce, iorbs, icocc, icvir, &
    fmo, ifmo, lijbo, pl_ptr, pl_j, pl_ij
    use common_arrays_C, only:  p
    implicit none
    integer, intent (out) :: nij_loc
    integer, intent (in) :: nocc, nvir
    double precision, intent (in) :: cutoff
    integer, dimension (norbs), intent (out) :: iused
    double precision, dimension (mpack), intent (in) :: fao
    integer :: i
    integer :: j, k, kk, l, ll, m
    double precision :: sumf, sump
    integer, external :: ijbo
    intrinsic Min
   !
   !   CHECK FOCK MATRIX AND DENSITY MATRIX TO ENSURE THAT ALL
   !   FOCK MATRIX ELEMENTS ARE BEING CORRECTLY HANDLED BY THE
   !   DIAGONALISER.
   !
    nij_loc = 0
    if (lijbo .and. allocated(pl_ptr)) then
      call hbonds_lists ()
      return
    end if
    do i = 1, numat
      do j = 1, i - 1
        if (ijbo(i, j) >= 0) then
          ll = ijbo (i, j)
          sumf = 0.d0
          sump = 0.d0
          do k = 1, iorbs(i)
            do l = 1, iorbs(j)
              ll = ll + 1
              sumf = sumf + fao(ll) ** 2
              sump = sump + p(ll) ** 2
            end do
          end do
          if (sump < 1.d-10 .and. sumf > cutoff) then
            m = 0
            do k = 1, nocc
              !
              !  If the LMO only contains one atom, do NOT check the
              !  second atom.
              !
              kk = Min (ncf(k)-1, 1)
              l = nncf(k) + 1
              if (icocc(l) == i .or. icocc(l+kk) == i .or. icocc(l) == j .or. &
             & icocc(l+kk) == j) then
                m = m + 1
                iused(m) = k
              end if
            end do
            do k = 1, nvir
              !
              !  If the LMO only contains one atom, do NOT check the
              !  second atom.
              !
              kk = Min (nce(k)-1, 1)
              l = nnce(k) + 1
              if (icvir(l) == i .or. icvir(l+kk) == i .or. icvir(l) == j .or. &
             & icvir(l+kk) == j) then
                do l = 1, m
                  nij_loc = nij_loc + 1
                  fmo(nij_loc) = 0.1d0
                  ifmo(2, nij_loc) = iused(l)
                  ifmo(1, nij_loc) = k
                end do
              end if
            end do
          end if
        end if
      end do
    end do
contains
!
!  hbonds with the pair lists and an atom -> LMO index.  The pairs (i, j < i)
!  with ijbo(i, j) >= 0 are those of the pair list of i, in the same order.  An
!  LMO is selected for the pair if one of its first two atoms (as tested above)
!  is i or j; the index lists, for each atom, the LMOs with that atom among
!  their first two, in increasing order, so the union for i and j, merged in
!  increasing order, is the set the full scan finds, in the same order.  fmo and
!  ifmo are therefore filled exactly as above.
!
  subroutine hbonds_lists ()
    integer, allocatable :: o_ptr(:), o_lmo(:), v_ptr(:), v_lmo(:), vsel(:)
    integer :: n, mv, nv
    call lmo_index (nocc, ncf, nncf, icocc, o_ptr, o_lmo)
    call lmo_index (nvir, nce, nnce, icvir, v_ptr, v_lmo)
    allocate (vsel(Max (nvir, 1)))
    do i = 1, numat
      do n = pl_ptr(i), pl_ptr(i+1) - 1
        j = pl_j(n)
        ll = pl_ij(n)
        sumf = 0.d0
        sump = 0.d0
        do k = 1, iorbs(i)
          do l = 1, iorbs(j)
            ll = ll + 1
            sumf = sumf + fao(ll) ** 2
            sump = sump + p(ll) ** 2
          end do
        end do
        if (sump < 1.d-10 .and. sumf > cutoff) then
          call merge_lmos (o_ptr, o_lmo, i, j, iused, m)
          call merge_lmos (v_ptr, v_lmo, i, j, vsel, nv)
          do mv = 1, nv
            k = vsel(mv)
            do l = 1, m
              nij_loc = nij_loc + 1
              fmo(nij_loc) = 0.1d0
              ifmo(2, nij_loc) = iused(l)
              ifmo(1, nij_loc) = k
            end do
          end do
        end if
      end do
    end do
    deallocate (o_ptr, o_lmo, v_ptr, v_lmo, vsel)
  end subroutine hbonds_lists

  subroutine lmo_index (nlmo, nc, nnc, ic, ptr, lmo)
!  ptr/lmo: for each atom, the LMOs (increasing) with that atom among the two
!  atoms ic(l), ic(l+kk) tested in the full scan
    integer, intent (in) :: nlmo, nc(*), nnc(*), ic(*)
    integer, allocatable, intent (out) :: ptr(:), lmo(:)
    integer :: kx, kk1, l1, a(2), na, ia, pass
    allocate (ptr(numat + 1))
    ptr = 0
    do pass = 1, 2
      if (pass == 2) then
        do kx = 1, numat
          ptr(kx + 1) = ptr(kx + 1) + ptr(kx)
        end do
        allocate (lmo(Max (ptr(numat + 1), 1)))
      end if
      do kx = 1, nlmo
        kk1 = Min (nc(kx)-1, 1)
        l1 = nnc(kx) + 1
        a(1) = ic(l1)
        a(2) = a(1)
        if (l1 + kk1 >= 1) a(2) = ic(l1 + kk1)
        na = 2
        if (a(2) == a(1)) na = 1
        do ia = 1, na
          if (a(ia) < 1 .or. a(ia) > numat) cycle   !  can never equal i or j
          if (pass == 1) then
            ptr(a(ia) + 1) = ptr(a(ia) + 1) + 1
          else
            ptr(a(ia)) = ptr(a(ia)) + 1
            lmo(ptr(a(ia))) = kx
          end if
        end do
      end do
    end do
!  ptr(a) is now the end of atom a's entries: make it 1-based starts
    do kx = numat, 1, -1
      ptr(kx + 1) = ptr(kx)
    end do
    ptr(1) = 0
    ptr = ptr + 1
  end subroutine lmo_index

  subroutine merge_lmos (ptr, lmo, ia, ja, out, nout)
!  The union, in increasing order, of the LMOs listed for atoms ia and ja
    integer, intent (in) :: ptr(:), lmo(:), ia, ja
    integer, intent (out) :: out(*), nout
    integer :: p1, p2, e1, e2, x
    p1 = ptr(ia)
    e1 = ptr(ia + 1) - 1
    p2 = ptr(ja)
    e2 = ptr(ja + 1) - 1
    nout = 0
    do while (p1 <= e1 .or. p2 <= e2)
      if (p2 > e2) then
        x = lmo(p1)
        p1 = p1 + 1
      else if (p1 > e1) then
        x = lmo(p2)
        p2 = p2 + 1
      else if (lmo(p1) < lmo(p2)) then
        x = lmo(p1)
        p1 = p1 + 1
      else if (lmo(p2) < lmo(p1)) then
        x = lmo(p2)
        p2 = p2 + 1
      else
        x = lmo(p1)
        p1 = p1 + 1
        p2 = p2 + 1
      end if
      nout = nout + 1
      out(nout) = x
    end do
  end subroutine merge_lmos
end subroutine hbonds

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

  subroutine diagg2 (nocc, nvir,  eigv, iused, latoms, &
     & nij, idiagg, storei, storej)
   !***********************************************************************
   !
   !   DIAGG2  PERFORMS A SIMPLE JACOBIAN ANNIHILATION OF THE ENERGY TERMS
   !   CONNECTING THE OCCUPIED LMOS AND THE VIRTUAL LMOS.  THE ENERGY TERMS
   !   ARE IN THE ARRAY FMO, AND THE INDICES OF THE LMOS ARE IN IFMO.
   !
   !***********************************************************************
    use molkst_C, only: numat, norbs, numcal, keywrd, id
    use MOZYME_C, only : nvirtual, icocc_dim, shift, &
       & icvir_dim, cocc_dim, cvir_dim, ipad2, thresh, tiny, sumb, &
       ncf, nce, nncf, nnce, ncocc, ncvir, iorbs, cocc, cvir, icocc, icvir, &
       ifmo, fmo
!
    use common_arrays_C, only : eigs, nat
    use parameters_C, only: main_group
    use chanel_C, only: iw
!$  use omp_lib
    use molkst_C, only: omp_paths
    implicit none
    integer, intent (in) :: idiagg, nij, nocc, nvir
    logical, dimension (numat), intent (out) :: latoms
    integer, dimension (numat), intent (out) :: iused
    double precision, dimension (norbs), intent (out) :: storei, storej
    double precision, dimension (nvirtual), intent (in) :: eigv
    logical :: bug = .false.
    logical :: retry
    logical, save :: debug, times
    integer :: i, ii, jur, l
    integer, save :: icalcn = 0
    integer :: ij, ilr, incv, iur, j, jlr, jncf, k, le, lf, lij, loopi, loopj, &
   & mie, mle, mlee, mlf, mlff, ncei, ncfj, nrej
    double precision :: a, alpha, b, beta, biglim, c, d, e, sum
    double precision, save :: const, eps, eta, bigeps
    double precision, external :: reada
    integer, dimension (2) :: nrejct
    ! OpenMP: rotations grouped by level, so that each LMO receives its rotations in serial order
    integer :: nact, kk, nthr, m, m1, depth
    integer, allocatable :: act(:), lasto(:), lastv(:), po(:), pv(:), lev(:), ord(:), lstart(:)
    logical, allocatable :: sel(:)
    integer, allocatable :: iused_t(:)
    logical, allocatable :: latoms_t(:)
    double precision, allocatable :: storei_t(:), storej_t(:)
    double precision :: sumb_r
    data nrejct / 2 * 0 /
    if (numcal /= icalcn) then
      icalcn = numcal
      times = (Index (keywrd, " TIMES") /= 0)
      debug = (Index (keywrd, " DIAGG2") /= 0)
      !
      !   IF THE SYSTEM IS A SOLID, THEN DAMP ROTATION OF VECTORS,
      !   IN AN ATTEMPT TO PREVENT AUTOREGENERATIVE CHARGE OSCILLATION.
      !
      i = Index (keywrd, " DAMP")
      if (i /= 0) then
        const = reada (keywrd, i+5)
      else if (id == 3) then
        const = 0.5d0
      else
        a = 1.d0               !  If a transition metal, set DAMP to 0.5d0
        do i = 1, numat        !
          if (.not. main_group(nat(i)))  a = 0.5d0
        end do
        const = a
      end if
      !
      !   EPS IS THE SMALLEST NUMBER WHICH, WHEN ADDED TO 1.D0, IS NOT
      !   EQUAL TO 1.D0
      call epseta (eps, eta)
      !
      !   INCREASE EPS TO ALLOW FOR A LOT OF ROUND-OFF
      !
      bigeps = 50.d0 * Sqrt (eps)
    end if
   !
   !  RETRY IS .TRUE. IF THE NUMBER OF REJECTED ANNIHILATIONS IS IN THE
   !         RANGE 1 TO 20  AND THE SAME ON TWO ITERATIONS.  THIS WILL
   !         OCCUR NEAR THE END OF A SCF CALCULATION, WHEN ONLY A FEW
   !         LMOS ARE BADLY BEHAVED.
   !
    retry = (nrejct(1) == nrejct(2) .and. nrejct(1) /= 0 .and. nrejct(1) < 20)
    if (Mod(idiagg, 5) == 0 .or. idiagg <= 5) then
      tiny = -1.d0
      biglim = -1.d0
    else
      tiny = 0.01d0 * tiny
      biglim = bigeps
    end if
   !***********************************************************************
   !
   !   DO A CRUDE 2 BY 2 ROTATION TO "ELIMINATE" SIGNIFICANT ELEMENTS
   !
   !***********************************************************************
    iused(:) = -1
    latoms(:) = .false.
    if (debug) then
      write (iw,*)
      write (iw,*) "            SIZE OF OCCUPIED ARRAYS IN DIAGG2"
      write (iw,*)
      write (iw,*) "    LMO    NNCF     NCF   SPACE  ", " NCOCC    SIZE   SPACE"
      do i = 1, nocc - 1
        l = ncocc(i)
        do j = nncf(i) + 1, nncf(i) + ncf(i)
          l = l + iorbs(icocc(j))
        end do
        write (iw, "(7I8)") i, nncf (i), ncf (i), nncf (i+1) - &
       & nncf(i) - ncf(i), ncocc(i), l - ncocc(i), ncocc(i+1) - l
      end do
      i = nocc
      l = ncocc(i)
      do j = nncf(i) + 1, nncf(i) + ncf(i)
        l = l + iorbs(icocc(j))
      end do
      write (iw, "(7I8)") i, nncf (i), ncf (i), icocc_dim - nncf (i) - ncf &
     & (i), ncocc(i), l - ncocc(i), cocc_dim - l
      write (iw,*)
      write (iw,*) "            SIZE OF VIRTUAL ARRAYS IN DIAGG2"
      write (iw,*)
      write (iw,*) "    LMO    NNCE     NCE   SPACE  ", " NCVIR    SIZE   SPACE"
      do i = 1, nvir - 1
        l = ncvir(i)
        do j = nnce(i) + 1, nnce(i) + nce(i)
          l = l + iorbs(icvir(j))
        end do
        write (iw, "(7I8)") i, nnce (i), nce (i), nnce (i+1) - nnce (i) - nce &
       & (i), ncvir(i), l - ncvir(i), ncvir(i+1) - l
      end do
      i = nvir
      l = ncvir(i)
      do j = nnce(i) + 1, nnce(i) + nce(i)
        l = l + iorbs(icvir(j))
      end do
      write (iw, "(7I8)") i, nnce (i), nce (i), icvir_dim - nnce (i) - nce (i), &
     & ncvir(i), l - ncvir(i), cvir_dim - l
      if (bug) then
        write (iw,*)
        write (iw, "(A,I3,A)") " THIS FAULT CAN PROBABLY BE " // &
                             & "CORRECTED BY USE OF KEYWORD 'NLMO=", &
                             & ipad2 + 50, "'"
        write (iw,*)
        call mopend ("VALUE OF NLMO IS TOO SMALL")
      end if
    end if
    sumb = 0.d0
    nrej = 0
    lij = 0
    !
    !  OpenMP: a rotation changes only its occupied LMO j and virtual LMO i,
    !  and its angle depends only on fmo(ij) and the LMO energies, which do
    !  not change here.  Each selected rotation must come after the previous
    !  rotation (in the serial ij order) of its own occupied LMO and of its
    !  own virtual LMO, so that every LMO receives its rotations in the
    !  serial order.  The rotations are grouped by level (level = 1 + the
    !  level of those two predecessors): the rotations of one level share no
    !  LMO, so they run in parallel, and the levels run one after another.
    !  (An earlier version let each rotation spin on an atomic flag until its
    !  predecessors were done; ifort compiles an atomic read into a call to
    !  the OpenMP runtime, and the spinning threads made this part about 11
    !  times slower than with gfortran.)
    !
    allocate (act(Max(nij,1)), sel(Max(nij,1)))
!$omp parallel do schedule(static) private(ij, i, j, c, d)
    do ij = 1, nij
      sel(ij) = .false.
      i = ifmo(1, ij)
      j = ifmo(2, ij)
      if (Abs (fmo(ij)) >= tiny) then
        c = fmo(ij) * const
        d = eigs(j) - eigv(i) - shift
        sel(ij) = (Abs (c/d) >= biglim)
      end if
    end do
!$omp end parallel do
    nact = 0
    do ij = 1, nij
      if (sel(ij)) then
        nact = nact + 1
        act(nact) = ij
      end if
    end do
    lij = nact
    nthr = 1
!$  nthr = omp_get_max_threads()
    sumb_r = 0.d0
    if (.not. omp_paths .or. nact < 2 .or. nthr == 1) then
      !
      !  One thread: the serial order, which keeps the rotations of a virtual LMO together and so
      !  uses the cache better than the levels.  Each LMO receives the same rotations in the same
      !  order either way, so the LMOs are identical.
      !
      do kk = 1, nact
        call rot_pair (act(kk), iused, latoms, storei, storej, sumb_r, nrej)
      end do
    else
      allocate (lasto(nocc), lastv(nvir), po(nact), pv(nact), lev(0:nact), ord(nact))
      lasto = 0
      lastv = 0
      lev(0) = 0
      depth = 0
      do kk = 1, nact
        i = ifmo(1, act(kk))
        j = ifmo(2, act(kk))
        po(kk) = lasto(j)
        pv(kk) = lastv(i)
        lasto(j) = kk
        lastv(i) = kk
        lev(kk) = 1 + Max (lev(po(kk)), lev(pv(kk)))
        depth = Max (depth, lev(kk))
      end do
      !  ord: the rotations sorted by level (stable)
      allocate (lstart(depth+1))
      lstart = 0
      do kk = 1, nact
        lstart(lev(kk)+1) = lstart(lev(kk)+1) + 1
      end do
      lstart(1) = 0
      do m = 2, depth + 1
        lstart(m) = lstart(m) + lstart(m-1)
      end do
      do kk = 1, nact
        lstart(lev(kk)) = lstart(lev(kk)) + 1
        ord(lstart(lev(kk))) = kk
      end do
!$omp parallel default(shared) private(l, m, m1, iused_t, latoms_t, storei_t, storej_t) &
!$omp   reduction(+:sumb_r, nrej)
      allocate (iused_t(numat), latoms_t(numat), storei_t(norbs), storej_t(norbs))
      iused_t = -1
      latoms_t = .false.
      do l = 1, depth
        m1 = 1
        if (l > 1) m1 = lstart(l-1) + 1
!$omp do schedule(dynamic, 4)
        do m = m1, lstart(l)
          call rot_pair (act(ord(m)), iused_t, latoms_t, storei_t, storej_t, sumb_r, nrej)
        end do
!$omp end do
      end do
      deallocate (iused_t, latoms_t, storei_t, storej_t)
!$omp end parallel
      deallocate (lasto, lastv, po, pv, lev, ord, lstart)
    end if
    sumb = sumb_r
    deallocate (act, sel)
    nrejct(2) = nrejct(1)
    nrejct(1) = nrej
    if (times) then
      call timer (" AFTER DIAGG2 IN ITER")
    end if

contains

  subroutine rot_pair (ij, iused, latoms, storei, storej, sumb_l, nrej_l)
    !
    !  One 2 by 2 rotation of the serial loop (unchanged arithmetic) for the
    !  pair ij, with work arrays supplied by the caller.
    !
    integer, intent (in) :: ij
    integer, dimension (numat), intent (inout) :: iused
    logical, dimension (numat), intent (inout) :: latoms
    double precision, dimension (norbs), intent (inout) :: storei, storej
    double precision, intent (inout) :: sumb_l
    integer, intent (inout) :: nrej_l
    integer :: i, ii, jur, j, ilr, incv, iur, jlr, jncf, le, lf, loopi, loopj, &
      mie, mle, mlee, mlf, mlff, ncei, ncfj, nui, nuj
    logical :: backup
    double precision :: a, alpha, b, beta, c, d, e, sum
    i = ifmo(1, ij)
    j = ifmo(2, ij)
    c = fmo(ij) * const
    d = eigs(j) - eigv(i) - shift
          ncfj = ncf(j)
          ncei = nce(i)
      !
      !  STORE LMOS FOR POSSIBLE REJECTION, IF LMOS EXPAND TOO MUCH.
      !
          jlr = ncocc(j) + 1
          if (j /= nocc) then
            jur = ncocc(j+1)
            jncf = nncf(j+1)
          else
            jur = cocc_dim
            jncf = icocc_dim
          end if
          jur = Min (jlr+norbs-1, jur)
          ilr = ncvir(i) + 1
          if (i /= nvir) then
            iur = ncvir(i+1)
            incv = nnce(i+1)
          else
            iur = cvir_dim
            incv = icvir_dim
          end if
          iur = Min (ilr+norbs-1, iur)
          !  Only the coefficients in use: the free space behind them holds nothing
          nuj = 0
          do lf = nncf(j) + 1, nncf(j) + ncfj
            nuj = nuj + iorbs(icocc(lf))
          end do
          nui = 0
          do le = nnce(i) + 1, nnce(i) + ncei
            nui = nui + iorbs(icvir(le))
          end do
          !  In the worst case each LMO gains all the atoms of the other.  If there is room
          !  for that, then the rotation cannot be rejected and no copy is needed.
          backup = (ncfj + ncei > Min (jncf - nncf(j), incv - nnce(i)) .or. &
                    nuj + nui > Min (jur - ncocc(j), iur - ncvir(i)))
          if (backup) then
            storej(1:nuj) = cocc(jlr:jlr+nuj-1)
            storei(1:nui) = cvir(ilr:ilr+nui-1)
          end if
          !
          !   STORAGE DONE.
          !
          e = Sign (Sqrt(4.d0*c*c+d*d), d)
          alpha = Sqrt (0.5d0*(1.d0+d/e))
          do
            beta = -Sign (Sqrt(1.d0-alpha*alpha), c)
            sumb_l = sumb_l + Abs (beta)
            !
            ! IDENTIFY THE ATOMS IN THE OCCUPIED LMO.  ATOMS NOT USED ARE
            ! FLAGGED BY '-1' IN IUSED.
            !
            mlf = 0
            !
            do lf = nncf(j) + 1, nncf(j) + ncf(j)
              ii = icocc(lf)
              iused(ii) = mlf
              mlf = mlf + iorbs(ii)
            end do
            loopi = ncvir(i)
            loopj = ncocc(j)
            mle = 0
         !
         !      ROTATION OF PSEUDO-EIGENVECTORS
         !
            do le = nnce(i) + 1, nnce(i) + nce(i)
              mie = icvir(le)

              latoms(mie) = .true.
              mlff = iused(mie) + loopj
              if (iused(mie) >= 0) then
                !
                !  TWO BY TWO ROTATION OF ATOMS WHICH ARE COMMON
                !  TO OCCUPIED LMO J AND VIRTUAL LMO I
                !
                do mlee = mle + 1 + loopi, mle + iorbs(mie) + loopi
                  mlff = mlff + 1
                  a = cocc(mlff)
                  b = cvir(mlee)
                  cocc(mlff) = alpha * a + beta * b
                  cvir(mlee) = alpha * b - beta * a
                end do
              else
                !
                !   FILLED  LMO ATOM 'MIE' DOES NOT EXIST.
                !   CHECK IF IT SHOULD EXIST
                !
                sum = 0.d0
                do mlee = mle + 1 + loopi, mle + iorbs(mie) + loopi
                  sum = sum + (beta*cvir(mlee)) ** 2
                end do
                if (sum > thresh) then
                  !
                  if (nncf(j)+ncf(j) >= jncf) go to 1000
                  if (mlf+iorbs(mie)+loopj > jur) go to 1000
                  !
                  !  YES, OCCUPIED LMO ATOM 'MIE' SHOULD EXIST
                  !
                  ncf(j) = ncf(j) + 1
                  icocc(nncf(j)+ncf(j)) = mie
                  !
                  iused(mie) = mlf
                  mlf = mlf + iorbs(mie)
                  !
                  !   PUT INTENSITY INTO OCCUPIED LMO ATOM 'MIE'
                  !
                  mlff = iused(mie) + loopj
                  do mlee = mle + 1 + loopi, mle + iorbs(mie) + loopi
                    mlff = mlff + 1
                    cocc(mlff) = beta * cvir(mlee)
                    cvir(mlee) = alpha * cvir(mlee)
                  end do
                end if
              end if
              mle = mle + iorbs(mie)
            end do
            !
            !  NOW CHECK ALL ATOMS WHICH WERE IN THE OCCUPIED LMO
            !  WHICH ARE NOT IN THE VIRTUAL LMO, TO SEE IF THEY
            !  SHOULD BE IN THE VIRTUAL LMO.
            !
            do lf = nncf(j) + 1, nncf(j) + ncf(j)
              ii = icocc(lf)

              if ( .not. latoms(ii)) then
                sum = 0.d0
                do mlff = iused(ii) + loopj + 1, iused(ii) + loopj + &
                     & iorbs(ii)
                  sum = sum + (beta*cocc(mlff)) ** 2
                end do
                if (sum > thresh) then
                  if (nnce(i)+nce(i) >= incv) go to 1000
                  if (mle+iorbs(ii)+loopi > iur) go to 1000
                  !
                  !  YES, VIRTUAL  LMO ATOM 'II' SHOULD EXIST
                  !
                  nce(i) = nce(i) + 1
                  icvir(nnce(i)+nce(i)) = ii
                  latoms(ii) = .true.
                  !
                  !   PUT INTENSITY INTO VIRTUAL  LMO ATOM 'II'
                  !
                  mlff = iused(ii) + loopj
                  do mlee = mle + 1 + loopi, mle + iorbs(ii) + loopi
                    mlff = mlff + 1
                     !
                    cvir(mlee) = -beta * cocc(mlff)
                    cocc(mlff) = alpha * cocc(mlff)
                  end do
                  mle = mle + iorbs(ii)
                end if
              end if
            end do
          exit
      1000  continue
            nrej_l = nrej_l + 1
              !
              !   THE ARRAY BOUNDS WERE GOING TO BE EXCEEDED.
              !   TO PREVENT THIS, RESET THE LMOS.
              !
            cocc(jlr:jlr+nuj-1) = storej(1:nuj)
            cvir(ilr:ilr+nui-1) = storei(1:nui)
            !
            !  Every iused and latoms entry is -1 and .false. on entry; only those
            !  of the atoms now in LMOs j and i were set, so reset just those
            !  (the LMOs' lists as they stand, before ncf and nce are restored).
            !
            do lf = nncf(j) + 1, nncf(j) + ncf(j)
              iused(icocc(lf)) = -1
              latoms(icocc(lf)) = .false.
            end do
            do le = nnce(i) + 1, nnce(i) + nce(i)
              iused(icvir(le)) = -1
              latoms(icvir(le)) = .false.
            end do
            ncf(j) = ncfj
            nce(i) = ncei
            if (retry) then
                !
                !   HALF THE ROTATION ANGLE.  WILL THIS PREVENT THE
                !   ARRAY BOUND FROM BEING EXCEEDED?
                !
              alpha = 0.5d0 * (alpha+1.d0)
            else
              return
            end if
          end do
        !
        !  RESET COUNTERS WHICH HAVE BEEN SET.
        !
          do le = nnce(i) + 1, nnce(i) + nce(i)
            mie = icvir(le)
            latoms(mie) = .false.
          end do
        !
          do lf = nncf(j) + 1, nncf(j) + ncf(j)
            iused(icocc(lf)) = -1
          end do
  end subroutine rot_pair
  end subroutine diagg2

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

subroutine hcore_for_MOZYME ()
  use molkst_C, only: numat, norbs, id, numcal, numcal_silent, n2elec, moperr, &
     & enuclr, l1u, l2u, l3u, keywrd, efield, mpack, cutofp, line, l_ewald
  use cosmo_C, only : useps,  phinet, qscnet, qdenet
  use linear_cosmo, only : addnucz
  use chanel_C, only: iw
  use funcon_C, only: a0, ev, fpc_9
  use overlaps_C, only : cutof1, cutof2
  use parameters_C, only: tore, dd, natorb
  use ewald_C, only : ew_rsr2
  use common_arrays_C, only: h, coord, nat, w, wj => w, wk, uspd, tvec
  use MOZYME_C, only : semidr, direct, cutofs, parth, &
    iorbs, jopt, mode, numred, refnuc, sp_ptr, sp_j
!$ use omp_lib
  use molkst_C, only: n_omp_blocks
  implicit none
!
  character (len=248) :: tmpkey
  logical :: calci, calcij, calcj, fldon, lmolaris_qmmm, exists
  logical, save :: debug
  integer :: i1, i2, ii, im1, io1, ione, ired, j, j1, jj, jo1, jred, k, &
 & krmax, kro, ks, mm, nj, kr, i, ni, itemp, imol=0, q_at, link_at, mol_at
  double precision :: const, enuc, fldcon, fnuc, half, hterme, xf, yf, zf, xj(3)
  double precision, parameter :: eps = 1.d-10
  double precision, dimension (45) :: e1b, e2a
  double precision, dimension (2025) :: wjd, wkd
  double precision, dimension (9, 9) :: di, dibits
  double precision, allocatable :: vqc(:)
  integer, allocatable :: wnb(:)   ! a row of nijbo, see nijbo_row_in
  double precision, external :: reada
  integer, external :: ijbo
  ! OpenMP work arrays
  type seg_t
    double precision, allocatable :: w(:), wk(:)
  end type seg_t
  type (seg_t), allocatable :: seg(:)
  integer, allocatable :: dpos(:), seglen(:), cmap(:), soff(:)
  double precision, allocatable :: hd(:), hdc(:,:), en_a(:), wl(:), wkl(:)
  double precision :: en_l
  integer :: nt, ith, ndiag, kd, ia, ib, nb, jk, npr
  logical :: lpar
  fldcon = 0.d0
  fnuc = 0.d0
  debug = (Index (keywrd, " HCORE") /= 0)
  lmolaris_qmmm = (index(keywrd,'QMMM') /= 0)
  if (lmolaris_qmmm) then
  !
  !  Read in the energy in kcal/mol that an electron on each atom would have, arising from
  !  the partial charges on all atoms.
  !
    line="mol.in"
    call add_path(line)
    inquire (file=trim(line), exist = exists)
    if (.not. exists) then
        call mopend("A file named '"//trim(line)//"' was expected, but was not found.")
        return
    end if
    open(85, file=line, form='formatted')
    read(85, *, iostat = i)
    if (i /= 0) then
        call mopend("A file named '"//trim(line)//"' exists, but is empty.")
        return
    end if
    read(85, *, iostat = i)q_at, link_at
    if (i /= 0) then
        call mopend("A file named '"//trim(line)//"' exists, but is corrupt.")
        return
    end if
    mol_at = q_at + link_at
    if(mol_at /= numat) then
      write(line,'(a,i5,a,i5,a)') &
        " The number of atoms in 'mol.in':",mol_at," and in the MOPAC data set:",numat," are different."
      call mopend(trim(line))
      write(iw,'(10x,a)')" Correct fault and resubmit."
      return
    end if
    if (allocated(vqc)) deallocate(vqc)
    allocate(vqc(numat))
    do i = 1, numat
      read(85,*)line,line,line,line,vqc(i)
      if (debug) write(iw,'(a, i4, a, f9.3)')"ATOM No.",i," VQC(I)",vqc(i)
    end do
    close(85)
  end if
  call add_more_interactions()
  if (moperr) return
  if (imol /= numcal - numcal_silent) then
    if (index(keywrd, " SILENT") == 0 .and. debug) then  !  solids: summary from print_mozyme_cutoffs
      write (iw, "(A,31X,F12.6,A)") " Overlap Cutoff Distance:", Sqrt(cutofs), " CUTOFS"
      write (iw, "(A,F12.6,A)") &
       & " Cutoff for quadrupolar and higher 2-electron integrals:", Sqrt(cutof2), " CUTOF2"
      write (iw, "(A,26X,F12.6,A)") " Cutoff for dipolar integrals:", Sqrt(cutof1), " CUTOF1"
      if (id /= 0 .and. .not. l_ewald) &
          write (iw, "(A,39X,F12.6,A)") " Madelung cutoff:", cutofp, " CUTOFP"
    end if
    imol = numcal - numcal_silent
    xf = 0.d0
    yf = 0.d0
    zf = 0.d0
    tmpkey = trim(keywrd)
    i = Index (tmpkey, " FIELD(") + Index (tmpkey, " FIELD=(")
    if (i /= 0) then
       !
       !   ERASE ALL TEXT FROM TMPKEY EXCEPT FIELD DATA
       !
      tmpkey (:i) = " "
      itemp = Index (tmpkey, ")")
      tmpkey (itemp:) = " "
       !
       !   READ IN THE EFFECTIVE FIELD IN X,Y,Z COORDINATES
       !
      xf = reada (tmpkey, i)
      i = Index (tmpkey, ",")
      if (i /= 0) then
        tmpkey (i:i) = " "
        yf = reada (tmpkey, i)
        i = Index (tmpkey, ",")
        if (i /= 0) then
          tmpkey (i:i) = " "
          zf = reada (tmpkey, i)
        end if
      end if
      write (iw, "(/10X,'THE ELECTRIC FIELD IS',3F10.5, ' VOLTS/ANGSTROM',&
       &/)") xf, yf, zf
    end if
    !
    !        CONST = Ao/(8h)  (h=Hartree = eV/atomic unit)
    !
    const = a0 / ev
    !
    efield(1) = xf * const
    efield(2) = yf * const
    efield(3) = zf * const
  end if
  ione = 1
  if (id /= 0) ione = 0
  if (mode == -1) then
    h(:mpack) = -h(:mpack)
    enuclr = -enuclr
  else if (mode == 0) then
    enuclr = 0.d0
  else
    h = parth
    enuclr = refnuc
  end if
  krmax = n2elec + 101
  fldon = .false.
  if (Abs (efield(1)) > eps .or. Abs (efield(2)) > eps .or. Abs (efield(3)) > eps) then
    fldcon = eV/a0 ! = 51.42
    fldon = .true.
  end if
 !
  !
  !  OpenMP version, used for ordinary MOZYME (mode 0) when the integrals are
  !  either recomputed in the Fock build (direct) or stored (solids).  Atoms i
  !  are shared out over the threads.  Each atom's two-electron integrals go
  !  into a private buffer and are copied into W afterwards in atom order, so
  !  W is laid out exactly as in the serial loop.  The (i, j) block of H is
  !  written only by atom i; terms added to the diagonal blocks go into a
  !  private copy hd (diagonal blocks only: h(m) -> hd(cmap(m))) and are
  !  summed in thread order.
  !
  lpar = (mode == 0 .and. (direct .or. id /= 0))
  nt = 1
!$ nt = omp_get_max_threads()
  if (.not. lpar) then
  allocate (wnb(numat))
  wnb = -1
  kr = 1
 !
  mm = 0
  ired = 1
  if (mode == 0) then
    !
    !   ZERO OUT THE H MATRIX
    !
    h(1:mpack) = 0.d0
  end if
  do i = 1, numat

    calci = (jopt(ired) == i)
    if (calci .and. ired < numred) then
      ired = ired + 1
    end if
    ni = nat(i)
    if (mode == 0) then
        !
        ! FILL THE DIAGONALS, AND OFF-DIAGONALS ON THE SAME ATOM
        !
      i2 = ijbo (i, i)
      do i1 = 1, iorbs(i)
        do j1 = 1, i1
          i2 = i2 + 1
          h(i2) = 0.d0
          if (fldon) then
            io1 = i1 - 1
            jo1 = j1 - 1
            if ((jo1 == 0) .and. (io1 == 1)) then
              hterme = -a0 * dd(ni) * efield(1) * fldcon
              h(i2) = hterme
            end if
            if ((jo1 == 0) .and. (io1 == 2)) then
              hterme = -a0 * dd(ni) * efield(2) * fldcon
              h(i2) = hterme
            end if
            if ((jo1 == 0) .and. (io1 == 3)) then
              hterme = -a0 * dd(ni) * efield(3) * fldcon
              h(i2) = hterme
            end if
          end if
        end do
        mm = mm + 1
        h(i2) = uspd(mm)
        if (fldon) then
          fnuc = -(efield(1)*coord(1, i) + efield(2)*coord(2, i) + &
               & efield(3)*coord(3, i)) * fldcon
          h(i2) = h(i2) + fnuc
        else
          if(lmolaris_qmmm) h(i2) = h(i2) - vqc(i)/fpc_9
        end if
      end do
    end if
    if (fldon) then
      enuclr = enuclr - fnuc * tore(nat(i))
    end if
    if (lmolaris_qmmm) enuclr = enuclr + vqc(i)/fpc_9*tore(nat(i))
    !
    !   FILL THE ATOM-OTHER ATOM ONE-ELECTRON MATRIX<PSI(LAMBDA)|PSI(SIGMA)>
    !
    jred = 1
    im1 = i - ione
    call nijbo_row_in (i, wnb)   ! wnb(j) = nijbo(i, j), see MOZYME_C
    do j = 1, im1
      half = 1.d0
      if (i == 46 .and. j < 888) then
    enuclr = enuclr
   end if
      if (i == j) half = 0.5d0
      calcj = (jopt(jred) == j)
      if (calcj .and. jred < numred) jred = jred + 1
      calcij = (calci .or. calcj .or. mode == 0)
      nj = nat(j)
      if (id == 0) then
        !
        !   Molecular system
        !
        if (wnb(j) >= 0) then
          if (calcij) then
            call h1elec (ni, nj, coord(1, i), coord(1, j), di)
            ii = wnb(j)
            if (i == j) then
              do i1 = 1, iorbs(i)
                do j1 = 1, i1
                  ii = ii + 1
                  h(ii) = h(ii) + di(i1, j1)
                end do
              end do
            else
              do i1 = 1, iorbs(i)
                do j1 = 1, iorbs(j)
                  ii = ii + 1
                  h(ii) = h(ii) + di(i1, j1)
                end do
              end do
            end if
            !
            ! CALCULATE THE TWO-ELECTRON INTEGRALS, W; THE ELECTRON
            ! NUCLEAR TERMS E1B AND E2A; AND THE NUCLEAR-NUCLEAR TERM ENUC.
            !
            call rotate (ni, nj, coord(1, i), coord(1, j), w(kr), i1, e1b, e2a, enuc)
            enuclr = enuclr + enuc
           !
          else if ( .not. direct) then
            kr = kr + (natorb(ni)*(natorb(ni)+1))/2 * (natorb(nj)*(natorb(nj)+1))/2
          end if
        else if (wnb(j) ==-2) then
          if (calcij) then
            call outer2 (ni, nj, coord(1, i), coord(1, j), w(kr), kr, e1b, e2a, enuc, id, semidr)
            enuclr = enuclr + enuc
          else if ( .not. semidr) then
            if (natorb(ni)*natorb(nj) > 0) then
              if (natorb(ni) > 1) then
                if (natorb(nj) > 1) then
                  kr = kr + 7
                else
                  kr = kr + 4
                end if
              else if (natorb(nj) > 1) then
                kr = kr + 4
              else
                kr = kr + 1
              end if
            end if
          end if
        else if (calcij) then
          call outer1 (ni, nj, coord(1, i), coord(1, j), w(kr), kr, e1b, e2a, enuc, 0, semidr)
          enuclr = enuclr + enuc
        else if ( .not. semidr) then
          if (natorb(ni)*natorb(nj) > 0) kr = kr + 1
        end if
        if (calcij) then
          !
          !   ADD ON THE ELECTRON-NUCLEAR ATTRACTION TERM FOR ATOM I.
          !
          ii = ijbo (i, i)
          j1 = (iorbs(i)*(iorbs(i)+1)) / 2
          do i1 = 1, j1
            ii = ii + 1
            h(ii) = h(ii) + e1b(i1) * half
          end do
          !
          !   ADD ON THE ELECTRON-NUCLEAR ATTRACTION TERM FOR ATOM J.
          !
          ii = ijbo (j, j)
          j1 = (iorbs(j)*(iorbs(j)+1)) / 2
          do i1 = 1, j1
            ii = ii + 1
            h(ii) = h(ii) + e2a(i1) * half
          end do
        end if
        if (kr > krmax-100 .and. i /= numat) then
          write (iw,*) kr, krmax
          write (iw, "(' Running out of storage for W in HCORE ')")
          write (iw,*) " NUMBER OF ATOMS CALCULATED FOR 'W':", i
          write (iw,*) " NUMBER OF ATOMS IN SYSTEM:", numat
          call mopend ("Running out of storage for W in HCORE")
          return
        end if
      else
        !
        !   Solid-state system
        !
        if (wnb(j) >= 0) then
          if (calcij) then
            di = 0.D0
            do ii = -l1u, l1u
              do jj = -l2u, l2u
                do k = -l3u, l3u
                  xj = coord(:,j) + tvec(:,1)*ii + tvec(:,2)*jj + tvec(:,3)*k
                  if (l_ewald) then
                    if ((xj(1) - coord(1,i))**2 + (xj(2) - coord(2,i))**2 + &
                      (xj(3) - coord(3,i))**2 > ew_rsr2) cycle
                  end if
                  call h1elec (ni, nj, coord(1,i), xj, dibits)
                  di = di + dibits
                end do
              end do
            end do
            ii = wnb(j)
            if (i == j) then
              do i1 = 1, iorbs(i)
                do j1 = 1, i1
                  ii = ii + 1
                  h(ii) = h(ii) + di(i1, j1)
                end do
              end do
            else
              do i1 = 1, iorbs(i)
                do j1 = 1, iorbs(j)
                  ii = ii + 1
                  h(ii) = h(ii) + di(i1, j1)
                end do
              end do
            end if
            !
            ! CALCULATE THE TWO-ELECTRON INTEGRALS, W;
            ! THE ELECTRON NUCLEAR TERMS E1B AND E2A;
            ! AND THE NUCLEAR-NUCLEAR TERM ENUC.
            !
            kro = kr
            if (l_ewald) then
              call solrot_ewald (ni, nj, coord(1,i), coord(1,j), wjd, wkd, kr, e1b, e2a, enuc)
            else
              call solrot (ni, nj, coord(1,i), coord(1,j), wjd, wkd, kr, e1b, e2a, enuc)
            end if
            w(kro:kr - 1) = wjd(:kr-kro)
            wk(kro:kr - 1) = wkd(:kr-kro)
            enuclr = enuclr + enuc
          else if (natorb(ni) == 1) then
            if (natorb(nj) == 1) then
              kr = kr + 1
            else
              kr = kr + 10
            end if
          else if (natorb(nj) == 1) then
            kr = kr + 10
          else
            kr = kr + 100
          end if
        else if (l_ewald) then
          !
          !  Beyond CUTOF2 the integrals are exact point charges (PM6, PM6-ORG, PM7),
          !  so the short-range part is zero; the Ewald sum has the rest.
          !
          e1b = 0.d0
          e2a = 0.d0
        else if (wnb(j) ==-2) then
          if (calcij) then
            ks = kr
            call outer2 (ni, nj, coord(1, i), coord(1, j), wj(kr), kr, &
                 & e1b, e2a, enuc, id, semidr)
            do k = ks, kr - 1
              wk(k) = 0.d0
            end do
            enuclr = enuclr + enuc
          else if (natorb(ni)*natorb(nj) > 0) then
            if (natorb(ni) > 1) then
              if (natorb(nj) > 1) then
                kr = kr + 7
              else
                kr = kr + 4
              end if
            else if (natorb(nj) > 1) then
              kr = kr + 4
            else
              kr = kr + 1
            end if
          end if
        else if (calcij) then
          wk(kr) = 0.d0
          call outer1 (ni, nj, coord(1, i), coord(1, j), wj(kr), kr, &
               & e1b, e2a, enuc, id, semidr)
          enuclr = enuclr + enuc
        else if (natorb(ni)*natorb(nj) > 0) then
          kr = kr + 1
        end if
        if (calcij) then
           !
           !   ADD ON THE ELECTRON-NUCLEAR ATTRACTION TERM FOR ATOM I.
           !
          ii = ijbo (i, i)
          j1 = (iorbs(i)*(iorbs(i)+1)) / 2
          do i1 = 1, j1
            ii = ii + 1
            h(ii) = h(ii) + e1b(i1) * half
          end do
           !
           !   ADD ON THE ELECTRON-NUCLEAR ATTRACTION TERM FOR ATOM J.
           !
          ii = ijbo (j, j)
          j1 = (iorbs(j)*(iorbs(j)+1)) / 2
          do i1 = 1, j1
            ii = ii + 1
            h(ii) = h(ii) + e2a(i1) * half
          end do
        end if
        if (kr > krmax-100 .and. i /= numat) then
          write (iw,*) kr, krmax
          write (iw, "(' Running out of storage for W in HCORE ')")
          write (iw,*) " NUMBER OF ATOMS CALCULATED FOR 'W':", i
          write (iw,*) " NUMBER OF ATOMS IN SYSTEM:", numat
          call mopend ("Running out of storage for W in HCORE")
        end if
      end if
    end do
    call nijbo_row_out (i, wnb)
    ii = iorbs(i)
    ii = (ii*(ii+1)) / 2
    if (id /= 0) then
      do i1 = kr, kr + ii * ii - 1
        wk(i1) = 0.d0
      end do
    end if
    if (ii /= 0) then
      call wstore (w(kr), kr, ni, ii)
    end if
  end do
  else
  mm = 0
  ired = 1
  h(1:mpack) = 0.d0
  do i = 1, numat

    calci = (jopt(ired) == i)
    if (calci .and. ired < numred) then
      ired = ired + 1
    end if
    ni = nat(i)
    if (mode == 0) then
        !
        ! FILL THE DIAGONALS, AND OFF-DIAGONALS ON THE SAME ATOM
        !
      i2 = ijbo (i, i)
      do i1 = 1, iorbs(i)
        do j1 = 1, i1
          i2 = i2 + 1
          h(i2) = 0.d0
          if (fldon) then
            io1 = i1 - 1
            jo1 = j1 - 1
            if ((jo1 == 0) .and. (io1 == 1)) then
              hterme = -a0 * dd(ni) * efield(1) * fldcon
              h(i2) = hterme
            end if
            if ((jo1 == 0) .and. (io1 == 2)) then
              hterme = -a0 * dd(ni) * efield(2) * fldcon
              h(i2) = hterme
            end if
            if ((jo1 == 0) .and. (io1 == 3)) then
              hterme = -a0 * dd(ni) * efield(3) * fldcon
              h(i2) = hterme
            end if
          end if
        end do
        mm = mm + 1
        h(i2) = uspd(mm)
        if (fldon) then
          fnuc = -(efield(1)*coord(1, i) + efield(2)*coord(2, i) + &
               & efield(3)*coord(3, i)) * fldcon
          h(i2) = h(i2) + fnuc
        else
          if(lmolaris_qmmm) h(i2) = h(i2) - vqc(i)/fpc_9
        end if
      end do
    end if
    if (fldon) then
      enuclr = enuclr - fnuc * tore(nat(i))
    end if
    if (lmolaris_qmmm) enuclr = enuclr + vqc(i)/fpc_9*tore(nat(i))
    !
    !   FILL THE ATOM-OTHER ATOM ONE-ELECTRON MATRIX<PSI(LAMBDA)|PSI(SIGMA)>
    !
  end do
  ndiag = 0
  do ia = 1, numat
    ndiag = ndiag + (iorbs(ia)*(iorbs(ia)+1))/2
  end do
  nb = Min(n_omp_blocks, Max(numat, 1))
  allocate (dpos(Max(ndiag,1)), seg(numat), seglen(numat), hdc(Max(ndiag,1), nb), en_a(numat), cmap(mpack))
  kd = 0
  do ia = 1, numat
    i2 = ijbo (ia, ia)
    do j1 = 1, (iorbs(ia)*(iorbs(ia)+1))/2
      kd = kd + 1
      dpos(kd) = i2 + j1
      cmap(i2 + j1) = kd
    end do
  end do
!$omp parallel default(shared) &
!$omp   private(calcij, calcj, i1, i2, ii, im1, io1, j, j1, jj, jo1, jred) &
!$omp   private(k, kro, ks, nj, kr, i, ni, enuc, half, xj, e1b, e2a) &
!$omp   private(wjd, wkd, di, dibits, hd, wl, wkl, en_l, ith, kd, ia, wnb) &
!$omp   private(jk, npr) firstprivate(calci)
  allocate (hd(Max(ndiag,1)), wl(8192), wkl(8192), wnb(numat))
  wnb = -1
  !  Fixed blocks of atoms (atom i to block mod(i-1, nb)+1), each done by one thread in atom
  !  order into its own hd, added in block order: H does not depend on the number of threads.
!$omp do schedule(dynamic, 1)
  do ib = 1, nb
    hd = 0.d0
  do i = ib, numat, nb
    ni = nat(i)
    kr = 1
    en_l = 0.d0
    jred = 1
    im1 = i - ione
    call nijbo_row_in (i, wnb)   ! wnb(j) = nijbo(i, j), see MOZYME_C
    !  With EWALD, pairs that are not listed in row i of the sparse nijbo add nothing here
    !  (the Ewald sum has them), so only the listed ones are visited, in the same order.
    npr = im1
    if (l_ewald) npr = count (sp_j(sp_ptr(i):sp_ptr(i+1) - 1) <= im1)
    do jk = 1, npr
      j = jk
      if (l_ewald) j = sp_j(sp_ptr(i) + jk - 1)
      call grow_w (wl, wkl, kr + 2100)
      half = 1.d0
      if (i == j) half = 0.5d0
      calcj = (jopt(jred) == j)
      if (calcj .and. jred < numred) jred = jred + 1
      calcij = (calci .or. calcj .or. mode == 0)
      nj = nat(j)
      if (id == 0) then
        !
        !   Molecular system
        !
        if (wnb(j) >= 0) then
          if (calcij) then
            call h1elec (ni, nj, coord(1, i), coord(1, j), di)
            ii = wnb(j)
            if (i == j) then
              do i1 = 1, iorbs(i)
                do j1 = 1, i1
                  ii = ii + 1
                  hd(cmap(ii)) = hd(cmap(ii)) + di(i1, j1)
                end do
              end do
            else
              do i1 = 1, iorbs(i)
                do j1 = 1, iorbs(j)
                  ii = ii + 1
                  h(ii) = h(ii) + di(i1, j1)
                end do
              end do
            end if
            !
            ! CALCULATE THE TWO-ELECTRON INTEGRALS, W; THE ELECTRON
            ! NUCLEAR TERMS E1B AND E2A; AND THE NUCLEAR-NUCLEAR TERM ENUC.
            !
            call rotate (ni, nj, coord(1, i), coord(1, j), wl(kr), i1, e1b, e2a, enuc)
            en_l = en_l + enuc
           !
          else if ( .not. direct) then
            kr = kr + (natorb(ni)*(natorb(ni)+1))/2 * (natorb(nj)*(natorb(nj)+1))/2
          end if
        else if (wnb(j) ==-2) then
          if (calcij) then
            call outer2 (ni, nj, coord(1, i), coord(1, j), wl(kr), kr, e1b, e2a, enuc, id, semidr)
            en_l = en_l + enuc
          else if ( .not. semidr) then
            if (natorb(ni)*natorb(nj) > 0) then
              if (natorb(ni) > 1) then
                if (natorb(nj) > 1) then
                  kr = kr + 7
                else
                  kr = kr + 4
                end if
              else if (natorb(nj) > 1) then
                kr = kr + 4
              else
                kr = kr + 1
              end if
            end if
          end if
        else if (calcij) then
          call outer1 (ni, nj, coord(1, i), coord(1, j), wl(kr), kr, e1b, e2a, enuc, 0, semidr)
          en_l = en_l + enuc
        else if ( .not. semidr) then
          if (natorb(ni)*natorb(nj) > 0) kr = kr + 1
        end if
        if (calcij) then
          !
          !   ADD ON THE ELECTRON-NUCLEAR ATTRACTION TERM FOR ATOM I.
          !
          ii = ijbo (i, i)
          j1 = (iorbs(i)*(iorbs(i)+1)) / 2
          do i1 = 1, j1
            ii = ii + 1
            hd(cmap(ii)) = hd(cmap(ii)) + e1b(i1) * half
          end do
          !
          !   ADD ON THE ELECTRON-NUCLEAR ATTRACTION TERM FOR ATOM J.
          !
          ii = ijbo (j, j)
          j1 = (iorbs(j)*(iorbs(j)+1)) / 2
          do i1 = 1, j1
            ii = ii + 1
            hd(cmap(ii)) = hd(cmap(ii)) + e2a(i1) * half
          end do
        end if
      else
        !
        !   Solid-state system
        !
        if (wnb(j) >= 0) then
          if (calcij) then
            di = 0.D0
            do ii = -l1u, l1u
              do jj = -l2u, l2u
                do k = -l3u, l3u
                  xj = coord(:,j) + tvec(:,1)*ii + tvec(:,2)*jj + tvec(:,3)*k
                  if (l_ewald) then
                    if ((xj(1) - coord(1,i))**2 + (xj(2) - coord(2,i))**2 + &
                      (xj(3) - coord(3,i))**2 > ew_rsr2) cycle
                  end if
                  call h1elec (ni, nj, coord(1,i), xj, dibits)
                  di = di + dibits
                end do
              end do
            end do
            ii = wnb(j)
            if (i == j) then
              do i1 = 1, iorbs(i)
                do j1 = 1, i1
                  ii = ii + 1
                  hd(cmap(ii)) = hd(cmap(ii)) + di(i1, j1)
                end do
              end do
            else
              do i1 = 1, iorbs(i)
                do j1 = 1, iorbs(j)
                  ii = ii + 1
                  h(ii) = h(ii) + di(i1, j1)
                end do
              end do
            end if
            !
            ! CALCULATE THE TWO-ELECTRON INTEGRALS, W;
            ! THE ELECTRON NUCLEAR TERMS E1B AND E2A;
            ! AND THE NUCLEAR-NUCLEAR TERM ENUC.
            !
            kro = kr
            if (l_ewald) then
              call solrot_ewald (ni, nj, coord(1,i), coord(1,j), wjd, wkd, kr, e1b, e2a, enuc)
            else
              call solrot (ni, nj, coord(1,i), coord(1,j), wjd, wkd, kr, e1b, e2a, enuc)
            end if
            wl(kro:kr - 1) = wjd(:kr-kro)
            wkl(kro:kr - 1) = wkd(:kr-kro)
            en_l = en_l + enuc
          else if (natorb(ni) == 1) then
            if (natorb(nj) == 1) then
              kr = kr + 1
            else
              kr = kr + 10
            end if
          else if (natorb(nj) == 1) then
            kr = kr + 10
          else
            kr = kr + 100
          end if
        else if (l_ewald) then
          !
          !  Beyond CUTOF2 the integrals are exact point charges (PM6, PM6-ORG, PM7),
          !  so the short-range part is zero; the Ewald sum has the rest.
          !
          e1b = 0.d0
          e2a = 0.d0
        else if (wnb(j) ==-2) then
          if (calcij) then
            ks = kr
            call outer2 (ni, nj, coord(1, i), coord(1, j), wl(kr), kr, &
                 & e1b, e2a, enuc, id, semidr)
            do k = ks, kr - 1
              wkl(k) = 0.d0
            end do
            en_l = en_l + enuc
          else if (natorb(ni)*natorb(nj) > 0) then
            if (natorb(ni) > 1) then
              if (natorb(nj) > 1) then
                kr = kr + 7
              else
                kr = kr + 4
              end if
            else if (natorb(nj) > 1) then
              kr = kr + 4
            else
              kr = kr + 1
            end if
          end if
        else if (calcij) then
          wkl(kr) = 0.d0
          call outer1 (ni, nj, coord(1, i), coord(1, j), wl(kr), kr, &
               & e1b, e2a, enuc, id, semidr)
          en_l = en_l + enuc
        else if (natorb(ni)*natorb(nj) > 0) then
          kr = kr + 1
        end if
        if (calcij) then
           !
           !   ADD ON THE ELECTRON-NUCLEAR ATTRACTION TERM FOR ATOM I.
           !
          ii = ijbo (i, i)
          j1 = (iorbs(i)*(iorbs(i)+1)) / 2
          do i1 = 1, j1
            ii = ii + 1
            hd(cmap(ii)) = hd(cmap(ii)) + e1b(i1) * half
          end do
           !
           !   ADD ON THE ELECTRON-NUCLEAR ATTRACTION TERM FOR ATOM J.
           !
          ii = ijbo (j, j)
          j1 = (iorbs(j)*(iorbs(j)+1)) / 2
          do i1 = 1, j1
            ii = ii + 1
            hd(cmap(ii)) = hd(cmap(ii)) + e2a(i1) * half
          end do
        end if
      end if
    end do
    call nijbo_row_out (i, wnb)
    call grow_w (wl, wkl, kr + 2100)
    ii = iorbs(i)
    ii = (ii*(ii+1)) / 2
    if (id /= 0) then
      do i1 = kr, kr + ii * ii - 1
        wkl(i1) = 0.d0
      end do
    end if
    if (ii /= 0) then
      call wstore (wl(kr), kr, ni, ii)
    end if
    seglen(i) = kr - 1
    en_a(i) = en_l
    allocate (seg(i)%w(kr - 1))
    seg(i)%w(:) = wl(1:kr - 1)
    if (id /= 0) then
      allocate (seg(i)%wk(kr - 1))
      seg(i)%wk(:) = wkl(1:kr - 1)
    end if
  end do
    hdc(1:ndiag, ib) = hd(1:ndiag)
  end do
!$omp end do
  deallocate (hd, wl, wkl, wnb)
!$omp do schedule(static)
  do kd = 1, ndiag
    do ia = 1, nb
      h(dpos(kd)) = h(dpos(kd)) + hdc(kd, ia)
    end do
  end do
!$omp end do
!$omp end parallel
  do ia = 1, numat       ! per-atom sums, added in atom order: independent of the number of threads
    enuclr = enuclr + en_a(ia)
  end do
  !
  !  Lay the integrals out in W in atom order (same check on storage as the serial loop)
  !
  kr = 1
  do i = 1, numat
    if (kr > krmax-100 .and. i /= numat) then
      write (iw,*) kr, krmax
      write (iw, "(' Running out of storage for W in HCORE ')")
      write (iw,*) " NUMBER OF ATOMS CALCULATED FOR 'W':", i
      write (iw,*) " NUMBER OF ATOMS IN SYSTEM:", numat
      call mopend ("Running out of storage for W in HCORE")
      return
    end if
    kr = kr + seglen(i)
  end do
  allocate (soff(numat))
  kr = 1
  do i = 1, numat
    soff(i) = kr
    kr = kr + seglen(i)
  end do
!$omp parallel do schedule(dynamic, 4) private(i)
  do i = 1, numat
    if (seglen(i) > 0) then
      w(soff(i):soff(i) + seglen(i) - 1) = seg(i)%w(:)
      if (id /= 0) wk(soff(i):soff(i) + seglen(i) - 1) = seg(i)%wk(:)
      deallocate (seg(i)%w)
      if (allocated(seg(i)%wk)) deallocate (seg(i)%wk)
    end if
  end do
!$omp end parallel do
  deallocate (dpos, seg, seglen, hdc, en_a, cmap, soff)
  end if
 !
 !
  if (l_ewald) call ewald_hcore_MOZYME()
  if (mode == -1) then
    parth(:mpack) = -h(:mpack)
    refnuc = -enuclr
  end if
  if (useps) then
    ! In the following routine the dielectric correction to the core-core-
    ! interaction is added to ENUCLR (just set arrays to zero)

    call addnucz (phinet, qscnet, qdenet)

  end if
  kr = kr - 1
 !
 !
  if (debug) then
    write (iw, "(//10X,'ONE-ELECTRON MATRIX FROM HCORE')")
    if (mode ==-1) then
      write (iw, "(10X,A)") " AFTER REMOVAL OF TERMS FOR MOVING ATOMS"
    end if
    if (mode == 1) then
      write (iw, "(10X,A)") " AFTER ADDITION OF TERMS FOR MOVING ATOMS"
    end if
    call vecprt_for_MOZYME (h, norbs)
    if (kr > 2000) then
      write (iw,*) " THE TWO-ELECTRON MATRIX IS TOO LARGE TO PRINT"
    end if
    j = Min (kr, 2000)
    if (id == 0) then
      write (iw, "(//10X,'TWO-ELECTRON MATRIX IN HCORE'/)")
10000   format (10 f8.4)
      write (iw, 10000) (w(i), i=1, j)
    else
      write (iw, "(//10X,'TWO-ELECTRON J MATRIX IN HCORE'/)")
      write (iw, 10000) (wj(i), i=1, j)
      write (iw, "(//10X,'TWO-ELECTRON K MATRIX IN HCORE'/)")
      write (iw, 10000) (wk(i), i=1, j)
    end if
  end if
contains
  subroutine grow_w (a, b, n)
    ! make sure the private integral buffers hold at least n elements
    double precision, allocatable, intent (inout) :: a(:), b(:)
    integer, intent (in) :: n
    double precision, allocatable :: t(:)
    integer :: m
    if (size(a) >= n) return
    m = Max (n, 2*size(a))
    allocate (t(m))
    t(1:size(a)) = a
    call move_alloc (t, a)
    allocate (t(m))
    t(1:size(b)) = b
    call move_alloc (t, b)
  end subroutine grow_w
end subroutine hcore_for_MOZYME

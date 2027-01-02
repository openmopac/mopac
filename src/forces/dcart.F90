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

      module dcart_acc_C
!
!  Per-block accumulation of dcart's gradient terms.  A block's terms go into
!  a hash table of the entries (atom, image) it has touched; each new entry
!  starts from zero, as the dense per-block copy did.  Once a block holds more
!  than a third of the entries the table is turned into a dense array.  With
!  EWALD a block touches only the images near the central cell, so this saves
!  most of the nb dense copies of numat*l123 entries (one per fixed block).
!
      implicit none
      type gacc_t
        integer :: n = 0, cap = 0, nmax = 0, ntot = 0
        integer, allocatable :: key(:)
        double precision, allocatable :: val(:,:), dense(:,:)
      end type gacc_t
      contains
      subroutine gacc_init(a, ntot)
        type(gacc_t), intent(inout) :: a
        integer, intent(in) :: ntot
        a%ntot = ntot
        a%nmax = ntot/3
        a%n = 0
        a%cap = 4096
        allocate (a%key(a%cap), a%val(3, a%cap))
        a%key = 0
        if (a%nmax < 64) call gacc_to_dense(a)
      end subroutine gacc_init
      subroutine gacc_add(a, e, k, d)
        type(gacc_t), intent(inout) :: a
        integer, intent(in) :: e, k
        double precision, intent(in) :: d
        integer :: s
        if (allocated(a%dense)) then
          a%dense(k, e) = a%dense(k, e) + d
          return
        end if
        s = gacc_slot(a, e)
        a%val(k, s) = a%val(k, s) + d
        if (a%n > a%nmax) call gacc_to_dense(a)
      end subroutine gacc_add
      integer function gacc_slot(a, e) result(s)
        type(gacc_t), intent(inout) :: a
        integer, intent(in) :: e
        integer, allocatable :: key(:)
        double precision, allocatable :: val(:,:)
        integer :: i, t
        do
          s = gacc_hash(e, a%cap)
          do
            if (a%key(s) == e) return
            if (a%key(s) == 0) exit
            s = s + 1
            if (s > a%cap) s = 1
          end do
          if (2*(a%n + 1) <= a%cap) then
            a%key(s) = e
            a%val(:, s) = 0.d0
            a%n = a%n + 1
            return
          end if
!  Table half full: double it and insert the entries again
          call move_alloc(a%key, key)
          call move_alloc(a%val, val)
          a%cap = 2*a%cap
          allocate (a%key(a%cap), a%val(3, a%cap))
          a%key = 0
          do i = 1, size(key)
            if (key(i) == 0) cycle
            t = gacc_hash(key(i), a%cap)
            do while (a%key(t) /= 0)
              t = t + 1
              if (t > a%cap) t = 1
            end do
            a%key(t) = key(i)
            a%val(:, t) = val(:, i)
          end do
          deallocate (key, val)
        end do
      end function gacc_slot
      integer function gacc_hash(e, cap)
        integer, intent(in) :: e, cap
        gacc_hash = int(iand(ishft(int(e, 8)*2654435761_8, -12), int(cap - 1, 8))) + 1
      end function gacc_hash
      subroutine gacc_to_dense(a)
        type(gacc_t), intent(inout) :: a
        integer :: i
        allocate (a%dense(3, a%ntot))
        a%dense = 0.d0
        do i = 1, a%cap
          if (a%key(i) /= 0) a%dense(:, a%key(i)) = a%val(:, i)
        end do
        deallocate (a%key, a%val)
        a%cap = 0
      end subroutine gacc_to_dense
      end module dcart_acc_C

      subroutine dcart(coord, dxyz)
!-----------------------------------------------
!   M o d u l e s
!-----------------------------------------------
!
      use common_arrays_C, only : nfirst, nlast, nat, p, pa, pb, tvec, &
      nbonds, ibonds, geoa, geo
!
      USE molkst_C, only : numat, numcal, keywrd, id, l1u, l2u, l3u, l123, use_ref_geo, &
      cutofp, method_pm6, method_PM7, mozyme, density, N_3_present, Si_O_H_present, l_ewald
!
      use MOZYME_C, only : iorbs, part_dxyz, mode, jopt
      use dcart_acc_C, only : gacc_t, gacc_init, gacc_add
!
      use parameters_C, only : tore
!
      USE molmec_C, only : nnhco
!
      USE funcon_C, only : fpc_9, a0, ev
!
      USE chanel_C, only : iw
!
      USE elemts_C, only : elemnt
!
      USE cosmo_C, only : useps
!
      use ewald_C, only : ew_rsr2, ewald_energy_gradient
!
!***********************************************************************
!-----------------------------------------------
!   I n t e r f a c e   B l o c k s
!-----------------------------------------------
!$    use omp_lib
      use molkst_C, only: n_omp_blocks
      use kpoints_C, only : l_kpts, kpoints_weights, kpoints_pair_density
      implicit none
!-----------------------------------------------
!   G l o b a l   P a r a m e t e r s
!-----------------------------------------------
!-----------------------------------------------
!   D u m m y   A r g u m e n t s
!-----------------------------------------------
      double precision  :: coord(3,numat)
      double precision  :: dxyz(3,numat*l123)
!-----------------------------------------------
!   L o c a l   P a r a m e t e r s
!-----------------------------------------------
!-----------------------------------------------
!   L o c a l   V a r i a b l e s
!-----------------------------------------------
      integer :: icalcn, icuc, numtot, i, j, ii, iii, im1, if, il, jj, &
        jjj, jf, jl, kkkk, kmin, ik, jk, kl, l, ij, k, loop, i2, j2, Si, O, H
      double precision, dimension(3,numat) :: work2
      double precision, dimension(171) :: pdi, padi, pbdi
      double precision, dimension(3,2) :: cdi
      double precision, dimension(numat) :: q
      integer :: ndi(2), ione
      double precision :: chnge, chnge2, const, aa, ee, deriv, del, &
        sum, sumx, sumy, sumz, half, rij, rmin, wex, der, dstat(3) = 0.d0, qq, e_ewald, &
        dedh(3,3)
      double precision, allocatable :: g_ewald(:,:)
      double precision, external :: derp, Si_O_H_bond_correction
      logical :: debug, force, large, refeps, point
      ! OpenMP work arrays
      logical, allocatable :: act(:)
      type(gacc_t), allocatable :: gb(:)
      integer :: nt, ith, it, ib, nb
      double precision, allocatable :: wexk(:)   ! KPOINTS: exchange weight of each image
      integer, allocatable :: kcl(:)             ! KPOINTS: class of each image
      integer, allocatable :: wnb(:)   ! a row of nijbo, see nijbo_row_in
      integer, external :: ijbo
      save debug, force, large, chnge, chnge2, icalcn, ione, const
!***********************************************************************
!
!    DCART CALCULATES THE DERIVATIVES OF THE ENERGY WITH RESPECT TO THE
!          CARTESIAN COORDINATES. THIS IS DONE BY FINITE DIFFERENCES.
!
!    THE MAIN ARRAYS IN DCART ARE:
!        DXYZ   ON EXIT CONTAINS THE CARTESIAN DERIVATIVES.
!
!***********************************************************************
      data icalcn/ 0/
      data chnge/ 1.D-4/
      chnge2 = chnge*0.5D0
      aa = 0.d0
!
! CHNGE IS A MACHINE-PRECISION DEPENDENT CONSTANT
! CHNGE2=CHNGE/2
!
      if (icalcn /= numcal) then
        icalcn = numcal
        const = fpc_9
        if (id == 0) then
          ione = 1
        else
          ione = 0
        end if
        large = index(keywrd,'LARGE') /= 0
        debug = index(keywrd,'DERIV') + index(keywrd,'DCART') /= 0
        force = index(keywrd,'PRECISE') + index(keywrd,'FORCE') /= 0
      end if
      icuc = (l123 + 1)/2
      numtot = numat*l123
      refeps = useps
      useps = .false.
      if (mozyme) then
   !
   !   MODE = 1:   ADD NEW DERIVATIVES ON TO OLD DERIVATIVES
   !          0:   CALCULATE ALL THE DERIVATIVES 'DE NOVO'
   !         -1:   CALCULATE 'OLD' DERIVATIVES, GIVEN ALL THE DERIVATIVES
        if (mode == 0) then
          dxyz(1:3, 1:numtot) = 0.d0
        else if (mode == 1) then
          dxyz(1:3, 1:numtot) = part_dxyz(1:3, 1:numtot)
        else if (mode ==-1) then
          dxyz(1:3, 1:numtot) = -dxyz(1:3, 1:numtot)
        end if
        call chrge_for_MOZYME(p, q)
      else
        dxyz(:,:numtot) = 0.D0
        call chrge(p, q)
        mode = 0
      end if
      q(:numat) = tore(nat(:numat)) - q(:numat)
!
!  OpenMP: the atom pairs (ii, jj <= ii) are shared out by ii, in n_omp_blocks
!  fixed blocks (atom ii to block mod(ii-1, nb)+1).  Each block is done by one
!  thread, in atom order.  Block 1 adds its terms into dxyz itself; each other
!  block adds its terms into its own accumulator gb(block) (dcart_acc_C), which
!  holds only the entries the block touches.  These are added to dxyz in block
!  order at the end, so that the result is the same, bit for bit, for any number
!  of threads.  Atoms skipped by MOZYME (jopt) are found first.
!
      allocate (act(numat))
      i2 = 1
      do ii = 1, numat
        act(ii) = .true.
        if (mozyme) then
          if (mode == 0 .or. jopt(i2) == ii) then
            i2 = i2 + 1
          else
            act(ii) = .false.
          end if
        end if
      end do
      if (id /= 0) der = derp (cutofp)   ! sets derp's saved constants before the threads start
      nb = Min(n_omp_blocks, Max(numat, 1))
      allocate (gb(nb))
!$omp parallel default(shared) &
!$omp   private(i, j, ii, iii, im1, if, il, jj, jjj, jf, jl, kkkk) &
!$omp   private(ik, jk, kl, l, ij, k, j2, pdi, padi, pbdi, cdi, ndi) &
!$omp   private(aa, ee, deriv, half, rij, der, dstat, point, ith, it, qq, kmin, rmin, wex, wexk, kcl, wnb)
      if (mozyme) then
        allocate (wnb(numat))
        wnb = -1
      end if
      if (l_kpts) allocate (wexk(l123), kcl(l123))
      aa = 0.d0
!$omp do schedule(dynamic, 1)
      do ib = 1, nb
      ith = ib     ! gadd: block 1 adds into dxyz itself, block ib > 1 into gb(ib)
      if (ib > 1) call gacc_init(gb(ib), numtot)
      do ii = ib, numat, nb
        if (.not. act(ii)) cycle
        iii = l123*(ii - 1)
        im1 = ii - ione
        if = nfirst(ii)
        il = nlast(ii)
        ndi(2) = nat(ii)
        cdi(:,2) = coord(:,ii)
        j2 = 1
        if (mozyme) call nijbo_row_in (ii, wnb)   ! wnb(jj) = nijbo(ii, jj), see MOZYME_C
        do jj = 1, im1
          if (mozyme) then
            if (mode == 0 .or. jopt(j2) == jj) then
              j2 = j2 + 1
            else
              cycle
            end if
          end if
          if (ii == jj) then
            half = 0.5d0
          else
            half = 1.d0
          end if
          jjj = l123*(jj - 1)
!  FORM DIATOMIC MATRICES
          jf = nfirst(jj)
          jl = nlast(jj)
!   GET FIRST ATOM
          ndi(1) = nat(jj)
          if (mozyme) then
            if (wnb(jj) >= 0) then
                  ! GET FIRST ATOM
              k = ijbo (jj, jj)
              ij = 0
              do i = 1, iorbs(jj)
                do j = 1, i
                  ij = ij + 1
                  k = k + 1
                  padi(ij) = p(k) * 0.5d0
                  pdi(ij) = p(k)
                end do
              end do
                  ! GET SECOND ATOM FIRST ATOM INTERSECTION
              if (ii == jj) then
                 ij = iorbs(jj)
                 do i = 1, iorbs(ii)
                  ij = ij + 1
                  l = (ij*(ij-1)) / 2
                  do j = 1, iorbs(jj)
                    l = l + 1
                    padi(l) = 0.d0
                    pdi(l) = 0.d0
                  end do
                end do
              else
                ij = iorbs(jj)
                k = wnb(jj)
                do i = 1, iorbs(ii)
                  ij = ij + 1
                  l = (ij*(ij-1)) / 2
                  do j = 1, iorbs(jj)
                    l = l + 1
                    k = k + 1
                    padi(l) = p(k) * 0.5d0
                    pdi(l) = p(k)
                  end do
                end do
              end if
                  ! GET SECOND ATOM
              k = ijbo (ii, ii)
              ij = iorbs(jj)
              do i = 1, iorbs(ii)
                ij = ij + 1
                l = (ij*(ij-1)) / 2 + iorbs(jj)
                do j = 1, i
                  k = k + 1
                  l = l + 1
                  padi(l) = p(k) * 0.5d0
                  pdi(l) = p(k)
                end do
              end do
              pbdi = padi
              point = .false.
            else
              point = .true.
            end if
          else
          point = .false.
          ij = 0
            do i = jf, jl
              k = (i*(i - 1))/2 + jf - 1
              if (i - jf + 1 > 0) then
                padi(ij+1:i-jf+1+ij) = pa(k+1:i-jf+1+k)
                pbdi(ij+1:i-jf+1+ij) = pb(k+1:i-jf+1+k)
                pdi(ij+1:i-jf+1+ij) = p(k+1:i-jf+1+k)
                ij = i - jf + 1 + ij
              end if
            end do
! GET SECOND ATOM FIRST ATOM INTERSECTION
            do i = if, il
              l = (i*(i - 1))/2
              k = l + jf - 1
              if (jl - jf + 1 > 0) then
                padi(ij+1:jl-jf+1+ij) = pa(k+1:jl-jf+1+k)
                pbdi(ij+1:jl-jf+1+ij) = pb(k+1:jl-jf+1+k)
                pdi(ij+1:jl-jf+1+ij) = p(k+1:jl-jf+1+k)
                ij = jl - jf + 1 + ij
              end if
              k = l + if - 1
              if (i - if + 1 > 0) then
                padi(ij+1:i-if+1+ij) = pa(k+1:i-if+1+k)
                pbdi(ij+1:i-if+1+ij) = pb(k+1:i-if+1+k)
                pdi(ij+1:i-if+1+ij) = p(k+1:i-if+1+k)
                ij = i - if + 1 + ij
              end if
            end do
          end if
          if (l_ewald .and. point) cycle  ! EWALD: no short-range term beyond CUTOF2
!
!   In solids, find the image of atom jj nearest atom ii: as in SOLROT, only
!   that image contributes exchange integrals, and none for ii == jj.  Ties
!   are broken exactly as in SOLROT (first image in loop order).
!   (MOZYME does not use this yet; see DHC.)
!
          kmin = 0
          if (id /= 0 .and. ii /= jj .and. .not. mozyme .and. .not. l_kpts) then
            rmin = huge(1.d0)
            kkkk = 0
            do ik = -l1u, l1u
              do jk = -l2u, l2u
                do kl = -l3u, l3u
                  kkkk = kkkk + 1
                  cdi(:,1) = coord(:,jj) + tvec(:,1)*ik + tvec(:,2)*jk + tvec(:,3)*kl
                  rij = (cdi(1, 1)-cdi(1, 2)) ** 2 &
                       & + (cdi(2, 1)-cdi(2, 2)) ** 2 &
                       & + (cdi(3, 1)-cdi(3, 2)) ** 2
                  if (rij < rmin - 1.d-8) then
                    rmin = rij
                    kmin = kkkk
                  end if
                end do
              end do
            end do
          end if
          if (l_kpts) call kpoints_weights(ii, jj, coord, wexk, kcl)
          kkkk = 0
          qq = q(ii)*q(jj)   ! point-charge model of the pair, subtracted with EWALD
          do ik = -l1u, l1u
            do jk = -l2u, l2u
              do kl = -l3u, l3u
                kkkk = kkkk + 1
                cdi(:,1) = coord(:,jj) + tvec(:,1)*ik + tvec(:,2)*jk + tvec(:,3)*kl
                if (id /= 0) then
                  rij = (cdi(1, 1)-cdi(1, 2)) ** 2 &
                       & + (cdi(2, 1)-cdi(2, 2)) ** 2 &
                       & + (cdi(3, 1)-cdi(3, 2)) ** 2
                  if (l_ewald) then
!
!  EWALD: only images within the short-range cutoff of pairs within CUTOF2 have a
!  short-range term (NDDO minus point charge); the Ewald sum has the rest.
!
                    if (point .or. rij > ew_rsr2 .or. rij < 1.d-6) cycle
                  else if (rij > (2.d0/3.d0*cutofp)**2) then
                        !
                        !   Use point-charge approximation
                        !
                    rij = Sqrt (rij)
                    der = derp (rij)
                    ee = q(ii) * q(jj) * fpc_9 * ev * a0 * der
                    do k = 1, 3
                      deriv = half * ee * (cdi(k, 1)-cdi(k, 2)) / rij
                      call gadd(ith, iii+icuc, k, -deriv)
                      call gadd(ith, jjj+kkkk, k, deriv)
                    end do
                    cycle
                  end if
                end if
                if (l_kpts) then
                  wex = wexk(kkkk)
                  call kpoints_pair_density(ii, jj, kcl(kkkk), pdi, padi, pbdi)
                else
                  wex = 0.d0
                  if (kkkk == kmin) wex = 1.d0
                end if
                if (point) then
                  do l = 1, 3
                    cdi(l, 1) = coord(l, jj) + tvec(l, 1) * ik &
                         & + tvec(l, 2) * jk + tvec(l, 3) * kl
                  end do
                  call delsta (nat, iorbs, p, cdi, dstat, ii, jj)
                  do k = 1, 3
                    call gadd(ith, iii+icuc, k, -dstat(k))
                  end do
                  do k = 1, 3
                    call gadd(ith, jjj+kkkk, k, dstat(k))
                  end do
                else
                  if (.not. force) then
                   cdi(1,1) = cdi(1,1) + chnge2
                   cdi(2,1) = cdi(2,1) + chnge2
                   cdi(3,1) = cdi(3,1) + chnge2
                   call dhc (pdi, padi, pbdi, cdi, ndi, jf, jl, if, il, aa, 1, wex)
                   if (l_ewald) aa = aa - qq*ev*a0/sqrt((cdi(1,1) - cdi(1,2))**2 + &
                     (cdi(2,1) - cdi(2,2))**2 + (cdi(3,1) - cdi(3,2))**2)
                  end if
                  do k = 1, 3
                    if (force) then
                      cdi(k,2) = cdi(k,2) - chnge2
                      call dhc (pdi, padi, pbdi, cdi, ndi, jf, jl, if, il, aa, 1, wex)
                      if (l_ewald) aa = aa - qq*ev*a0/sqrt((cdi(1,1) - cdi(1,2))**2 + &
                        (cdi(2,1) - cdi(2,2))**2 + (cdi(3,1) - cdi(3,2))**2)
                    end if
                    cdi(k,2) = cdi(k,2) + chnge
                    call dhc (pdi, padi, pbdi, cdi, ndi, jf, jl, if, il, ee, 2, wex)
                    if (l_ewald) ee = ee - qq*ev*a0/sqrt((cdi(1,1) - cdi(1,2))**2 + &
                      (cdi(2,1) - cdi(2,2))**2 + (cdi(3,1) - cdi(3,2))**2)
                    cdi(k,2) = cdi(k,2) - chnge2
                    if (.not. force) cdi(k,2) = cdi(k,2) - chnge2
                    deriv = half*(aa - ee)*const/chnge
                    call gadd(ith, iii+icuc, k, -deriv)
                    call gadd(ith, jjj+kkkk, k, deriv)
                  end do
                end if
              end do
            end do
          end do
        end do
        if (mozyme) call nijbo_row_out (ii, wnb)
      end do
      end do
!$omp end do
!
!  dxyz now holds block 1's sum.  The dense copies were added in block order
!  with zero for the entries a block did not touch; adding zero changes nothing
!  except that -0 becomes +0, which "+ 0.d0" does here once.
!
      if (nb > 1) then
!$omp do schedule(static)
        do j = 1, numtot
          dxyz(:, j) = dxyz(:, j) + 0.d0
        end do
!$omp end do
        do it = 2, nb
          if (allocated(gb(it)%dense)) then
!$omp do schedule(static)
            do j = 1, numtot
              dxyz(:, j) = dxyz(:, j) + gb(it)%dense(:, j)
            end do
!$omp end do
          else
!$omp do schedule(static)
            do j = 1, gb(it)%cap
              if (gb(it)%key(j) /= 0) dxyz(:, gb(it)%key(j)) = dxyz(:, gb(it)%key(j)) + gb(it)%val(:, j)
            end do
!$omp end do
          end if
        end do
      end if
      if (allocated(wnb)) deallocate (wnb)
!$omp end parallel
      deallocate (act, gb)
      if (nnhco /= 0) then
!
!   NOW ADD IN MOLECULAR-MECHANICS CORRECTION TO THE H-N-C=O TORSION
!   (in a solid, to the image slots of the atoms that the torsion uses)
!
        call nhco_correction_deriv(dxyz)
      end if
      if (method_pm6 .and. N_3_present) then
!
!   Add in the nitrogen sp2 correction (same atoms and images as nsp2_correction)
!
        call nsp2_correction_deriv(dxyz)
      end if
      if (method_pm7 .and. Si_O_H_present) then
!
!   Add in the Si-O-H correction
!
      del = 1.d-8
      do i = 1, numat
          if (nat(i) == 8) then
            O = i
            Si = 0
            H = 0
            do j = 1, nbonds(i)
              k = ibonds(j,i)
              if (nat(k) == 14) Si = k
              if (nat(k) == 1) H = k
            end do
            if (Si /= 0 .and. H /= 0) then
              do k = 1, 3
!
! Si
!
                coord(k,Si) = coord(k,Si) - del
                sum = Si_O_H_bond_correction(coord, Si, O, H)
                coord(k,Si) = coord(k,Si) + 2.d0*del
                sum = (sum - Si_O_H_bond_correction(coord, Si, O, H))/(2.d0*del)
                coord(k,Si) = coord(k,Si) - del
                dxyz(k,Si) = dxyz(k,Si) - sum
!
! O
!
                coord(k,O) = coord(k,O) - del
                sum = Si_O_H_bond_correction(coord, Si, O, H)
                coord(k,O) = coord(k,O) + 2.d0*del
                sum = (sum - Si_O_H_bond_correction(coord, Si, O, H))/(2.d0*del)
                coord(k,O) = coord(k,O) - del
                dxyz(k,O) = dxyz(k,O) - sum
!
! H
!
                coord(k,H) = coord(k,H) - del
                sum = Si_O_H_bond_correction(coord, Si, O, H)
                coord(k,H) = coord(k,H) + 2.d0*del
                sum = (sum - Si_O_H_bond_correction(coord, Si, O, H))/(2.d0*del)
                coord(k,H) = coord(k,H) - del
                dxyz(k,H) = dxyz(k,H) - sum
              end do
            end if
          end if
        end do
      end if
      if (l_ewald) then
!
!  Ewald sum of the net atomic charges: gradient on the atoms of the central cell, and
!  derivative with respect to the translation vectors.  The latter is put on atom 1,
!  -G in the central cell and +G in the cell displaced by translation vector k, so
!  that only the translation vectors see it (as for the pressure term in DERIV).
!
        allocate(g_ewald(3,numat))
        call ewald_energy_gradient(numat, coord, q, e_ewald, g_ewald, dedh)
        g_ewald = g_ewald*ev*a0*const
        dedh = dedh*ev*a0*const
        do i = 1, numat
          dxyz(:,l123*(i - 1) + icuc) = dxyz(:,l123*(i - 1) + icuc) + g_ewald(:,i)
        end do
        dxyz(:,icuc) = dxyz(:,icuc) - dedh(:,1) - dedh(:,2) - dedh(:,3)
        i = icuc + (2*l2u + 1)*(2*l3u + 1)
        dxyz(:,i) = dxyz(:,i) + dedh(:,1)
        i = icuc + (2*l3u + 1)
        dxyz(:,i) = dxyz(:,i) + dedh(:,2)
        i = icuc + 1
        dxyz(:,i) = dxyz(:,i) + dedh(:,3)
        deallocate(g_ewald)
      end if
      if (mode ==-1) then
        part_dxyz(1:3, 1:numat*l123) = -dxyz(1:3, 1:numat*l123)
      end if
      useps = refeps
      if (useps) call diegrd (dxyz)
      if (use_ref_geo) then
        do i = 1, numat
          do j = 1,3
            dxyz(j,i) = dxyz(j,i) + (geo(j,i) - geoa(j,i))*density*2.d0
          end do
        end do
      end if
      if (.not.debug) return
      if (l123 == 1) then
        write (iw, '(I6,4x,a2,F13.6,2F13.6)') (i,elemnt(nat(i)),(dxyz(j,i),j=1,3),i=1,numtot)
      else if (large) then
      call print_dxyz("(Does NOT include post-SCF corrections)")
      end if
      if (id == 0) return
      write (iw, &
      '(2/10X,"CARTESIAN COORDINATE DERIVATIVES FOR THE CENTRAL UNIT CELL",/,"  NO. AT.     X            Y            Z",/)')
      if (l123 == 1) then
        write (iw, '(I6,A2,3F13.6)') (i,elemnt(nat(i)),(dxyz(j,i),j=1,3),i=1,numtot)
      else if (large) then
        loop = 0
        do i = 1, numat
          sumx = 0.D0
          sumy = 0.D0
          sumz = 0.D0
          do ik = -l1u, l1u
            do jk = -l2u, l2u
              do kl = -l3u, l3u
                loop = loop + 1
                sumx = sumx + dxyz(1,loop)
                sumy = sumy + dxyz(2,loop)
                sumz = sumz + dxyz(3,loop)
              end do
            end do
          end do
          work2(1,i) = sumx
          work2(2,i) = sumy
          work2(3,i) = sumz
        end do
        write (iw, '(I6,A2,F13.6,2F13.6)') (i,elemnt(nat(i)), &
        (work2(j,i),j=1,3), i = 1, numat)
        if (id == 3) call xyzcry (tvec, numat, work2, iw)
      else
        write (iw, '(I6,A2,F13.6,2F13.6)') (i,elemnt(nat((i-1)/l123+1)), &
        (dxyz(j,i) + dxyz(j,i+1) + dxyz(j,i+2),j=1,3),i = 1, numtot - 2, 3)
      end if
      return
      contains
      subroutine gadd(ith, e, k, d)
!  Add d to component k of gradient entry e, for thread ith
        integer, intent(in) :: ith, e, k
        double precision, intent(in) :: d
        if (ith == 1) then
          dxyz(k, e) = dxyz(k, e) + d
        else
          call gacc_add(gb(ith), e, k, d)
        end if
      end subroutine gadd
      end subroutine dcart
!
      double precision function derp (r)
      use molkst_C, only: numcal, clower, cutofp, cupper
      implicit none
      double precision, intent (in) :: r
      integer, save :: icalcn = 0
      double precision, save :: bound1, bound2, c, cr, cr2, range
!
      if (icalcn /= numcal) then
      !
      ! Set constants for truncation function.
      !
      ! CLOWER = lower bound of truncation function, as a function of CUTOFP
        bound1 = clower / cutofp
      !
      ! CUPPER = upper bound of truncation function, as a function of CUTOFP
        bound2 = cupper / cutofp
        range = bound2 - bound1
      !
      ! Truncation function = C+CR*R+CR2*R**2
      !
        c = -0.5d0 * bound1 ** 2 * cutofp / range
        cr = 1.d0 + bound1 / range
        cr2 = -1 / (cutofp*2*range)
      !
      !   Above CUPPER function = constant
      !
        icalcn = numcal
      end if
   !
   !  Need a smooth function in the region of CUTOFP
   !
   !  Function has form:
   !    Up to CLOWER  R=R
   !    At CLOWER,  slope = 1.0
   !    Between CLOWER and CUPPER = Monotomic increase,
   !    with rate of increase dropping from 1.0 to 0.0
   !    At CUPPER, slope = 0
   !    Above CUTOFP   R=CUTOFP
      if (r > clower) then
        if (r > cupper) then
          derp = 0.d0
        else
          derp = -(cr+2*cr2*r) / (c+cr*r+cr2*r**2) ** 2
        end if
      else
        derp = -1 / r ** 2
      end if
  end function derp
  subroutine print_dxyz(header)
!
! Generic print of the array dxyz.  Use this wherever array dxyz needs to be printed
!
    use common_arrays_C, only : dxyz, nat
!
    USE molkst_C, only : numat, keywrd, l123, l11, l21, l31
    USE chanel_C, only : iw
    USE elemts_C, only : elemnt
!
    implicit none
    character :: header*(*)
    integer :: i1, j1, k1, i, k, j, l
    double precision :: sum
    logical :: large
    large = index(keywrd,'LARGE') /= 0
    write (iw, '(2/10X,''CARTESIAN COORDINATE DERIVATIVES'')')
    write (iw, '(7X,a)')trim(header)
    if (l123 == 1) then
      write (iw, '(/1X, a, /)')" NUMBER ATOM           X                Y                Z              Total"
      write (iw, '(I6,4x,a2,4F17.6)') (i, elemnt(nat(i)),(dxyz(i*3 - 3 + j), j = 1, 3), &
        sqrt(dxyz(i*3)**2 + dxyz(i*3 - 1)**2 + dxyz(i*3 - 2)**2), i = 1, numat)
    else if (large) then
      write (iw, '(/1X, a, /)')"       CELL           ATOM            X                Y                Z            Total"
      k = 0
      l = 0
      do i1 = -l11, l11
        do j1 = -l21, l21
          do k1 = -l31, l31
            l = l + 1
            do i = 1, numat
              k = k + 1
              sum = dxyz(k*3 - 2)**2 + dxyz(k*3 - 1)**2 + dxyz(k*3)**2
              if (sum > 0.1d0) &
              write (iw, '(I6, 2i4, i8, i4, 1x,a2,F13.6,3F17.6)')  i1, j1, k1, k, i, &
                elemnt(nat(i)), (dxyz(k*3 - 3 + j), j = 1, 3), sqrt(sum)
            end do
          end do
        end do
      end do
    end if
    end subroutine print_dxyz

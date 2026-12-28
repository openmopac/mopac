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

  subroutine set_up_MOZYME_arrays()
    use MOZYME_C, only : jopt, ncocc, ncvir, nncf, nnce, icocc, icvir, kopt, &
    noccupied, nvirtual, icocc_dim, icvir_dim, ncf, nce, cocc, cvir, &
    ipad2,  ipad4, cocc_dim, cvir_dim, numred, norred, nelred, &
    fmo_dim, part_dxyz, p1, p2, p3, ws, partf, parth, &
    partp, idiag, nfmo, fmo, ifmo, iorbs, mode, rapid
!
    use molkst_C, only : n2elec, mpack, numat, nelecs, norbs, l123, &
    keywrd, id, moperr
!
    use common_arrays_C, only : h, w, wk, p, f, ifact, q, &
    dxyz, eigs, nfirst, nlast, errfn
!
    use iter_C, only : pold, pold2, pold3, pbold, pbold2
!
    implicit none
    integer :: i, j
!
! Deallocate arrays before use (not essential, but prevents possible errors if a complicated
! job involving several calculations is run)
!
  call delete_MOZYME_arrays()
  allocate (iorbs(numat), stat = i)
    if (i /= 0) then
      call memory_error("set_up_MOZYME_arrays")
      return
    end if
    iorbs = nlast - nfirst + 1
!
! The sizes of the arrays used by MOZYME must be evaluated by a call to fillij.
! Once the sizes are known, the arrays can be created.
!



  call fillij(.true.)
  if (moperr) return
  noccupied = nelecs/2
  nvirtual = norbs - noccupied
  ipad2 = min(numat + 10, nint((real(numat))**0.25*50))
  ipad4 = nint(real(ipad2)*real(norbs)/numat)
!
!  The LMO arrays below, and the 1.6 times larger ones iter_for_MOZYME may need later, must
!  have fewer than 2,147,483,647 elements.
!
  call check_lmo_size (1.6d0**2*(dble(max(ipad2, ipad4))*max(noccupied, nvirtual) + 1000))
  if (moperr) return
  icocc_dim = ipad2*noccupied + 1000
  icvir_dim = ipad2*nvirtual + 1000
  cocc_dim = ipad4*noccupied + 1000 !  100 is a safety factor, in case no Lewis structure is possible
  cvir_dim = ipad4*nvirtual + 1000
!
!  The two main sizes are:
!     mpack:  the number of elements in the density - one electron - Fock matrices,
!     n2elec: the number of two-electron integrals that are stored
!


!
!  Allocate the arrays.  If there is not enough memory, it's better to find out before
!  any real work is done.
!
  allocate(h(mpack), w(n2elec + 2025), stat = i)
  j = i
  if (id > 0) then
    allocate( wk(n2elec + 2025), stat = i)
    j = j + i
  end if
  allocate (pold(mpack), pold2(1), pold3(1), pbold(1), pbold2(1), stat = i)
  j = j + i
  allocate (ncocc(noccupied+1), ncvir(nvirtual+1), nncf(noccupied+1), nnce(nvirtual+1), &
               & icocc(icocc_dim), icvir(icvir_dim), jopt(numat), &
               & kopt(numat), ncf(noccupied + 1), nce(nvirtual + 1), p(mpack), &
               f(mpack), q(numat), stat = i)
  j = j + i
  allocate(ifact(norbs), stat = i)
  j = j + i
  allocate(cocc(cocc_dim), cvir(cvir_dim), stat = i)
  j = j + i
  if ( index(keywrd, " RESTART") /= 0 .or. &
       index(keywrd," 1SCF") == 0     .or. &
       index(keywrd, " GRAD") /= 0) then
    if (rapid) then
      allocate(part_dxyz(3,numat*l123), stat = i)
      j = j + i
    end if
    allocate(dxyz(3*numat*l123), errfn(3*numat*l123), stat = i)
    j = j + i
    if (i == 0) dxyz = 0.d0
  end if
  allocate(p1(norbs), p2(norbs), p3(norbs), nfmo(norbs), idiag(norbs), stat = i)
  j = j + i
  allocate( ws(norbs), eigs(norbs), stat = i)
  j = j + i
  if (rapid) then
    allocate(  partf(mpack), partp(mpack), parth(mpack), stat = i)
    j = j + i
  else
    allocate(  partf(1), partp(1), parth(1), stat = i)
    j = j + i
    mode = 0
  end if
  fmo_dim = Min(300, norbs)*norbs
  allocate (fmo(fmo_dim), ifmo(2,fmo_dim), stat = i)
  j = j + i
  if (j /= 0) then
    call mopend("Failed to assign memory in MOZYME")
    return
  end if
  icocc = 0
  icvir = 0
  jopt = 0
  kopt = 0
! Initialize LMOs to zero size
  ncf = 0
  nce = 0
  nncf = 0
  nnce = 0
  ncocc = 0
  ncvir = 0
!
!   Create the ijbo array, if it exists?
!

  call fillij(.false.)
  if (moperr) return

!
!  ifact(i) = i*(i - 1)/2.  MOZYME uses it only for the orbitals of one atom (fock2z), and
!  beyond 65,536 orbitals the values would not fit in an integer, so it stops there.
!
  ifact = 0
  do i = 1, min(norbs, 65536) - 1
    ifact(i + 1) = i + ifact(i)
  end do


  numred = numat
  norred = norbs
  nelred = nelecs

  end subroutine set_up_MOZYME_arrays
!
!  Stop the calculation if an LMO array of n elements would be too long for a default integer.
!
  subroutine check_lmo_size (n)
    use molkst_C, only : numat
    use chanel_C, only : iw
    implicit none
    double precision, intent (in) :: n
    if (n > dble(huge(1))) then
      write (iw, '(/10x,a,i0,a)') "The system, ", numat, " atoms, is too large for MOZYME:"
      write (iw, '(10x,a)') "the LMO coefficients need an array of more than 2,147,483,647 elements."
      call mopend ("System too large for MOZYME")
    end if
  end subroutine check_lmo_size
  subroutine delete_MOZYME_arrays()
    use molkst_C, only : numat
    use MOZYME_C, only : jopt, ncocc, ncvir, nncf, nnce, icocc, icvir, kopt, &
    ncf, nce, cocc, cvir, ions, iopt, sp_ptr, sp_j, sp_v, sp_diag, pl_ptr, pl_j, pl_ij, nf_ptr, nf_j, nf_ij, &
    part_dxyz, p1, p2, p3, ws, partf, parth, &
    partp, idiag, nfmo, fmo, ifmo, iorbs
!
    use common_arrays_C, only : h, w, wk, p, f, ifact, fb, q, c, dxyz, eigs, errfn
!
    use iter_C, only : pold, pold2, pold3, pbold, pbold2
    implicit none
    if (numat == 0) then
      if (allocated(ions))     deallocate(ions)
      if (allocated(iopt))     deallocate(iopt)
    end if

    if (allocated(c))          deallocate(c)
    if (allocated(h))          deallocate(h)
    if (allocated(jopt))       deallocate(jopt)
    if (allocated(wk))         deallocate(wk)
    if (allocated(w))          deallocate(w)
    if (allocated(f))          deallocate(f)
    if (allocated(fb))         deallocate(fb)
    if (allocated(p))          deallocate(p)
    if (allocated(pold))       deallocate(pold)
    if (allocated(pold2))      deallocate(pold2)
    if (allocated(pold3))      deallocate(pold3)
    if (allocated(pbold))      deallocate(pbold)
    if (allocated(pbold2))     deallocate(pbold2)
    if (allocated(ncocc))      deallocate(ncocc)
    if (allocated(ncvir))      deallocate(ncvir)
    if (allocated(nncf))       deallocate(nncf)
    if (allocated(nnce))       deallocate(nnce)
    if (allocated(icocc))      deallocate(icocc)
    if (allocated(icvir))      deallocate(icvir)
    if (allocated(kopt))       deallocate(kopt)
    if (allocated(ncf))        deallocate(ncf)
    if (allocated(nce))        deallocate(nce)
    if (allocated(ifact))      deallocate(ifact)
    if (allocated(cocc))       deallocate(cocc)
    if (allocated(cvir))       deallocate(cvir)
    if (allocated(q))          deallocate(q)
    if (allocated(dxyz))       deallocate(dxyz)
    if (allocated(errfn))      deallocate(errfn)
    if (allocated(p1))         deallocate(p1)
    if (allocated(p2))         deallocate(p2)
    if (allocated(p3))         deallocate(p3)
    if (allocated(ws))         deallocate(ws)
    if (allocated(fmo))        deallocate(fmo)
    if (allocated(ifmo))       deallocate(ifmo)
    if (allocated(partf))      deallocate(partf)
    if (allocated(partp))      deallocate(partp)
    if (allocated(parth))      deallocate(parth)
    if (allocated(part_dxyz))  deallocate(part_dxyz)
    if (allocated(nfmo))       deallocate(nfmo)
    if (allocated(eigs))       deallocate(eigs)
    if (allocated(idiag))      deallocate(idiag)
    if (allocated(iorbs))      deallocate(iorbs)
    if (allocated(sp_ptr))     deallocate(sp_ptr, sp_j, sp_v)
    if (allocated(sp_diag))    deallocate(sp_diag)
    if (allocated(pl_ptr))     deallocate(pl_ptr)
    if (allocated(pl_j))       deallocate(pl_j)
    if (allocated(pl_ij))      deallocate(pl_ij)
    if (allocated(nf_ptr))     deallocate(nf_ptr)
    if (allocated(nf_j))       deallocate(nf_j)
    if (allocated(nf_ij))      deallocate(nf_ij)
    return
  end subroutine delete_MOZYME_arrays

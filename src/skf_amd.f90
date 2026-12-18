!> Approximate minimum degree (AMD) fill-reducing ordering of a sparse symmetric matrix.
!> Translation of the Rust crate amd 0.2.2 (R. W. Lincoln), itself a port of SuiteSparse AMD
!> by T. A. Davis, P. R. Amestoy and I. S. Duff (BSD-3-Clause, LICENSES/AMD-BSD-3-Clause.txt).
!> This is the ordering used by Clarabel's QDLDL factorization.
!> Internally the arrays are 0-based as in the original; the public interface takes a
!> 1-based CSC pattern and returns 1-based permutations.
module skf_amd
use, intrinsic :: iso_fortran_env, only: int64
use skf_kinds, only: dp
implicit none
private
public :: amd_order, amd_info

integer, parameter :: empty = -1

!> statistics returned by amd_order
type :: amd_info
   integer :: n = 0, nz = 0, nz_diag = 0, nz_a_plus_at = 0, n_dense = 0, n_cmp_a = 0
   real(kind=dp) :: lnz = 0, n_div = 0, n_mult_subs_ldl = 0, n_mult_subs_lu = 0, d_max = 0
   logical :: symmetry = .false.
end type amd_info

contains

pure integer function flip(i)
integer, intent(in) :: i
flip = -i - 2
end function flip

!> AMD ordering of the n x n matrix with 1-based CSC pattern (colptr, rowval): on output
!> perm(k) is the k-th pivot (1-based) and iperm its inverse.  dense is the AMD "dense"
!> control parameter (default 10) and aggressive enables aggressive absorption (default true).
subroutine amd_order(n, colptr, rowval, perm, iperm, info, dense, aggressive)
integer, intent(in) :: n
integer, intent(in) :: colptr(:), rowval(:)
integer, intent(out) :: perm(n), iperm(n)
type(amd_info), intent(out), optional :: info
real(kind=dp), intent(in), optional :: dense
logical, intent(in), optional :: aggressive
integer, allocatable :: ap(:), ai(:), cp(:), ci(:), len(:), p(:), pinv(:)
type(amd_info) :: inf
real(kind=dp) :: alpha
logical :: aggr, jumbled
integer :: nz, nzaat, iwlen
alpha = 10.0_dp
if (present(dense)) alpha = dense
aggr = .true.
if (present(aggressive)) aggr = aggressive
inf%n = n
if (n == 0) then
   if (present(info)) info = inf
   return
end if
nz = colptr(n + 1) - 1
inf%nz = nz
allocate (ap(0:n), ai(0:max(nz, 1) - 1))
ap(0:n) = colptr(1:n + 1) - 1
if (nz > 0) ai(0:nz - 1) = rowval(1:nz) - 1
jumbled = is_jumbled(n, ap, ai)
if (jumbled) then
   call preprocess(n, ap, ai, cp, ci)
else
   cp = ap
   ci = ai
end if
call aat(n, cp, ci, nzaat, len, inf)
iwlen = nzaat + nzaat/5 + n
call amd_1(n, cp, ci, len, iwlen, alpha, aggr, inf, p, pinv)
perm = p(0:n - 1) + 1
iperm = pinv(0:n - 1) + 1
if (present(info)) info = inf
end subroutine amd_order

!> true if some column has unsorted or duplicate row indices
logical function is_jumbled(n, ap, ai)
integer, intent(in) :: n, ap(0:), ai(0:)
integer :: j, p, ilast
is_jumbled = .false.
do j = 0, n - 1
   ilast = empty
   do p = ap(j), ap(j + 1) - 1
      if (ai(p) <= ilast) then
         is_jumbled = .true.
         return
      end if
      ilast = ai(p)
   end do
end do
end function is_jumbled

!> R = pattern of A' with sorted rows and no duplicates (AMD_preprocess)
subroutine preprocess(n, ap, ai, rp, ri)
integer, intent(in) :: n, ap(0:), ai(0:)
integer, allocatable, intent(out) :: rp(:), ri(:)
integer, allocatable :: w(:), flag(:)
integer :: i, j, p, nz
allocate (w(0:n - 1), flag(0:n - 1))
w = 0
flag = empty
do j = 0, n - 1
   do p = ap(j), ap(j + 1) - 1
      i = ai(p)
      if (flag(i) /= j) then
         w(i) = w(i) + 1
         flag(i) = j
      end if
   end do
end do
nz = ap(n)
allocate (rp(0:n), ri(0:max(nz, 1) - 1))
rp(0) = 0
do i = 0, n - 1
   rp(i + 1) = rp(i) + w(i)
end do
do i = 0, n - 1
   w(i) = rp(i)
   flag(i) = empty
end do
do j = 0, n - 1
   do p = ap(j), ap(j + 1) - 1
      i = ai(p)
      if (flag(i) /= j) then
         ri(w(i)) = j
         w(i) = w(i) + 1
         flag(i) = j
      end if
   end do
end do
end subroutine preprocess

!> count the entries of A+A' (excluding the diagonal) in each column (AMD_aat)
subroutine aat(n, ap, ai, nzaat, len, info)
integer, intent(in) :: n, ap(0:), ai(0:)
integer, intent(out) :: nzaat
integer, allocatable, intent(out) :: len(:)
type(amd_info), intent(inout) :: info
integer, allocatable :: tp(:)
integer :: k, p, p1, p2, j, pj, pj2, i, nzdiag, nzboth, nz
real(kind=dp) :: sym
allocate (len(0:n - 1), tp(0:n - 1))
len = 0
tp = 0
nzdiag = 0
nzboth = 0
nz = ap(n)
do k = 0, n - 1
   p1 = ap(k)
   p2 = ap(k + 1)
   p = p1
   do while (p < p2)
      j = ai(p)
      if (j < k) then
         len(j) = len(j) + 1
         len(k) = len(k) + 1
         p = p + 1
      else if (j == k) then
         p = p + 1
         nzdiag = nzdiag + 1
         exit
      else
         exit
      end if
      pj2 = ap(j + 1)
      pj = tp(j)
      do while (pj < pj2)
         i = ai(pj)
         if (i < k) then
            len(i) = len(i) + 1
            len(j) = len(j) + 1
            pj = pj + 1
         else if (i == k) then
            pj = pj + 1
            nzboth = nzboth + 1
            exit
         else
            exit
         end if
      end do
      tp(j) = pj
   end do
   tp(k) = p
end do
do j = 0, n - 1
   do pj = tp(j), ap(j + 1) - 1
      i = ai(pj)
      len(i) = len(i) + 1
      len(j) = len(j) + 1
   end do
end do
if (nz == nzdiag) then
   sym = 1.0_dp
else
   sym = (2.0_dp*nzboth)/real(nz - nzdiag, dp)
end if
nzaat = sum(len)
info%n = n
info%nz = nz
info%symmetry = sym /= 0.0_dp
info%nz_diag = nzdiag
info%nz_a_plus_at = nzaat
end subroutine aat

!> construct the pattern of A+A' and order it (AMD_1)
subroutine amd_1(n, ap, ai, len, iwlen, alpha, aggressive, info, p, pinv)
integer, intent(in) :: n, ap(0:), ai(0:), iwlen
integer, intent(inout) :: len(0:)
real(kind=dp), intent(in) :: alpha
logical, intent(in) :: aggressive
type(amd_info), intent(inout) :: info
integer, allocatable, intent(out) :: p(:), pinv(:)
integer, allocatable :: pe(:), sp(:), tp(:), iw(:)
integer :: pfree, j, k, pp, p1, p2, pj, pj2, i
allocate (pe(0:n - 1), sp(0:n - 1), tp(0:n - 1), iw(0:iwlen - 1))
pe = 0
sp = 0
tp = 0
iw = 0
pfree = 0
do j = 0, n - 1
   pe(j) = pfree
   sp(j) = pfree
   pfree = pfree + len(j)
end do
do k = 0, n - 1
   p1 = ap(k)
   p2 = ap(k + 1)
   pp = p1
   do while (pp < p2)
      j = ai(pp)
      if (j < k) then
         iw(sp(j)) = k
         sp(j) = sp(j) + 1
         iw(sp(k)) = j
         sp(k) = sp(k) + 1
         pp = pp + 1
      else if (j == k) then
         pp = pp + 1
         exit
      else
         exit
      end if
      pj = tp(j)
      pj2 = ap(j + 1)
      do while (pj < pj2)
         i = ai(pj)
         if (i < k) then
            iw(sp(i)) = j
            sp(i) = sp(i) + 1
            iw(sp(j)) = i
            sp(j) = sp(j) + 1
            pj = pj + 1
         else if (i == k) then
            pj = pj + 1
            exit
         else
            exit
         end if
      end do
      tp(j) = pj
   end do
   tp(k) = pp
end do
do j = 0, n - 1
   p2 = ap(j + 1)
   do pj = tp(j), p2 - 1
      i = ai(pj)
      iw(sp(i)) = j
      sp(i) = sp(i) + 1
      iw(sp(j)) = i
      sp(j) = sp(j) + 1
   end do
end do
call amd_2(n, pe, iw, len, iwlen, pfree, alpha, aggressive, info, p, pinv)
end subroutine amd_1

!> reset the w array when wflg has grown too large (clear_flag)
subroutine clear_flag(wflg, wbig, w, n)
integer(int64), intent(inout) :: wflg
integer(int64), intent(in) :: wbig
integer(int64), intent(inout) :: w(0:)
integer, intent(in) :: n
integer :: x
if (wflg < 2 .or. wflg >= wbig) then
   do x = 0, n - 1
      if (w(x) /= 0) w(x) = 1
   end do
   wflg = 2
end if
end subroutine clear_flag

!> the main AMD ordering routine (AMD_2)
subroutine amd_2(n, pe, iw, len, iwlen, pfree_in, alpha, aggressive, info, p_out, pinv_out)
integer, intent(in) :: n, iwlen, pfree_in
integer, intent(inout) :: pe(0:), iw(0:), len(0:)
real(kind=dp), intent(in) :: alpha
logical, intent(in) :: aggressive
type(amd_info), intent(inout) :: info
integer, allocatable, intent(out) :: p_out(:), pinv_out(:)
integer, allocatable :: head(:), degree(:), nv(:), next(:), last(:), elen(:), order(:)
integer(int64), allocatable :: w(:)
integer(int64) :: wflg, wbig, we, wnvi, dext, hash
integer :: pfree, mindeg, ncmpa, nel, lemax, me, dense, ndense, i, deg, inext, elenme, nvpiv
integer :: degme, pme1, pme2, pp, slenme, knt1, knt2, e, pj, ln, nvi, ilast, j, pn, psrc, pdst
integer :: pend, lenj, knt3, p1, p2, p3, p4, eln, jlast, nleft, pme, k, nvj, f, r, jnext
logical :: ok
real(kind=dp) :: lnz, ndiv, nms_lu, nms_ldl, dmax, lnzme, s
allocate (head(0:n - 1), degree(0:n - 1), w(0:n - 1), nv(0:n - 1), next(0:n - 1), &
   last(0:n - 1), elen(0:n - 1))
pfree = pfree_in
lnz = 0
ndiv = 0
nms_lu = 0
nms_ldl = 0
dmax = 1
me = empty
mindeg = 0
ncmpa = 0
nel = 0
lemax = 0
if (alpha < 0.0_dp) then
   dense = n - 2
else
   dense = int(alpha*sqrt(real(n, dp)))
end if
dense = max(16, dense)
dense = min(n, dense)
do i = 0, n - 1
   last(i) = empty
   head(i) = empty
   next(i) = empty
   nv(i) = 1
   w(i) = 1
   elen(i) = 0
   degree(i) = len(i)
end do
wbig = huge(1_int64) - n
wflg = 0
call clear_flag(wflg, wbig, w, n)
ndense = 0
do i = 0, n - 1
   deg = degree(i)
   if (deg == 0) then
      elen(i) = flip(1)
      nel = nel + 1
      pe(i) = empty
      w(i) = 0
   else if (deg > dense) then
      ndense = ndense + 1
      nv(i) = 0
      elen(i) = empty
      nel = nel + 1
      pe(i) = empty
   else
      inext = head(deg)
      if (inext /= empty) last(inext) = i
      next(i) = inext
      head(deg) = i
   end if
end do

do while (nel < n)
   ! get pivot of minimum degree
   deg = mindeg
   do while (deg < n)
      me = head(deg)
      if (me /= empty) exit
      deg = deg + 1
   end do
   mindeg = deg
   inext = next(me)
   if (inext /= empty) last(inext) = empty
   head(deg) = inext
   elenme = elen(me)
   nvpiv = nv(me)
   nel = nel + nvpiv
   ! construct new element
   nv(me) = -nvpiv
   degme = 0
   if (elenme == 0) then
      pme1 = pe(me)
      pme2 = pme1 - 1
      do pp = pme1, pme1 + len(me) - 1
         i = iw(pp)
         nvi = nv(i)
         if (nvi > 0) then
            degme = degme + nvi
            nv(i) = -nvi
            pme2 = pme2 + 1
            iw(pme2) = i
            ilast = last(i)
            inext = next(i)
            if (inext /= empty) last(inext) = ilast
            if (ilast /= empty) then
               next(ilast) = inext
            else
               head(degree(i)) = inext
            end if
         end if
      end do
   else
      pp = pe(me)
      pme1 = pfree
      slenme = len(me) - elenme
      do knt1 = 1, elenme + 1
         if (knt1 > elenme) then
            e = me
            pj = pp
            ln = slenme
         else
            e = iw(pp)
            pp = pp + 1
            pj = pe(e)
            ln = len(e)
         end if
         do knt2 = 1, ln
            i = iw(pj)
            pj = pj + 1
            nvi = nv(i)
            if (nvi > 0) then
               if (pfree >= iwlen) then
                  ! compress iw
                  pe(me) = pp
                  len(me) = len(me) - knt1
                  if (len(me) == 0) pe(me) = empty
                  pe(e) = pj
                  len(e) = ln - knt2
                  if (len(e) == 0) pe(e) = empty
                  ncmpa = ncmpa + 1
                  do j = 0, n - 1
                     pn = pe(j)
                     if (pn >= 0) then
                        pe(j) = iw(pn)
                        iw(pn) = flip(j)
                     end if
                  end do
                  psrc = 0
                  pdst = 0
                  pend = pme1 - 1
                  do while (psrc <= pend)
                     j = flip(iw(psrc))
                     psrc = psrc + 1
                     if (j >= 0) then
                        iw(pdst) = pe(j)
                        pe(j) = pdst
                        pdst = pdst + 1
                        lenj = len(j)
                        do knt3 = 0, lenj - 2
                           iw(pdst) = iw(psrc)
                           pdst = pdst + 1
                           psrc = psrc + 1
                        end do
                     end if
                  end do
                  p1 = pdst
                  psrc = pme1
                  do while (psrc <= pfree - 1)
                     iw(pdst) = iw(psrc)
                     pdst = pdst + 1
                     psrc = psrc + 1
                  end do
                  pme1 = p1
                  pfree = pdst
                  pj = pe(e)
                  pp = pe(me)
               end if
               degme = degme + nvi
               nv(i) = -nvi
               iw(pfree) = i
               pfree = pfree + 1
               ilast = last(i)
               inext = next(i)
               if (inext /= empty) last(inext) = ilast
               if (ilast /= empty) then
                  next(ilast) = inext
               else
                  head(degree(i)) = inext
               end if
            end if
         end do
         if (e /= me) then
            pe(e) = flip(me)
            w(e) = 0
         end if
      end do
      pme2 = pfree - 1
   end if
   degree(me) = degme
   pe(me) = pme1
   len(me) = pme2 - pme1 + 1
   elen(me) = flip(nvpiv + degme)
   call clear_flag(wflg, wbig, w, n)
   ! compute |Le \ Lme| for all elements
   do pme = pme1, pme2
      i = iw(pme)
      eln = elen(i)
      if (eln > 0) then
         nvi = -nv(i)
         wnvi = wflg - nvi
         do pp = pe(i), pe(i) + eln - 1
            e = iw(pp)
            we = w(e)
            if (we >= wflg) then
               we = we - nvi
            else if (we /= 0) then
               we = degree(e) + wnvi
            end if
            w(e) = we
         end do
      end if
   end do
   ! degree update and element absorption
   do pme = pme1, pme2
      i = iw(pme)
      p1 = pe(i)
      p2 = p1 + elen(i) - 1
      pn = p1
      hash = 0
      deg = 0
      if (aggressive) then
         do pp = p1, p2
            e = iw(pp)
            we = w(e)
            if (we /= 0) then
               dext = we - wflg
               if (dext > 0) then
                  deg = deg + int(dext)
                  iw(pn) = e
                  pn = pn + 1
                  hash = hash + e
               else
                  pe(e) = flip(me)
                  w(e) = 0
               end if
            end if
         end do
      else
         do pp = p1, p2
            e = iw(pp)
            we = w(e)
            if (we /= 0) then
               dext = we - wflg
               deg = deg + int(dext)
               iw(pn) = e
               pn = pn + 1
               hash = hash + e
            end if
         end do
      end if
      elen(i) = pn - p1 + 1
      p3 = pn
      p4 = p1 + len(i)
      do pp = p2 + 1, p4 - 1
         j = iw(pp)
         nvj = nv(j)
         if (nvj > 0) then
            deg = deg + nvj
            iw(pn) = j
            pn = pn + 1
            hash = hash + j
         end if
      end do
      if (elen(i) == 1 .and. p3 == pn) then
         ! mass elimination
         pe(i) = flip(me)
         nvi = -nv(i)
         degme = degme - nvi
         nvpiv = nvpiv + nvi
         nel = nel + nvi
         nv(i) = 0
         elen(i) = empty
      else
         degree(i) = min(degree(i), deg)
         iw(pn) = iw(p3)
         iw(p3) = iw(p1)
         iw(p1) = me
         len(i) = pn - p1 + 1
         hash = modulo(hash, int(n, int64))
         j = head(hash)
         if (j <= empty) then
            next(i) = flip(j)
            head(hash) = flip(i)
         else
            next(i) = last(j)
            last(j) = i
         end if
         last(i) = int(hash)
      end if
   end do
   degree(me) = degme
   lemax = max(lemax, degme)
   wflg = wflg + lemax
   call clear_flag(wflg, wbig, w, n)
   ! supervariable detection
   do pme = pme1, pme2
      i = iw(pme)
      if (nv(i) < 0) then
         hash = last(i)
         j = head(hash)
         if (j == empty) then
            i = empty
         else if (j < empty) then
            i = flip(j)
            head(hash) = empty
         else
            i = last(j)
            last(j) = empty
         end if
         do while (i /= empty)
            if (next(i) == empty) exit
            ln = len(i)
            eln = elen(i)
            do pp = pe(i) + 1, pe(i) + ln - 1
               w(iw(pp)) = wflg
            end do
            jlast = i
            j = next(i)
            do while (j /= empty)
               ok = len(j) == ln .and. elen(j) == eln
               if (ok) then
                  do pp = pe(j) + 1, pe(j) + ln - 1
                     if (w(iw(pp)) /= wflg) then
                        ok = .false.
                        exit
                     end if
                  end do
               end if
               if (ok) then
                  pe(j) = flip(i)
                  nv(i) = nv(i) + nv(j)
                  nv(j) = 0
                  elen(j) = empty
                  j = next(j)
                  next(jlast) = j
               else
                  jlast = j
                  j = next(j)
               end if
            end do
            wflg = wflg + 1
            i = next(i)
         end do
      end if
   end do
   ! restore degree lists and remove nonprincipal supervariables from the element
   pp = pme1
   nleft = n - nel
   do pme = pme1, pme2
      i = iw(pme)
      nvi = -nv(i)
      if (nvi > 0) then
         nv(i) = nvi
         deg = degree(i) + degme - nvi
         deg = min(deg, nleft - nvi)
         inext = head(deg)
         if (inext /= empty) last(inext) = i
         next(i) = inext
         last(i) = empty
         head(deg) = i
         mindeg = min(mindeg, deg)
         degree(i) = deg
         iw(pp) = i
         pp = pp + 1
      end if
   end do
   nv(me) = nvpiv
   len(me) = pp - pme1
   if (len(me) == 0) then
      pe(me) = empty
      w(me) = 0
   end if
   if (elenme /= 0) pfree = pp
   ! flop counts
   f = nvpiv
   r = degme + ndense
   dmax = max(dmax, real(f + r, dp))
   lnzme = real(f, dp)*r + real(f - 1, dp)*f/2
   lnz = lnz + lnzme
   ndiv = ndiv + lnzme
   s = real(f, dp)*r*r + real(r, dp)*(f - 1)*f + real(f - 1, dp)*f*(2*f - 1)/6
   nms_lu = nms_lu + s
   nms_ldl = nms_ldl + (s + lnzme)/2
end do

f = ndense
dmax = max(dmax, real(ndense, dp))
lnzme = real(f - 1, dp)*f/2
lnz = lnz + lnzme
ndiv = ndiv + lnzme
s = real(f - 1, dp)*f*(2*f - 1)/6
nms_lu = nms_lu + s
nms_ldl = nms_ldl + (s + lnzme)/2
info%lnz = lnz
info%n_div = ndiv
info%n_mult_subs_ldl = nms_ldl
info%n_mult_subs_lu = nms_lu
info%n_dense = ndense
info%d_max = dmax
info%n_cmp_a = ncmpa

! post-ordering
do i = 0, n - 1
   pe(i) = flip(pe(i))
end do
do i = 0, n - 1
   elen(i) = flip(elen(i))
end do
do i = 0, n - 1
   if (nv(i) == 0) then
      j = pe(i)
      if (j == empty) cycle
      do while (nv(j) == 0)
         j = pe(j)
      end do
      e = j
      j = i
      do while (nv(j) == 0)
         jnext = pe(j)
         pe(j) = e
         j = jnext
      end do
   end if
end do
call postorder(n, pe, nv, elen, order)
do k = 0, n - 1
   head(k) = empty
   next(k) = empty
end do
do e = 0, n - 1
   k = order(e)
   if (k /= empty) head(k) = e
end do
nel = 0
do k = 0, n - 1
   e = head(k)
   if (e == empty) exit
   next(e) = nel
   nel = nel + nv(e)
end do
do i = 0, n - 1
   if (nv(i) == 0) then
      e = pe(i)
      if (e /= empty) then
         next(i) = next(e)
         next(e) = next(e) + 1
      else
         next(i) = nel
         nel = nel + 1
      end if
   end if
end do
do i = 0, n - 1
   k = next(i)
   last(k) = i
end do
! next is the inverse permutation, last the permutation
call move_alloc(next, pinv_out)
call move_alloc(last, p_out)
end subroutine amd_2

!> postorder the assembly tree (AMD_postorder)
subroutine postorder(nn, parent, nv, fsize, order)
integer, intent(in) :: nn, parent(0:), nv(0:), fsize(0:)
integer, allocatable, intent(out) :: order(:)
integer, allocatable :: child(:), sibling(:), stack(:)
integer :: j, p, i, fprev, maxfrsize, bigfprev, bigf, f, frsize, fnext, k
allocate (order(0:nn - 1), child(0:nn - 1), sibling(0:nn - 1), stack(0:nn - 1))
child = empty
sibling = empty
do j = nn - 1, 0, -1
   if (nv(j) > 0) then
      p = parent(j)
      if (p /= empty) then
         sibling(j) = child(p)
         child(p) = j
      end if
   end if
end do
do i = 0, nn - 1
   if (nv(i) > 0 .and. child(i) /= empty) then
      fprev = empty
      maxfrsize = empty
      bigfprev = empty
      bigf = empty
      f = child(i)
      do while (f /= empty)
         frsize = fsize(f)
         if (frsize >= maxfrsize) then
            maxfrsize = frsize
            bigfprev = fprev
            bigf = f
         end if
         fprev = f
         f = sibling(f)
      end do
      fnext = sibling(bigf)
      if (fnext /= empty) then
         if (bigfprev == empty) then
            child(i) = fnext
         else
            sibling(bigfprev) = fnext
         end if
         sibling(bigf) = empty
         sibling(fprev) = bigf
      end if
   end if
end do
order = empty
k = 0
do i = 0, nn - 1
   if (parent(i) == empty .and. nv(i) > 0) then
      call post_tree(i, k, child, sibling, order, stack)
   end if
end do
end subroutine postorder

!> nonrecursive depth-first search of one tree (AMD_post_tree)
subroutine post_tree(root, k, child, sibling, order, stack)
integer, intent(in) :: root
integer, intent(inout) :: k
integer, intent(inout) :: child(0:), order(0:), stack(0:)
integer, intent(in) :: sibling(0:)
integer :: head, i, f, h
head = 0
stack(0) = root
do while (head >= 0)
   i = stack(head)
   if (child(i) /= empty) then
      f = child(i)
      do while (f /= empty)
         head = head + 1
         f = sibling(f)
      end do
      h = head
      f = child(i)
      do while (f /= empty)
         stack(h) = f
         h = h - 1
         f = sibling(f)
      end do
      child(i) = empty
   else
      head = head - 1
      order(i) = k
      k = k + 1
   end if
end do
end subroutine post_tree

end module skf_amd

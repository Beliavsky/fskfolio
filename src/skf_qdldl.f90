!> Sparse LDL^T factorization of quasidefinite matrices with AMD ordering and dynamic
!> regularization.  Translation of the QDLDL port in Clarabel.rs (src/qdldl/qdldl.rs,
!> Apache-2.0; QDLDL by P. Goulart, B. Stellato et al.).
!> The input matrix is given by its upper triangle in CSC form.  Values of the input
!> matrix can be updated through the index map from its entries to the permuted copy
!> held internally (update_values / scale_values / offset_values), followed by refactor.
module skf_qdldl
use skf_kinds, only: dp
use skf_sparse, only: csc_matrix, csc_nnz
use skf_amd, only: amd_order, amd_info
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
implicit none
private
public :: qdldl_factorisation, qdldl_new, qdldl_refactor, qdldl_solve, qdldl_update_values, &
   qdldl_scale_values, qdldl_offset_values

!> LDL^T factors of P*A*P' and the workspace needed to refactor
type :: qdldl_factorisation
   integer :: n = 0
   integer, allocatable :: perm(:), iperm(:)     !< permutation and its inverse
   integer, allocatable :: lp(:), li(:)          !< L in CSC form (strictly lower part)
   real(kind=dp), allocatable :: lx(:)
   real(kind=dp), allocatable :: d(:), dinv(:)   !< D and its inverse
   ! workspace
   integer, allocatable :: etree(:), lnz(:), iwork(:)
   logical, allocatable :: bwork(:)
   real(kind=dp), allocatable :: fwork(:)
   integer :: positive_inertia = 0
   type(csc_matrix) :: triua                     !< permuted upper triangle being factored
   integer, allocatable :: atopapt(:)            !< map from input entries to triua entries
   integer, allocatable :: dsigns(:)             !< expected signs of D (permuted)
   logical :: regularize_enable = .true.
   real(kind=dp) :: regularize_eps = 1.0e-12_dp, regularize_delta = 1.0e-7_dp
   integer :: regularize_count = 0
   logical :: is_symbolic = .true.
   type(amd_info) :: amd
end type qdldl_factorisation

contains

!> symbolic factorization of the upper triangular CSC matrix a (every column must contain
!> at least one entry).  dsigns are the expected signs of D (default all +1); perm an optional
!> user ordering (default AMD with dense parameter 10*amd_dense_scale).  When logical is false
!> the matrix is also factored numerically.
subroutine qdldl_new(f, a, dsigns, regularize_enable, regularize_eps, regularize_delta, &
   amd_dense_scale, perm, logical, stat)
type(qdldl_factorisation), intent(out) :: f
type(csc_matrix), intent(in) :: a
integer, intent(in), optional :: dsigns(:)
logical, intent(in), optional :: regularize_enable
real(kind=dp), intent(in), optional :: regularize_eps, regularize_delta, amd_dense_scale
integer, intent(in), optional :: perm(:)
logical, intent(in), optional :: logical
integer, intent(out), optional :: stat
real(kind=dp) :: dscale
integer :: n, j, nl
logical :: lg
n = a%n
f%n = n
if (present(stat)) stat = 0
if (a%m /= n) error stop 'qdldl_new: matrix is not square'
do j = 1, n
   if (a%colptr(j + 1) <= a%colptr(j)) error stop 'qdldl_new: matrix has an empty column'
end do
dscale = 1.0_dp
if (present(amd_dense_scale)) dscale = amd_dense_scale
allocate (f%perm(n), f%iperm(n))
if (present(perm)) then
   f%perm = perm
   do j = 1, n
      f%iperm(perm(j)) = j
   end do
else
   call amd_order(n, a%colptr, a%rowval, f%perm, f%iperm, f%amd, dense=10.0_dp*dscale)
end if
call permute_symmetric(a, f%iperm, f%triua, f%atopapt)
allocate (f%dsigns(n))
f%dsigns = 1
if (present(dsigns)) f%dsigns = dsigns(f%perm)
if (present(regularize_enable)) f%regularize_enable = regularize_enable
if (present(regularize_eps)) f%regularize_eps = regularize_eps
if (present(regularize_delta)) f%regularize_delta = regularize_delta
allocate (f%etree(n), f%lnz(n), f%iwork(3*n), f%bwork(n), f%fwork(n))
call etree_compute(n, f%triua%colptr, f%triua%rowval, f%iwork, f%lnz, f%etree)
nl = sum(f%lnz)
allocate (f%lp(n + 1), f%li(nl), f%lx(nl), f%d(n), f%dinv(n))
lg = .false.
if (present(logical)) lg = logical
f%is_symbolic = lg
call factor(f, lg, j)
if (present(stat)) stat = j
end subroutine qdldl_new

!> numerical refactorization after the values have been updated; ok is false on a zero
!> pivot or non-finite D
subroutine qdldl_refactor(f, ok)
type(qdldl_factorisation), intent(inout) :: f
logical, intent(out) :: ok
integer :: info
f%is_symbolic = .false.
call factor(f, .false., info)
ok = info == 0
if (ok) ok = all(ieee_is_finite(f%dinv))
end subroutine qdldl_refactor

!> solve A x = b in place (b is overwritten by x)
subroutine qdldl_solve(f, b)
type(qdldl_factorisation), intent(inout) :: f
real(kind=dp), intent(inout) :: b(:)
integer :: i, k, n
real(kind=dp) :: xi, s
n = f%n
f%fwork = b(f%perm)
! (L+I) x = b
do i = 1, n
   xi = f%fwork(i)
   do k = f%lp(i), f%lp(i + 1) - 1
      f%fwork(f%li(k)) = f%fwork(f%li(k)) - f%lx(k)*xi
   end do
end do
! D (L+I)' x = b
do i = n, 1, -1
   s = 0.0_dp
   do k = f%lp(i), f%lp(i + 1) - 1
      s = s + f%lx(k)*f%fwork(f%li(k))
   end do
   f%fwork(i) = f%fwork(i)*f%dinv(i) - s
end do
b(f%perm) = f%fwork
end subroutine qdldl_solve

!> set entries idx (positions in the input matrix) to values
subroutine qdldl_update_values(f, idx, values)
type(qdldl_factorisation), intent(inout) :: f
integer, intent(in) :: idx(:)
real(kind=dp), intent(in) :: values(:)
integer :: i
do i = 1, size(idx)
   f%triua%nzval(f%atopapt(idx(i))) = values(i)
end do
end subroutine qdldl_update_values

!> multiply entries idx (positions in the input matrix) by scale
subroutine qdldl_scale_values(f, idx, scale)
type(qdldl_factorisation), intent(inout) :: f
integer, intent(in) :: idx(:)
real(kind=dp), intent(in) :: scale
integer :: i
do i = 1, size(idx)
   f%triua%nzval(f%atopapt(idx(i))) = f%triua%nzval(f%atopapt(idx(i)))*scale
end do
end subroutine qdldl_scale_values

!> add sign(i)*offset to entries idx (positions in the input matrix)
subroutine qdldl_offset_values(f, idx, offset, signs)
type(qdldl_factorisation), intent(inout) :: f
integer, intent(in) :: idx(:)
real(kind=dp), intent(in) :: offset
integer, intent(in) :: signs(:)
integer :: i, k
do i = 1, size(idx)
   k = f%atopapt(idx(i))
   if (signs(i) > 0) then
      f%triua%nzval(k) = f%triua%nzval(k) + offset
   else if (signs(i) < 0) then
      f%triua%nzval(k) = f%triua%nzval(k) - offset
   end if
end do
end subroutine qdldl_offset_values

!> P*A*P' (upper triangle) for the upper triangular a, with the map of entries of a to it
subroutine permute_symmetric(a, iperm, p, atopapt)
type(csc_matrix), intent(in) :: a
integer, intent(in) :: iperm(:)
type(csc_matrix), intent(out) :: p
integer, allocatable, intent(out) :: atopapt(:)
integer, allocatable :: num_entries(:)
integer :: n, cola, colp, k, rowa, rowp, col_idx, nz
n = a%n
nz = csc_nnz(a)
p%m = n
p%n = n
allocate (p%colptr(n + 1), p%rowval(nz), p%nzval(nz), atopapt(nz), num_entries(n))
atopapt = 0
num_entries = 0
do cola = 1, n
   colp = iperm(cola)
   do k = a%colptr(cola), a%colptr(cola + 1) - 1
      rowa = a%rowval(k)
      if (rowa <= cola) then
         rowp = iperm(rowa)
         col_idx = max(rowp, colp)
         num_entries(col_idx) = num_entries(col_idx) + 1
      end if
   end do
end do
p%colptr(1) = 1
do k = 1, n
   p%colptr(k + 1) = p%colptr(k) + num_entries(k)
end do
num_entries = p%colptr(1:n)
do cola = 1, n
   colp = iperm(cola)
   do k = a%colptr(cola), a%colptr(cola + 1) - 1
      rowa = a%rowval(k)
      if (rowa <= cola) then
         rowp = iperm(rowa)
         col_idx = max(colp, rowp)
         p%rowval(num_entries(col_idx)) = min(colp, rowp)
         p%nzval(num_entries(col_idx)) = a%nzval(k)
         atopapt(k) = num_entries(col_idx)
         num_entries(col_idx) = num_entries(col_idx) + 1
      end if
   end do
end do
end subroutine permute_symmetric

!> elimination tree and column counts of L (0 marks an unknown parent)
subroutine etree_compute(n, ap, ai, work, lnz, etree)
integer, intent(in) :: n, ap(:), ai(:)
integer, intent(out) :: work(:), lnz(:), etree(:)
integer :: j, k, i
work = 0
lnz = 0
etree = 0
do j = 1, n
   work(j) = j
   do k = ap(j), ap(j + 1) - 1
      i = ai(k)
      do while (work(i) /= j)
         if (etree(i) == 0) etree(i) = j
         lnz(i) = lnz(i) + 1
         work(i) = j
         i = etree(i)
         if (i == 0) exit
      end do
   end do
end do
end subroutine etree_compute

!> LDL^T factorization (QDLDL_factor); info = 1 on a zero pivot
subroutine factor(f, logical_factor, info)
type(qdldl_factorisation), intent(inout), target :: f
logical, intent(in) :: logical_factor
integer, intent(out) :: info
integer :: n, k, i, bidx, nnz_y, nnz_e, next_idx, cidx, tmp_idx, j, sgn
real(kind=dp) :: y_vals_cidx, lx_tmp
integer, pointer :: y_idx(:), elim_buffer(:), next_colspace(:)
n = f%n
info = 0
f%regularize_count = 0
f%positive_inertia = 0
y_idx => f%iwork(1:n)
elim_buffer => f%iwork(n + 1:2*n)
next_colspace => f%iwork(2*n + 1:3*n)
if (logical_factor) then
   f%lx = 1.0_dp
   f%d = 1.0_dp
   f%dinv = 1.0_dp
end if
associate (ap => f%triua%colptr, ai => f%triua%rowval, ax => f%triua%nzval, lp => f%lp, &
   li => f%li, lx => f%lx, d => f%d, dinv => f%dinv, y_markers => f%bwork, &
   y_vals => f%fwork, etree => f%etree)
   lp(1) = 1
   do k = 1, n
      lp(k + 1) = lp(k) + f%lnz(k)
   end do
   y_markers = .false.
   y_vals = 0.0_dp
   d = 0.0_dp
   next_colspace = lp(1:n)
   if (.not. logical_factor) then
      d(1) = ax(1)
      if (f%regularize_enable) then
         sgn = f%dsigns(1)
         if (d(1)*sgn < f%regularize_eps) then
            d(1) = f%regularize_delta*sgn
            f%regularize_count = f%regularize_count + 1
         end if
      end if
      if (d(1) == 0.0_dp) then
         info = 1
         return
      end if
      if (d(1) > 0.0_dp) f%positive_inertia = f%positive_inertia + 1
      dinv(1) = 1.0_dp/d(1)
   end if
   do k = 2, n
      nnz_y = 0
      do i = ap(k), ap(k + 1) - 1
         bidx = ai(i)
         if (bidx == k) then
            d(k) = ax(i)
            cycle
         end if
         y_vals(bidx) = ax(i)
         if (.not. y_markers(bidx)) then
            y_markers(bidx) = .true.
            elim_buffer(1) = bidx
            nnz_e = 1
            next_idx = etree(bidx)
            do while (next_idx /= 0 .and. next_idx < k)
               if (y_markers(next_idx)) exit
               y_markers(next_idx) = .true.
               nnz_e = nnz_e + 1
               elim_buffer(nnz_e) = next_idx
               next_idx = etree(next_idx)
            end do
            do while (nnz_e /= 0)
               nnz_y = nnz_y + 1
               y_idx(nnz_y) = elim_buffer(nnz_e)
               nnz_e = nnz_e - 1
            end do
         end if
      end do
      do i = nnz_y, 1, -1
         cidx = y_idx(i)
         tmp_idx = next_colspace(cidx)
         if (.not. logical_factor) then
            y_vals_cidx = y_vals(cidx)
            do j = lp(cidx), tmp_idx - 1
               y_vals(li(j)) = y_vals(li(j)) - lx(j)*y_vals_cidx
            end do
            lx_tmp = y_vals_cidx*dinv(cidx)
            lx(tmp_idx) = lx_tmp
            d(k) = d(k) - y_vals_cidx*lx_tmp
         end if
         li(tmp_idx) = k
         next_colspace(cidx) = next_colspace(cidx) + 1
         y_vals(cidx) = 0.0_dp
         y_markers(cidx) = .false.
      end do
      if (.not. logical_factor) then
         if (f%regularize_enable) then
            sgn = f%dsigns(k)
            if (d(k)*sgn < f%regularize_eps) then
               d(k) = f%regularize_delta*sgn
               f%regularize_count = f%regularize_count + 1
            end if
         end if
         if (d(k) == 0.0_dp) then
            info = 1
            return
         end if
         if (d(k) > 0.0_dp) f%positive_inertia = f%positive_inertia + 1
         dinv(k) = 1.0_dp/d(k)
      end if
   end do
end associate
end subroutine factor

end module skf_qdldl

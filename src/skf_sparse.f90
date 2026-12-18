!> Compressed sparse column (CSC) matrices: construction from triplets or dense arrays,
!> transposes, stacking, products with vectors (including the symmetric product from an upper
!> triangle) and the scaling / norm utilities used by the Clarabel solver
!> (adapted from Clarabel.rs src/algebra/csc, Apache-2.0).
!> Storage is 1-based: column j holds entries colptr(j):colptr(j+1)-1 of rowval / nzval.
module skf_sparse
use skf_kinds, only: dp
implicit none
private
public :: csc_matrix, csc_from_triplets, csc_from_dense, csc_to_dense, csc_zeros, csc_identity, &
   csc_transpose, csc_vstack, csc_hstack, csc_gemv, csc_gemv_t, csc_matvec, csc_matvec_t, &
   csc_symv_upper, csc_quad_form_upper, csc_to_triu, csc_is_triu, csc_select_rows, &
   csc_lscale, csc_rscale, csc_lrscale, csc_col_norms, csc_col_norms_sym, csc_row_norms, &
   csc_dropzeros, csc_nnz

!> sparse m x n matrix in compressed sparse column form (1-based indices)
type :: csc_matrix
   integer :: m = 0                       !< number of rows
   integer :: n = 0                       !< number of columns
   integer, allocatable :: colptr(:)      !< column pointers, size n+1, colptr(1) = 1
   integer, allocatable :: rowval(:)      !< row indices of the stored entries
   real(kind=dp), allocatable :: nzval(:) !< values of the stored entries
end type csc_matrix

contains

!> number of stored entries
pure integer function csc_nnz(a)
type(csc_matrix), intent(in) :: a
if (allocated(a%colptr)) then
   csc_nnz = a%colptr(a%n + 1) - 1
else
   csc_nnz = 0
end if
end function csc_nnz

!> m x n matrix with no stored entries
function csc_zeros(m, n) result(a)
integer, intent(in) :: m, n
type(csc_matrix) :: a
a%m = m
a%n = n
allocate (a%colptr(n + 1), a%rowval(0), a%nzval(0))
a%colptr = 1
end function csc_zeros

!> n x n identity (optionally scaled by c)
function csc_identity(n, c) result(a)
integer, intent(in) :: n
real(kind=dp), intent(in), optional :: c
type(csc_matrix) :: a
integer :: j
a%m = n
a%n = n
allocate (a%colptr(n + 1), a%rowval(n), a%nzval(n))
a%colptr = [(j, j=1, n + 1)]
a%rowval = [(j, j=1, n)]
a%nzval = 1.0_dp
if (present(c)) a%nzval = c
end function csc_identity

!> build an m x n matrix from triplets (rows(k), cols(k), vals(k)); duplicates are summed and
!> rows are sorted within each column.  Explicit zeros are kept (as structural entries).
function csc_from_triplets(m, n, rows, cols, vals) result(a)
integer, intent(in) :: m, n
integer, intent(in) :: rows(:), cols(:)
real(kind=dp), intent(in) :: vals(:)
type(csc_matrix) :: a
integer, allocatable :: rptr(:), rcol(:), cnt(:), last(:)
real(kind=dp), allocatable :: rval(:)
integer :: k, nt, i, j, p, q
nt = size(rows)
if (size(cols) /= nt .or. size(vals) /= nt) error stop 'csc_from_triplets: size mismatch'
do k = 1, nt
   if (rows(k) < 1 .or. rows(k) > m .or. cols(k) < 1 .or. cols(k) > n) &
      error stop 'csc_from_triplets: index out of range'
end do
! row-compressed form first (stable in the triplet order)
allocate (rptr(m + 1), rcol(nt), rval(nt), cnt(max(m, n) + 1))
cnt = 0
do k = 1, nt
   cnt(rows(k)) = cnt(rows(k)) + 1
end do
rptr(1) = 1
do i = 1, m
   rptr(i + 1) = rptr(i) + cnt(i)
end do
cnt(1:m) = rptr(1:m)
do k = 1, nt
   i = rows(k)
   rcol(cnt(i)) = cols(k)
   rval(cnt(i)) = vals(k)
   cnt(i) = cnt(i) + 1
end do
! sum duplicates within each row (marker of the last position of column j in this row)
allocate (last(n))
last = 0
q = 0
do i = 1, m
   p = q + 1
   do k = rptr(i), rptr(i + 1) - 1
      j = rcol(k)
      if (last(j) >= p) then
         rval(last(j)) = rval(last(j)) + rval(k)
      else
         q = q + 1
         rcol(q) = j
         rval(q) = rval(k)
         last(j) = q
      end if
   end do
   rptr(i) = p
end do
rptr(m + 1) = q + 1
! transpose the row form: gives sorted rows within columns
a%m = m
a%n = n
allocate (a%colptr(n + 1), a%rowval(q), a%nzval(q))
cnt(1:n) = 0
do k = 1, q
   cnt(rcol(k)) = cnt(rcol(k)) + 1
end do
a%colptr(1) = 1
do j = 1, n
   a%colptr(j + 1) = a%colptr(j) + cnt(j)
end do
cnt(1:n) = a%colptr(1:n)
do i = 1, m
   do k = rptr(i), rptr(i + 1) - 1
      j = rcol(k)
      a%rowval(cnt(j)) = i
      a%nzval(cnt(j)) = rval(k)
      cnt(j) = cnt(j) + 1
   end do
end do
end function csc_from_triplets

!> sparse copy of a dense matrix, keeping the nonzero entries (all entries if keep_zeros)
function csc_from_dense(d, keep_zeros) result(a)
real(kind=dp), intent(in) :: d(:, :)
logical, intent(in), optional :: keep_zeros
type(csc_matrix) :: a
logical :: keep
integer :: i, j, k
keep = .false.
if (present(keep_zeros)) keep = keep_zeros
a%m = size(d, 1)
a%n = size(d, 2)
allocate (a%colptr(a%n + 1))
if (keep) then
   k = size(d)
else
   k = count(d /= 0.0_dp)
end if
allocate (a%rowval(k), a%nzval(k))
k = 0
a%colptr(1) = 1
do j = 1, a%n
   do i = 1, a%m
      if (keep .or. d(i, j) /= 0.0_dp) then
         k = k + 1
         a%rowval(k) = i
         a%nzval(k) = d(i, j)
      end if
   end do
   a%colptr(j + 1) = k + 1
end do
end function csc_from_dense

!> dense copy
function csc_to_dense(a) result(d)
type(csc_matrix), intent(in) :: a
real(kind=dp), allocatable :: d(:, :)
integer :: j, k
allocate (d(a%m, a%n))
d = 0.0_dp
do j = 1, a%n
   do k = a%colptr(j), a%colptr(j + 1) - 1
      d(a%rowval(k), j) = d(a%rowval(k), j) + a%nzval(k)
   end do
end do
end function csc_to_dense

!> transpose (rows sorted within columns if those of a are)
function csc_transpose(a) result(t)
type(csc_matrix), intent(in) :: a
type(csc_matrix) :: t
integer, allocatable :: cnt(:)
integer :: i, j, k, nz
nz = csc_nnz(a)
t%m = a%n
t%n = a%m
allocate (t%colptr(a%m + 1), t%rowval(nz), t%nzval(nz), cnt(a%m))
cnt = 0
do k = 1, nz
   cnt(a%rowval(k)) = cnt(a%rowval(k)) + 1
end do
t%colptr(1) = 1
do i = 1, a%m
   t%colptr(i + 1) = t%colptr(i) + cnt(i)
end do
cnt = t%colptr(1:a%m)
do j = 1, a%n
   do k = a%colptr(j), a%colptr(j + 1) - 1
      i = a%rowval(k)
      t%rowval(cnt(i)) = j
      t%nzval(cnt(i)) = a%nzval(k)
      cnt(i) = cnt(i) + 1
   end do
end do
end function csc_transpose

!> [a; b] (same number of columns)
function csc_vstack(a, b) result(c)
type(csc_matrix), intent(in) :: a, b
type(csc_matrix) :: c
integer :: j, k, na, nb
if (a%n /= b%n) error stop 'csc_vstack: column counts differ'
c%m = a%m + b%m
c%n = a%n
allocate (c%colptr(c%n + 1), c%rowval(csc_nnz(a) + csc_nnz(b)), c%nzval(csc_nnz(a) + csc_nnz(b)))
k = 0
c%colptr(1) = 1
do j = 1, c%n
   na = a%colptr(j + 1) - a%colptr(j)
   nb = b%colptr(j + 1) - b%colptr(j)
   c%rowval(k + 1:k + na) = a%rowval(a%colptr(j):a%colptr(j + 1) - 1)
   c%nzval(k + 1:k + na) = a%nzval(a%colptr(j):a%colptr(j + 1) - 1)
   k = k + na
   c%rowval(k + 1:k + nb) = b%rowval(b%colptr(j):b%colptr(j + 1) - 1) + a%m
   c%nzval(k + 1:k + nb) = b%nzval(b%colptr(j):b%colptr(j + 1) - 1)
   k = k + nb
   c%colptr(j + 1) = k + 1
end do
end function csc_vstack

!> [a, b] (same number of rows)
function csc_hstack(a, b) result(c)
type(csc_matrix), intent(in) :: a, b
type(csc_matrix) :: c
integer :: na
if (a%m /= b%m) error stop 'csc_hstack: row counts differ'
na = csc_nnz(a)
c%m = a%m
c%n = a%n + b%n
c%colptr = [a%colptr(1:a%n), b%colptr + na]
c%rowval = [a%rowval(1:na), b%rowval(1:csc_nnz(b))]
c%nzval = [a%nzval(1:na), b%nzval(1:csc_nnz(b))]
end function csc_hstack

!> y = alpha*A*x + beta*y
subroutine csc_gemv(a, x, y, alpha, beta)
type(csc_matrix), intent(in) :: a
real(kind=dp), intent(in) :: x(:)
real(kind=dp), intent(inout) :: y(:)
real(kind=dp), intent(in) :: alpha, beta
integer :: j, k
real(kind=dp) :: xj
if (beta == 0.0_dp) then
   y = 0.0_dp
else if (beta /= 1.0_dp) then
   y = beta*y
end if
if (alpha == 0.0_dp) return
do j = 1, a%n
   xj = x(j)
   if (alpha == 1.0_dp) then
      do k = a%colptr(j), a%colptr(j + 1) - 1
         y(a%rowval(k)) = y(a%rowval(k)) + a%nzval(k)*xj
      end do
   else if (alpha == -1.0_dp) then
      do k = a%colptr(j), a%colptr(j + 1) - 1
         y(a%rowval(k)) = y(a%rowval(k)) - a%nzval(k)*xj
      end do
   else
      do k = a%colptr(j), a%colptr(j + 1) - 1
         y(a%rowval(k)) = y(a%rowval(k)) + alpha*a%nzval(k)*xj
      end do
   end if
end do
end subroutine csc_gemv

!> y = alpha*A'*x + beta*y
subroutine csc_gemv_t(a, x, y, alpha, beta)
type(csc_matrix), intent(in) :: a
real(kind=dp), intent(in) :: x(:)
real(kind=dp), intent(inout) :: y(:)
real(kind=dp), intent(in) :: alpha, beta
integer :: j, k
real(kind=dp) :: s
if (beta == 0.0_dp) then
   y = 0.0_dp
else if (beta /= 1.0_dp) then
   y = beta*y
end if
if (alpha == 0.0_dp) return
do j = 1, a%n
   s = 0.0_dp
   do k = a%colptr(j), a%colptr(j + 1) - 1
      s = s + a%nzval(k)*x(a%rowval(k))
   end do
   if (alpha == 1.0_dp) then
      y(j) = y(j) + s
   else if (alpha == -1.0_dp) then
      y(j) = y(j) - s
   else
      y(j) = y(j) + alpha*s
   end if
end do
end subroutine csc_gemv_t

!> A*x
function csc_matvec(a, x) result(y)
type(csc_matrix), intent(in) :: a
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: y(a%m)
call csc_gemv(a, x, y, 1.0_dp, 0.0_dp)
end function csc_matvec

!> A'*x
function csc_matvec_t(a, x) result(y)
type(csc_matrix), intent(in) :: a
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: y(a%n)
call csc_gemv_t(a, x, y, 1.0_dp, 0.0_dp)
end function csc_matvec_t

!> y = alpha*S*x + beta*y with S the symmetric matrix whose upper triangle is stored in a
!> (entries below the diagonal must not be present)
subroutine csc_symv_upper(a, x, y, alpha, beta)
type(csc_matrix), intent(in) :: a
real(kind=dp), intent(in) :: x(:)
real(kind=dp), intent(inout) :: y(:)
real(kind=dp), intent(in) :: alpha, beta
integer :: j, k, i
real(kind=dp) :: xj
y = beta*y
do j = 1, a%n
   xj = x(j)
   do k = a%colptr(j), a%colptr(j + 1) - 1
      i = a%rowval(k)
      y(i) = y(i) + alpha*a%nzval(k)*xj
      if (i /= j) y(j) = y(j) + alpha*a%nzval(k)*x(i)
   end do
end do
end subroutine csc_symv_upper

!> y'*S*x with S symmetric stored as its upper triangle in a
pure function csc_quad_form_upper(a, y, x) result(out)
type(csc_matrix), intent(in) :: a
real(kind=dp), intent(in) :: y(:), x(:)
real(kind=dp) :: out, tmp1, tmp2
integer :: j, k, i
out = 0.0_dp
do j = 1, a%n
   tmp1 = 0.0_dp
   tmp2 = 0.0_dp
   do k = a%colptr(j), a%colptr(j + 1) - 1
      i = a%rowval(k)
      if (i < j) then
         tmp1 = tmp1 + a%nzval(k)*x(i)
         tmp2 = tmp2 + a%nzval(k)*y(i)
      else if (i == j) then
         out = out + a%nzval(k)*x(j)*y(j)
      end if
   end do
   out = out + tmp1*y(j) + tmp2*x(j)
end do
end function csc_quad_form_upper

!> true if no entry lies below the diagonal
pure logical function csc_is_triu(a)
type(csc_matrix), intent(in) :: a
integer :: j, k
csc_is_triu = .true.
do j = 1, a%n
   do k = a%colptr(j), a%colptr(j + 1) - 1
      if (a%rowval(k) > j) then
         csc_is_triu = .false.
         return
      end if
   end do
end do
end function csc_is_triu

!> upper triangle (on and above the diagonal) of a square matrix
function csc_to_triu(a) result(t)
type(csc_matrix), intent(in) :: a
type(csc_matrix) :: t
integer :: j, k, q
t%m = a%m
t%n = a%n
allocate (t%colptr(a%n + 1))
q = 0
do j = 1, a%n
   q = q + count(a%rowval(a%colptr(j):a%colptr(j + 1) - 1) <= j)
end do
allocate (t%rowval(q), t%nzval(q))
q = 0
t%colptr(1) = 1
do j = 1, a%n
   do k = a%colptr(j), a%colptr(j + 1) - 1
      if (a%rowval(k) <= j) then
         q = q + 1
         t%rowval(q) = a%rowval(k)
         t%nzval(q) = a%nzval(k)
      end if
   end do
   t%colptr(j + 1) = q + 1
end do
end function csc_to_triu

!> rows of a for which keep is true
function csc_select_rows(a, keep) result(t)
type(csc_matrix), intent(in) :: a
logical, intent(in) :: keep(:)
type(csc_matrix) :: t
integer, allocatable :: newrow(:)
integer :: i, j, k, q
allocate (newrow(a%m))
q = 0
do i = 1, a%m
   if (keep(i)) then
      q = q + 1
      newrow(i) = q
   else
      newrow(i) = 0
   end if
end do
t%m = q
t%n = a%n
allocate (t%colptr(a%n + 1))
q = 0
do k = 1, csc_nnz(a)
   if (keep(a%rowval(k))) q = q + 1
end do
allocate (t%rowval(q), t%nzval(q))
q = 0
t%colptr(1) = 1
do j = 1, a%n
   do k = a%colptr(j), a%colptr(j + 1) - 1
      if (keep(a%rowval(k))) then
         q = q + 1
         t%rowval(q) = newrow(a%rowval(k))
         t%nzval(q) = a%nzval(k)
      end if
   end do
   t%colptr(j + 1) = q + 1
end do
end function csc_select_rows

!> remove stored entries equal to zero; returns the number removed
subroutine csc_dropzeros(a, ndropped)
type(csc_matrix), intent(inout) :: a
integer, intent(out), optional :: ndropped
integer :: j, k, q, first
q = 0
first = 1
do j = 1, a%n
   do k = first, a%colptr(j + 1) - 1
      if (a%nzval(k) /= 0.0_dp) then
         q = q + 1
         a%rowval(q) = a%rowval(k)
         a%nzval(q) = a%nzval(k)
      end if
   end do
   first = a%colptr(j + 1)
   a%colptr(j + 1) = q + 1
end do
if (present(ndropped)) ndropped = size(a%nzval) - q
a%rowval = a%rowval(1:q)
a%nzval = a%nzval(1:q)
end subroutine csc_dropzeros

!> A = diag(l)*A
subroutine csc_lscale(a, l)
type(csc_matrix), intent(inout) :: a
real(kind=dp), intent(in) :: l(:)
integer :: k
do k = 1, csc_nnz(a)
   a%nzval(k) = a%nzval(k)*l(a%rowval(k))
end do
end subroutine csc_lscale

!> A = A*diag(r)
subroutine csc_rscale(a, r)
type(csc_matrix), intent(inout) :: a
real(kind=dp), intent(in) :: r(:)
integer :: j, k
do j = 1, a%n
   do k = a%colptr(j), a%colptr(j + 1) - 1
      a%nzval(k) = a%nzval(k)*r(j)
   end do
end do
end subroutine csc_rscale

!> A = diag(l)*A*diag(r)
subroutine csc_lrscale(a, l, r)
type(csc_matrix), intent(inout) :: a
real(kind=dp), intent(in) :: l(:), r(:)
integer :: j, k
do j = 1, a%n
   do k = a%colptr(j), a%colptr(j + 1) - 1
      a%nzval(k) = a%nzval(k)*(l(a%rowval(k))*r(j))
   end do
end do
end subroutine csc_lrscale

!> column infinity norms; accumulated into norms when reset is .false.
subroutine csc_col_norms(a, norms, reset)
type(csc_matrix), intent(in) :: a
real(kind=dp), intent(inout) :: norms(:)
logical, intent(in), optional :: reset
integer :: j, k
if (present(reset)) then
   if (reset) norms = 0.0_dp
else
   norms = 0.0_dp
end if
do j = 1, a%n
   do k = a%colptr(j), a%colptr(j + 1) - 1
      norms(j) = max(norms(j), abs(a%nzval(k)))
   end do
end do
end subroutine csc_col_norms

!> column infinity norms of the symmetric matrix stored as a triangle in a
subroutine csc_col_norms_sym(a, norms)
type(csc_matrix), intent(in) :: a
real(kind=dp), intent(inout) :: norms(:)
integer :: j, k, i
real(kind=dp) :: t
norms = 0.0_dp
do j = 1, a%n
   do k = a%colptr(j), a%colptr(j + 1) - 1
      t = abs(a%nzval(k))
      i = a%rowval(k)
      norms(j) = max(norms(j), t)
      norms(i) = max(norms(i), t)
   end do
end do
end subroutine csc_col_norms_sym

!> row infinity norms
subroutine csc_row_norms(a, norms)
type(csc_matrix), intent(in) :: a
real(kind=dp), intent(inout) :: norms(:)
integer :: k
norms = 0.0_dp
do k = 1, csc_nnz(a)
   norms(a%rowval(k)) = max(norms(a%rowval(k)), abs(a%nzval(k)))
end do
end subroutine csc_row_norms

end module skf_sparse

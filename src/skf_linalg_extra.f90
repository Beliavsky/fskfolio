!> Extra dense linear algebra and sorting used by the moments and stats modules, written
!> without LAPACK: triangular solves, symmetric pseudo-inverse (scipy.linalg.pinvh),
!> log-determinant (sklearn fast_logdet), the symmetric-definite generalized eigenproblem
!> (scipy.linalg.eigh(a, b)), stable argsort and percentiles (numpy.percentile, linear).
module skf_linalg_extra
use skf_kinds, only: dp, neg_inf
use skf_linalg, only: cholesky, eigh
implicit none
private
public :: solve_lower, solve_upper, pinvh, logdet, eigvalsh, eigh_desc, generalized_eigh, &
   argsort, sort_values, percentile, linspace, logspace

interface solve_lower
   module procedure solve_lower_vec, solve_lower_mat
end interface solve_lower

interface solve_upper
   module procedure solve_upper_vec, solve_upper_mat
end interface solve_upper

contains

!> solve l x = b for lower triangular l (forward substitution)
pure function solve_lower_vec(l, b) result(x)
real(kind=dp), intent(in) :: l(:, :), b(:)
real(kind=dp) :: x(size(b))
integer :: i
do i = 1, size(b)
   x(i) = (b(i) - dot_product(l(i, 1:i - 1), x(1:i - 1)))/l(i, i)
end do
end function solve_lower_vec

!> solve l x = b for lower triangular l and several right-hand sides
pure function solve_lower_mat(l, b) result(x)
real(kind=dp), intent(in) :: l(:, :), b(:, :)
real(kind=dp) :: x(size(b, 1), size(b, 2))
integer :: j
do j = 1, size(b, 2)
   x(:, j) = solve_lower_vec(l, b(:, j))
end do
end function solve_lower_mat

!> solve u x = b for upper triangular u (back substitution)
pure function solve_upper_vec(u, b) result(x)
real(kind=dp), intent(in) :: u(:, :), b(:)
real(kind=dp) :: x(size(b))
integer :: i, n
n = size(b)
do i = n, 1, -1
   x(i) = (b(i) - dot_product(u(i, i + 1:n), x(i + 1:n)))/u(i, i)
end do
end function solve_upper_vec

pure function solve_upper_mat(u, b) result(x)
real(kind=dp), intent(in) :: u(:, :), b(:, :)
real(kind=dp) :: x(size(b, 1), size(b, 2))
integer :: j
do j = 1, size(b, 2)
   x(:, j) = solve_upper_vec(u, b(:, j))
end do
end function solve_upper_mat

!> eigenvalues (ascending) of a symmetric matrix, numpy.linalg.eigvalsh
function eigvalsh(a) result(w)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp) :: w(size(a, 1))
real(kind=dp), allocatable :: v(:, :)
allocate (v(size(a, 1), size(a, 1)))
call eigh(a, w, v)
end function eigvalsh

!> eigenvalues in descending order with their eigenvectors (columns of v)
subroutine eigh_desc(a, w, v)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), intent(out) :: w(:), v(:, :)
integer :: n
n = size(a, 1)
call eigh(a, w, v)
w = w(n:1:-1)
v = v(:, n:1:-1)
end subroutine eigh_desc

!> pseudo-inverse of a symmetric matrix, as scipy.linalg.pinvh (default tolerances:
!> eigenvalues with |s| <= n*eps*max|s| are discarded)
function pinvh(a) result(ap)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp) :: ap(size(a, 1), size(a, 1))
real(kind=dp), allocatable :: w(:), v(:, :)
real(kind=dp) :: cutoff
integer :: n, i
n = size(a, 1)
allocate (w(n), v(n, n))
call eigh(a, w, v)
cutoff = n*epsilon(1.0_dp)*maxval(abs(w))
ap = 0.0_dp
do i = 1, n
   if (abs(w(i)) > cutoff) then
      ap = ap + spread(v(:, i), 2, n)*spread(v(:, i), 1, n)/w(i)
   end if
end do
end function pinvh

!> log of the determinant of a square matrix, -inf if the determinant is not positive
!> (sklearn.utils.extmath.fast_logdet), by LU with partial pivoting
function logdet(a) result(ld)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp) :: ld
real(kind=dp), allocatable :: w(:, :), row(:)
real(kind=dp) :: sgn, piv
integer :: n, k, p, i
n = size(a, 1)
w = a
allocate (row(n))
sgn = 1.0_dp
ld = 0.0_dp
do k = 1, n
   p = k - 1 + maxloc(abs(w(k:n, k)), dim=1)
   if (p /= k) then
      row = w(k, :); w(k, :) = w(p, :); w(p, :) = row
      sgn = -sgn
   end if
   piv = w(k, k)
   if (piv == 0.0_dp .or. piv /= piv) then
      ld = neg_inf()
      return
   end if
   if (piv < 0.0_dp) sgn = -sgn
   ld = ld + log(abs(piv))
   do i = k + 1, n
      w(i, k + 1:n) = w(i, k + 1:n) - (w(i, k)/piv)*w(k, k + 1:n)
   end do
end do
if (sgn <= 0.0_dp) ld = neg_inf()
end function logdet

!> symmetric-definite generalized eigenproblem a v = w b v (scipy.linalg.eigh(a, b)):
!> eigenvalues ascending, eigenvectors b-orthonormal (v^T b v = I). ok is false if b is
!> not positive definite.
subroutine generalized_eigh(a, b, w, v, ok)
real(kind=dp), intent(in) :: a(:, :), b(:, :)
real(kind=dp), intent(out) :: w(:), v(:, :)
logical, intent(out) :: ok
real(kind=dp), allocatable :: l(:, :), c(:, :), y(:, :)
integer :: n
n = size(a, 1)
allocate (l(n, n), y(n, n))
call cholesky(b, l, ok)
if (.not. ok) return
! c = l^-1 a l^-T
c = solve_lower_mat(l, a)
c = transpose(solve_lower_mat(l, transpose(c)))
call eigh(0.5_dp*(c + transpose(c)), w, y)
v = solve_upper_mat(transpose(l), y)
end subroutine generalized_eigh

!> stable ascending argsort (merge sort), like numpy.argsort(kind='stable')
function argsort(x) result(idx)
real(kind=dp), intent(in) :: x(:)
integer :: idx(size(x))
integer, allocatable :: tmp(:)
integer :: n, width, lo, mid, hi, i, j, k
n = size(x)
idx = [(i, i=1, n)]
allocate (tmp(n))
width = 1
do while (width < n)
   lo = 1
   do while (lo <= n)
      mid = min(lo + width - 1, n)
      hi = min(lo + 2*width - 1, n)
      i = lo
      j = mid + 1
      k = lo
      do while (i <= mid .and. j <= hi)
         if (x(idx(j)) < x(idx(i))) then
            tmp(k) = idx(j)
            j = j + 1
         else
            tmp(k) = idx(i)
            i = i + 1
         end if
         k = k + 1
      end do
      do while (i <= mid)
         tmp(k) = idx(i)
         i = i + 1
         k = k + 1
      end do
      do while (j <= hi)
         tmp(k) = idx(j)
         j = j + 1
         k = k + 1
      end do
      lo = lo + 2*width
   end do
   idx = tmp
   width = 2*width
end do
end function argsort

!> sorted copy of x (ascending)
function sort_values(x) result(y)
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: y(size(x))
y = x(argsort(x))
end function sort_values

!> numpy.percentile(x, q) with the default linear interpolation, q in [0, 100]
function percentile(x, q) result(p)
real(kind=dp), intent(in) :: x(:)
real(kind=dp), intent(in) :: q
real(kind=dp) :: p
real(kind=dp), allocatable :: s(:)
real(kind=dp) :: pos, t, a, b
integer :: lo, n
n = size(x)
s = sort_values(x)
pos = q/100.0_dp*(n - 1)
lo = floor(pos)
t = pos - lo
lo = lo + 1
if (lo >= n) then
   p = s(n)
   return
end if
a = s(lo)
b = s(lo + 1)
if (t >= 0.5_dp) then
   p = b - (b - a)*(1.0_dp - t)
else
   p = a + (b - a)*t
end if
end function percentile

!> numpy.linspace(a, b, n)
pure function linspace(a, b, n) result(x)
real(kind=dp), intent(in) :: a, b
integer, intent(in) :: n
real(kind=dp) :: x(n)
real(kind=dp) :: step
integer :: i
if (n == 1) then
   x(1) = a
   return
end if
step = (b - a)/(n - 1)
do i = 1, n
   x(i) = a + (i - 1)*step
end do
x(n) = b
end function linspace

!> numpy.logspace(a, b, n) (base 10)
pure function logspace(a, b, n) result(x)
real(kind=dp), intent(in) :: a, b
integer, intent(in) :: n
real(kind=dp) :: x(n)
x = 10.0_dp**linspace(a, b, n)
end function logspace

end module skf_linalg_extra

!> Small dense linear algebra for the PSD cone of the Clarabel solver: Cholesky factorization,
!> symmetric eigenvalues (cyclic Jacobi), SVD (one-sided Jacobi) and the svec <-> matrix maps
!> (translation of the helpers in Clarabel.rs src/algebra/dense, Apache-2.0; the
!> factorizations replace LAPACK potrf / syevr / gesdd).
module skf_clarabel_dense
use skf_kinds, only: dp
implicit none
private
public :: dense_cholesky, dense_eigvals_sym, dense_svd, svec_to_mat, mat_to_svec

real(kind=dp), parameter :: frac_1_sqrt_2 = 0.7071067811865475244_dp

contains

!> lower Cholesky factor l of the symmetric positive definite a (only its lower triangle is
!> read); ok is false if a pivot is not positive
subroutine dense_cholesky(a, l, ok)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), intent(out) :: l(:, :)
logical, intent(out) :: ok
integer :: n, j, k
real(kind=dp) :: t
n = size(a, 1)
l = 0.0_dp
ok = .true.
do j = 1, n
   t = a(j, j)
   do k = 1, j - 1
      t = t - l(j, k)**2
   end do
   if (.not. (t > 0.0_dp)) then
      ok = .false.
      return
   end if
   l(j, j) = sqrt(t)
   do k = j + 1, n
      l(k, j) = (a(k, j) - dot_product(l(k, 1:j - 1), l(j, 1:j - 1)))/l(j, j)
   end do
end do
end subroutine dense_cholesky

!> eigenvalues (ascending) of the symmetric matrix a by the cyclic Jacobi method
subroutine dense_eigvals_sym(a, ev)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), intent(out) :: ev(:)
real(kind=dp), allocatable :: b(:, :)
real(kind=dp) :: off, tot, theta, t, c, s, tau, apq, app, aqq, akp, akq
integer :: n, p, q, k, sweep, i, j
n = size(a, 1)
b = 0.5_dp*(a + transpose(a))
do sweep = 1, 100
   off = 0.0_dp
   tot = 0.0_dp
   do j = 1, n
      do i = 1, n
         if (i /= j) then
            off = off + b(i, j)**2
         else
            tot = tot + b(i, j)**2
         end if
      end do
   end do
   if (off == 0.0_dp .or. off <= tiny(1.0_dp)*(tot + 1.0_dp)) exit
   do p = 1, n - 1
      do q = p + 1, n
         apq = b(p, q)
         if (apq == 0.0_dp) cycle
         app = b(p, p)
         aqq = b(q, q)
         ! negligible off-diagonal entry (as in Numerical Recipes' jacobi)
         if (abs(app) + 100.0_dp*abs(apq) == abs(app) .and. &
             abs(aqq) + 100.0_dp*abs(apq) == abs(aqq)) then
            b(p, q) = 0.0_dp
            b(q, p) = 0.0_dp
            cycle
         end if
         theta = (aqq - app)/(2.0_dp*apq)
         t = sign(1.0_dp, theta)/(abs(theta) + sqrt(theta*theta + 1.0_dp))
         c = 1.0_dp/sqrt(t*t + 1.0_dp)
         s = t*c
         tau = s/(1.0_dp + c)
         b(p, p) = app - t*apq
         b(q, q) = aqq + t*apq
         b(p, q) = 0.0_dp
         b(q, p) = 0.0_dp
         do k = 1, n
            if (k == p .or. k == q) cycle
            akp = b(k, p)
            akq = b(k, q)
            b(k, p) = akp - s*(akq + tau*akp)
            b(k, q) = akq + s*(akp - tau*akq)
            b(p, k) = b(k, p)
            b(q, k) = b(k, q)
         end do
      end do
   end do
end do
do i = 1, n
   ev(i) = b(i, i)
end do
call sort_ascending(ev)
end subroutine dense_eigvals_sym

subroutine sort_ascending(v)
real(kind=dp), intent(inout) :: v(:)
integer :: i, j
real(kind=dp) :: t
do i = 2, size(v)
   t = v(i)
   j = i - 1
   do while (j >= 1)
      if (v(j) <= t) exit
      v(j + 1) = v(j)
      j = j - 1
   end do
   v(j + 1) = t
end do
end subroutine sort_ascending

!> singular value decomposition a = u*diag(s)*v' of the square matrix a by one-sided Jacobi
!> rotations (singular values in descending order)
subroutine dense_svd(a, u, s, v)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), intent(out) :: u(:, :), s(:), v(:, :)
real(kind=dp), allocatable :: w(:, :), tmp(:)
real(kind=dp) :: alpha, beta, gamma, zeta, t, c, sn, conv
integer :: n, i, j, k, sweep, idx(size(a, 2))
logical :: rotated
n = size(a, 2)
w = a
v = 0.0_dp
do i = 1, n
   v(i, i) = 1.0_dp
end do
do sweep = 1, 100
   rotated = .false.
   do i = 1, n - 1
      do j = i + 1, n
         alpha = sum(w(:, i)**2)
         beta = sum(w(:, j)**2)
         gamma = dot_product(w(:, i), w(:, j))
         if (gamma == 0.0_dp) cycle
         conv = abs(gamma)/sqrt(alpha*beta)
         if (conv <= 1.0e-15_dp) cycle
         rotated = .true.
         zeta = (beta - alpha)/(2.0_dp*gamma)
         t = sign(1.0_dp, zeta)/(abs(zeta) + sqrt(1.0_dp + zeta*zeta))
         c = 1.0_dp/sqrt(1.0_dp + t*t)
         sn = c*t
         tmp = w(:, i)
         w(:, i) = c*tmp - sn*w(:, j)
         w(:, j) = sn*tmp + c*w(:, j)
         tmp = v(:, i)
         v(:, i) = c*tmp - sn*v(:, j)
         v(:, j) = sn*tmp + c*v(:, j)
      end do
   end do
   if (.not. rotated) exit
end do
do i = 1, n
   s(i) = sqrt(sum(w(:, i)**2))
end do
! sort descending
do i = 1, n
   idx(i) = i
end do
do i = 2, n
   k = idx(i)
   j = i - 1
   do while (j >= 1)
      if (s(idx(j)) >= s(k)) exit
      idx(j + 1) = idx(j)
      j = j - 1
   end do
   idx(j + 1) = k
end do
s = s(idx)
v = v(:, idx)
w = w(:, idx)
do i = 1, n
   if (s(i) > 0.0_dp) then
      u(:, i) = w(:, i)/s(i)
   else
      u(:, i) = 0.0_dp
      u(i, i) = 1.0_dp
   end if
end do
end subroutine dense_svd

!> symmetric matrix from its scaled upper triangle (off-diagonals scaled by sqrt(2))
subroutine svec_to_mat(m, x)
real(kind=dp), intent(out) :: m(:, :)
real(kind=dp), intent(in) :: x(:)
integer :: row, col, idx
idx = 0
do col = 1, size(m, 2)
   do row = 1, col
      idx = idx + 1
      if (row == col) then
         m(row, col) = x(idx)
      else
         m(row, col) = x(idx)*frac_1_sqrt_2
         m(col, row) = x(idx)*frac_1_sqrt_2
      end if
   end do
end do
end subroutine svec_to_mat

!> scaled upper triangle of the (symmetrized) matrix m
subroutine mat_to_svec(x, m)
real(kind=dp), intent(out) :: x(:)
real(kind=dp), intent(in) :: m(:, :)
integer :: row, col, idx
idx = 0
do col = 1, size(m, 2)
   do row = 1, col
      idx = idx + 1
      if (row == col) then
         x(idx) = m(row, col)
      else
         x(idx) = (m(row, col) + m(col, row))*frac_1_sqrt_2
      end if
   end do
end do
end subroutine mat_to_svec

end module skf_clarabel_dense

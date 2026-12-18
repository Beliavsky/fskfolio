!> Lasso with cross-validated regularization (scikit-learn 1.10 LassoCV, the default linear
!> regressor of skfolio's LoadingMatrixRegression) and ordinary least squares
!> (LinearRegression), for single-output regressions y ~ X b (+ c).
!>
!> Translation of sklearn/linear_model/_coordinate_descent.py (LinearModelCV.fit, enet_path,
!> _path_residuals, _alpha_grid, Lasso.fit) and _cd_fast.pyx (enet_coordinate_descent and
!> enet_coordinate_descent_gram with gap safe screening rules), BSD-3-Clause, Copyright (c)
!> 2007-2026 The scikit-learn developers. As in scikit-learn, the regularization path of each
!> cross-validation fold uses the Gram matrix (n_samples > n_features) and the final refit the
!> residual-based cyclic coordinate descent. Only fit_intercept = .false. is supported for
!> LassoCV (skfolio's default) and the KFold (no shuffle) cross-validation; LinearRegression
!> supports an intercept.
module skf_lasso
use skf_kinds, only: dp, raise_error, skf_value_error, skf_warn
use skf_linalg, only: lstsq
implicit none
private
public :: lasso_cv, linear_regression, coordinate_descent, alpha_grid

type :: lasso_cv
   real(kind=dp) :: eps = 1.0e-3_dp
   integer :: n_alphas = 100
   integer :: cv = 5
   integer :: max_iter = 1000
   real(kind=dp) :: tol = 1.0e-4_dp
   logical :: fit_intercept = .false.
   ! fitted
   real(kind=dp) :: alpha = 0.0_dp                  !< alpha_
   real(kind=dp), allocatable :: alphas(:)          !< alphas_
   real(kind=dp), allocatable :: mse_path(:, :)     !< (n_alphas, cv)
   real(kind=dp), allocatable :: coef(:)
   real(kind=dp) :: intercept = 0.0_dp
   real(kind=dp) :: dual_gap = 0.0_dp
   integer :: n_iter = 0
contains
   procedure :: fit => lcv_fit
end type lasso_cv

type :: linear_regression
   logical :: fit_intercept = .true.
   real(kind=dp), allocatable :: coef(:)
   real(kind=dp) :: intercept = 0.0_dp
contains
   procedure :: fit => lr_fit
end type linear_regression

contains

!> ordinary least squares (minimum-norm solution, intercept from centered data)
subroutine lr_fit(self, x, y)
class(linear_regression), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :), y(:)
real(kind=dp), allocatable :: xc(:, :), xm(:)
real(kind=dp) :: ym
integer :: j
if (self%fit_intercept) then
   xm = sum(x, dim=1)/size(x, 1)
   ym = sum(y)/size(y)
   xc = x
   do j = 1, size(x, 2)
      xc(:, j) = x(:, j) - xm(j)
   end do
   self%coef = lstsq(xc, y - ym)
   self%intercept = ym - sum(xm*self%coef)
else
   self%coef = lstsq(x, y)
   self%intercept = 0.0_dp
end if
end subroutine lr_fit

!> numpy.geomspace(alpha_max, alpha_max*eps, n) as scikit-learn's _alpha_grid (no intercept)
function alpha_grid(x, y, eps, n_alphas) result(alphas)
real(kind=dp), intent(in) :: x(:, :), y(:), eps
integer, intent(in) :: n_alphas
real(kind=dp), allocatable :: alphas(:)
real(kind=dp) :: amax, ls, le, step
integer :: i
amax = maxval(abs(matmul(y, x)))/size(x, 1)
allocate (alphas(n_alphas))
if (amax <= 1.0e-15_dp) then
   alphas = 1.0e-15_dp
   return
end if
ls = log10(amax)
le = log10(amax*eps)
if (n_alphas == 1) then
   alphas(1) = amax
   return
end if
step = (le - ls)/(n_alphas - 1)
do i = 1, n_alphas
   alphas(i) = 10.0_dp**((i - 1)*step + ls)
end do
alphas(n_alphas) = 10.0_dp**le
alphas(1) = amax
alphas(n_alphas) = amax*eps
end function alpha_grid

!> Cyclic coordinate descent for the Lasso min 1/2 |y - X w|^2 + alpha |w|_1 (alpha already
!> multiplied by n_samples), warm-started from w, with the duality gap stopping rule
!> (tol |y|^2) and gap safe screening of scikit-learn's _cd_fast. With gram (Q = X'X,
!> q = X'y, qw = Q w kept up to date between calls) the Gram version is used, otherwise the
!> residual version on x.
subroutine coordinate_descent(w, alpha, y, max_iter, tol, gap, n_iter, x, q_mat, q_vec, qw)
real(kind=dp), intent(inout) :: w(:)
real(kind=dp), intent(in) :: alpha, y(:)
integer, intent(in) :: max_iter
real(kind=dp), intent(in) :: tol
real(kind=dp), intent(out) :: gap
integer, intent(out) :: n_iter
real(kind=dp), intent(in), optional :: x(:, :), q_mat(:, :), q_vec(:)
real(kind=dp), intent(inout), optional :: qw(:)
real(kind=dp), parameter :: deps = epsilon(1.0_dp)
real(kind=dp), allocatable :: r(:), norm2(:), xta(:)
integer, allocatable :: active(:)
logical, allocatable :: excluded(:)
logical :: use_gram, screening
real(kind=dp) :: y_norm2, tol_s, d_w_tol, dual_norm, radius, w_max, d_w_max, w_j, tmp, d_j, &
   xj_theta
integer :: nf, n_active, it, f, j
use_gram = present(q_mat)
nf = size(w)
allocate (xta(nf), excluded(nf), active(nf))
if (use_gram) then
   norm2 = [(q_mat(j, j), j=1, nf)]
else
   norm2 = sum(x**2, dim=1)
   r = y - matmul(x, w)
end if
screening = alpha /= 0.0_dp
y_norm2 = sum(y*y)
d_w_tol = tol
tol_s = tol*y_norm2
n_iter = 0
call compute_gap(.false.)
if (use_gram) then
   if (gap >= 0.0_dp .and. gap <= tol_s) return
else
   if (gap <= tol_s) return
end if
n_active = nf
active = [(j, j=1, nf)]
excluded = .false.
if (screening) then
   radius = sqrt(2.0_dp*(abs(gap) + 4.0_dp*deps*y_norm2))/alpha
   n_active = 0
   do j = 1, nf
      if (norm2(j) == 0.0_dp) then
         w(j) = 0.0_dp
         excluded(j) = .true.
         cycle
      end if
      call screen(j)
   end do
end if
do it = 0, max_iter - 1
   w_max = 0.0_dp
   d_w_max = 0.0_dp
   do f = 1, n_active
      j = active(f)
      if (norm2(j) == 0.0_dp) cycle
      w_j = w(j)
      if (use_gram) then
         tmp = q_vec(j) - qw(j) + w_j*q_mat(j, j)
      else
         tmp = sum(x(:, j)*r) + w_j*norm2(j)
      end if
      w(j) = sign(1.0_dp, tmp)*max(abs(tmp) - alpha, 0.0_dp)/norm2(j)
      if (tmp == 0.0_dp) w(j) = 0.0_dp
      if (w(j) /= w_j) then
         if (use_gram) then
            qw = qw + (w(j) - w_j)*q_mat(j, :)
         else
            r = r + (w_j - w(j))*x(:, j)
         end if
      end if
      d_w_max = max(d_w_max, abs(w(j) - w_j))
      w_max = max(w_max, abs(w(j)))
   end do
   n_iter = it + 1
   if (w_max == 0.0_dp .or. d_w_max/w_max <= d_w_tol .or. it == max_iter - 1 .or. &
      n_active <= 1) then
      call compute_gap(.true.)
      if (gap <= tol_s) exit
      if (screening) then
         radius = sqrt(2.0_dp*(abs(gap) + 4.0_dp*deps*y_norm2))/alpha
         n_active = 0
         do j = 1, nf
            if (excluded(j)) cycle
            call screen(j)
         end do
      end if
   end if
end do
contains
subroutine screen(jj)
integer, intent(in) :: jj
xj_theta = xta(jj)/max(alpha, dual_norm)
d_j = (1.0_dp - abs(xj_theta))/sqrt(norm2(jj))
if (d_j <= radius) then
   n_active = n_active + 1
   active(n_active) = jj
   excluded(jj) = .false.
else
   if (w(jj) /= 0.0_dp) then
      if (use_gram) then
         qw = qw - w(jj)*q_mat(jj, :)
      else
         r = r + w(jj)*x(:, jj)
      end if
      w(jj) = 0.0_dp
   end if
   excluded(jj) = .true.
end if
end subroutine screen
subroutine compute_gap(smaller_eps)
logical, intent(in) :: smaller_eps
real(kind=dp) :: r_norm2, ry, primal, dual, scale, qdw
if (use_gram) then
   qdw = sum(w*q_vec)
   r_norm2 = y_norm2 + sum(w*qw) - 2.0_dp*qdw
   ry = y_norm2 - qdw
   xta = q_vec - qw
else
   r_norm2 = sum(r*r)
   ry = sum(r*y)
   xta = matmul(r, x)
end if
dual_norm = maxval(abs(xta))
primal = 0.5_dp*r_norm2 + alpha*sum(abs(w))
if (dual_norm > alpha) then
   scale = alpha/dual_norm
else
   scale = 1.0_dp
end if
dual = -0.5_dp*scale**2*r_norm2 + scale*ry
gap = primal - dual
if (smaller_eps .and. abs(gap) <= 2.0_dp*deps*primal) gap = 0.0_dp
end subroutine compute_gap
end subroutine coordinate_descent

!> LassoCV fit: K-fold (no shuffle) mean squared errors on the alpha grid of the full data,
!> best alpha (first minimum), then a Lasso refit on all data
subroutine lcv_fit(self, x, y)
class(lasso_cv), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :), y(:)
real(kind=dp), allocatable :: xtr(:, :), ytr(:), q(:, :), qv(:), qw(:), w(:), mse(:)
logical, allocatable :: test(:)
integer, allocatable :: tr(:), te(:)
integer :: n, nf, k, start, fold_size, i, a, n_iter
real(kind=dp) :: gap
if (self%fit_intercept) call raise_error(skf_value_error, &
   'lasso_cv supports only fit_intercept = .false.')
n = size(x, 1)
nf = size(x, 2)
self%alphas = alpha_grid(x, y, self%eps, self%n_alphas)
allocate (self%mse_path(self%n_alphas, self%cv), test(n))
start = 0
do k = 1, self%cv
   fold_size = n/self%cv
   if (k <= mod(n, self%cv)) fold_size = fold_size + 1
   test = .false.
   test(start + 1:start + fold_size) = .true.
   start = start + fold_size
   tr = pack([(i, i=1, n)], .not. test)
   te = pack([(i, i=1, n)], test)
   xtr = x(tr, :)
   ytr = y(tr)
   allocate (w(nf))
   w = 0.0_dp
   if (size(tr) > nf) then
      q = matmul(transpose(xtr), xtr)
      qv = matmul(ytr, xtr)
      qw = matmul(q, w)
   end if
   do a = 1, self%n_alphas
      if (size(tr) > nf) then
         call coordinate_descent(w, self%alphas(a)*size(tr), ytr, self%max_iter, self%tol, &
            gap, n_iter, q_mat=q, q_vec=qv, qw=qw)
      else
         call coordinate_descent(w, self%alphas(a)*size(tr), ytr, self%max_iter, self%tol, &
            gap, n_iter, x=xtr)
      end if
      self%mse_path(a, k) = sum((matmul(x(te, :), w) - y(te))**2)/size(te)
   end do
   deallocate (w)
end do
mse = sum(self%mse_path, dim=2)/self%cv
self%alpha = self%alphas(minloc(mse, dim=1))
allocate (self%coef(nf))
self%coef = 0.0_dp
call coordinate_descent(self%coef, self%alpha*n, y, self%max_iter, self%tol, self%dual_gap, &
   self%n_iter, x=x)
self%dual_gap = self%dual_gap/n
self%intercept = 0.0_dp
end subroutine lcv_fit

end module skf_lasso

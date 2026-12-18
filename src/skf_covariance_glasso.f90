!> Translation of skfolio/moments/covariance/_graphical_lasso_cv.py, which wraps
!> scikit-learn's GraphicalLassoCV: the algorithm is translated from scikit-learn 1.10
!> sklearn/covariance/_graph_lasso.py and the Gram coordinate descent
!> enet_coordinate_descent_gram of sklearn/linear_model/_cd_fast.pyx (with gap safe
!> screening), with KFold (no shuffle) cross-validation (BSD-3-Clause).
!> Only mode = 'cd' is translated (the 'lars' mode needs lars_path_gram).
module skf_covariance_glasso
use skf_kinds, only: dp, nan, neg_inf, is_finite, raise_error, skf_warn, skf_ok, &
   skf_value_error, skf_not_implemented
use skf_linalg, only: inverse
use skf_linalg_extra, only: logdet, pinvh, logspace, argsort
use skf_stats, only: failed
use skf_moments_base, only: base_covariance_estimator
use skf_covariance, only: empirical_covariance_matrix
implicit none
private
public :: graphical_lasso_cv, graphical_lasso, enet_coordinate_descent_gram, &
   glasso_log_likelihood, kfold_test_bounds

!> GraphicalLassoCV: sparse inverse covariance with the l1 penalty chosen by
!> cross-validation over a refined grid of alphas (n_alphas values, or the explicit grid
!> alphas if allocated)
type, extends(base_covariance_estimator) :: graphical_lasso_cv
   real(kind=dp), allocatable :: alphas(:)  !< explicit grid (then n_refinements is 1)
   integer :: n_alphas = 4
   integer :: n_refinements = 4
   integer :: cv = 5                        !< number of KFold splits (None = 5)
   real(kind=dp) :: tol = 1.0e-4_dp
   real(kind=dp) :: enet_tol = 1.0e-4_dp
   integer :: max_iter = 100
   character(len=8) :: mode = 'cd'
   real(kind=dp) :: eps = epsilon(1.0_dp)
   logical :: assume_centered = .false.
   ! fitted attributes
   real(kind=dp) :: alpha = 0.0_dp                 !< selected penalty
   real(kind=dp), allocatable :: precision(:, :)   !< estimated sparse precision
   real(kind=dp), allocatable :: costs(:, :)       !< (n_iter, 2): objective and dual gap
   integer :: n_iter = 0
   real(kind=dp), allocatable :: cv_alphas(:)          !< cv_results_['alphas'] (with 0 last)
   real(kind=dp), allocatable :: cv_split_scores(:, :) !< (n_alphas_total, n_splits)
   real(kind=dp), allocatable :: cv_mean_test_score(:), cv_std_test_score(:)
contains
   procedure :: fit => glasso_cv_fit
end type graphical_lasso_cv

contains

!> Gaussian log-likelihood of an empirical covariance under a precision matrix
real(kind=dp) function glasso_log_likelihood(emp_cov, precision) result(ll)
real(kind=dp), intent(in) :: emp_cov(:, :), precision(:, :)
integer :: p
p = size(precision, 1)
ll = (-sum(emp_cov*precision) + logdet(precision) - p*log(2.0_dp*acos(-1.0_dp)))/2.0_dp
end function glasso_log_likelihood

real(kind=dp) function l1_offdiag(a) result(s)
real(kind=dp), intent(in) :: a(:, :)
integer :: i
s = sum(abs(a))
do i = 1, size(a, 1)
   s = s - abs(a(i, i))
end do
end function l1_offdiag

!> coordinate descent for (1/2) w^T Q w - q^T w + alpha |w|_1 + (beta/2) |w|^2 with gap safe
!> screening (cyclic, not positive), as sklearn's enet_coordinate_descent_gram
subroutine enet_coordinate_descent_gram(w, alpha, beta, q_mat, q, y, max_iter, tol, gap, &
   n_iter, do_screening)
real(kind=dp), intent(inout) :: w(:)
real(kind=dp), intent(in) :: alpha, beta, q_mat(:, :), q(:), y(:)
integer, intent(in) :: max_iter
real(kind=dp), intent(in) :: tol
real(kind=dp), intent(out) :: gap
integer, intent(out) :: n_iter
logical, intent(in), optional :: do_screening
real(kind=dp), allocatable :: qw(:), xta(:)
integer, allocatable :: active_set(:)
logical, allocatable :: excluded(:)
real(kind=dp) :: y_norm2, tol2, dual_norm, radius, xj_theta, d_j, tmp, w_j, d_w_max, w_max, &
   d_w_j, d_w_tol
integer :: n, j, f_iter, n_active, it
logical :: screening
n = size(w)
screening = .true.
if (present(do_screening)) screening = do_screening
if (alpha == 0.0_dp) screening = .false.
allocate (xta(n), active_set(n), excluded(n))
excluded = .false.
y_norm2 = dot_product(y, y)
qw = matmul(q_mat, w)
d_w_tol = tol
tol2 = tol*y_norm2
n_active = n
active_set = [(j, j=1, n)]
call gap_enet_gram(.false.)
n_iter = 0
if (0.0_dp <= gap .and. gap <= tol2) return
if (screening) call screen(.true.)
do it = 1, max_iter
   n_iter = it
   w_max = 0.0_dp
   d_w_max = 0.0_dp
   do f_iter = 1, n_active
      j = active_set(f_iter)
      if (q_mat(j, j) == 0.0_dp) cycle
      w_j = w(j)
      tmp = q(j) - qw(j) + w_j*q_mat(j, j)
      w(j) = fsign(tmp)*max(abs(tmp) - alpha, 0.0_dp)/(q_mat(j, j) + beta)
      if (w(j) /= w_j) qw = qw + (w(j) - w_j)*q_mat(j, :)
      d_w_j = abs(w(j) - w_j)
      if (d_w_j > d_w_max) d_w_max = d_w_j
      if (abs(w(j)) > w_max) w_max = abs(w(j))
   end do
   if (w_max == 0.0_dp .or. d_w_max/w_max <= d_w_tol .or. it == max_iter .or. &
       n_active <= 1) then
      call gap_enet_gram(.true.)
      if (gap <= tol2) exit
      if (screening) call screen(.false.)
   end if
end do
contains
pure real(kind=dp) function fsign(f)
real(kind=dp), intent(in) :: f
if (f == 0.0_dp) then
   fsign = 0.0_dp
else if (f > 0.0_dp) then
   fsign = 1.0_dp
else
   fsign = -1.0_dp
end if
end function fsign

subroutine gap_enet_gram(gap_smaller_eps)
logical, intent(in) :: gap_smaller_eps
real(kind=dp) :: w_l2, q_dot_w, wqw, r_norm2, ry, w_l1, primal, dual, scale
w_l2 = 0.0_dp
if (beta > 0.0_dp) w_l2 = dot_product(w, w)
q_dot_w = dot_product(w, q)
wqw = dot_product(w, qw)
r_norm2 = y_norm2 + wqw - 2.0_dp*q_dot_w
ry = y_norm2 - q_dot_w
if (alpha == 0.0_dp) then
   xta = q - qw
   dual_norm = dot_product(xta, xta)
   if (beta == 0.0_dp) then
      gap = dual_norm
      return
   end if
   primal = 0.5_dp*(r_norm2 + beta*w_l2)
   dual = -0.5_dp*r_norm2 + ry - 1.0_dp/(2.0_dp*beta)*dual_norm
   gap = primal - dual
   if (gap_smaller_eps .and. abs(gap) <= 2.0_dp*epsilon(1.0_dp)*primal) gap = 0.0_dp
   return
end if
xta = q - qw - beta*w
dual_norm = maxval(abs(xta))
w_l1 = sum(abs(w))
primal = 0.5_dp*(r_norm2 + beta*w_l2) + alpha*w_l1
if (dual_norm > alpha) then
   scale = alpha/dual_norm
else
   scale = 1.0_dp
end if
dual = -0.5_dp*scale**2*(r_norm2 + beta*w_l2) + scale*ry
gap = primal - dual
if (gap_smaller_eps .and. abs(gap) <= 2.0_dp*epsilon(1.0_dp)*primal) gap = 0.0_dp
end subroutine gap_enet_gram

subroutine screen(first)
logical, intent(in) :: first
integer :: jj
radius = sqrt(2.0_dp*(abs(gap) + 4.0_dp*epsilon(1.0_dp)*y_norm2))/alpha
n_active = 0
do jj = 1, n
   if (first) then
      if (q_mat(jj, jj) == 0.0_dp) then
         w(jj) = 0.0_dp
         excluded(jj) = .true.
         cycle
      end if
   else
      if (excluded(jj)) cycle
   end if
   xj_theta = xta(jj)/max(alpha, dual_norm)
   d_j = (1.0_dp - abs(xj_theta))/sqrt(q_mat(jj, jj) + beta)
   if (d_j <= radius) then
      n_active = n_active + 1
      active_set(n_active) = jj
      excluded(jj) = .false.
   else
      if (w(jj) /= 0.0_dp) then
         qw = qw - w(jj)*q_mat(jj, :)
         w(jj) = 0.0_dp
      end if
      excluded(jj) = .true.
   end if
end do
end subroutine screen
end subroutine enet_coordinate_descent_gram

!> graphical lasso by block coordinate descent (sklearn's _graphical_lasso, mode 'cd');
!> ok is false when the system is too ill-conditioned (FloatingPointError)
subroutine graphical_lasso(emp_cov, alpha, covariance, precision, costs, n_iter, ok, &
   cov_init, tol, enet_tol, max_iter, eps)
real(kind=dp), intent(in) :: emp_cov(:, :), alpha
real(kind=dp), allocatable, intent(out) :: covariance(:, :), precision(:, :), costs(:, :)
integer, intent(out) :: n_iter
logical, intent(out) :: ok
real(kind=dp), intent(in), optional :: cov_init(:, :), tol, enet_tol, eps
integer, intent(in), optional :: max_iter
real(kind=dp), allocatable :: sub(:, :), row(:), coefs(:), cbuf(:, :)
integer, allocatable :: others(:)
real(kind=dp) :: t, et, ep, d_gap, cost, gap
integer :: p, mi, i, idx, k, nit
logical :: converged
p = size(emp_cov, 1)
t = 1.0e-4_dp
et = 1.0e-4_dp
ep = epsilon(1.0_dp)
mi = 100
if (present(tol)) t = tol
if (present(enet_tol)) et = enet_tol
if (present(eps)) ep = eps
if (present(max_iter)) mi = max_iter
ok = .true.
if (alpha == 0.0_dp) then
   covariance = emp_cov
   precision = inverse(emp_cov)
   allocate (costs(1, 2))
   costs(1, 1) = -2.0_dp*glasso_log_likelihood(emp_cov, precision) + p*log(2.0_dp*acos(-1.0_dp))
   costs(1, 2) = sum(emp_cov*precision) - p
   n_iter = 0
   return
end if
if (present(cov_init)) then
   covariance = cov_init
else
   covariance = emp_cov
end if
covariance = 0.95_dp*covariance
do i = 1, p
   covariance(i, i) = emp_cov(i, i)
end do
precision = pinvh(covariance)
allocate (cbuf(max(mi, 1), 2))
n_iter = 0
converged = .false.
do i = 1, mi
   n_iter = i
   do idx = 1, p
      others = pack([(k, k=1, p)], [(k /= idx, k=1, p)])
      sub = covariance(others, others)
      row = emp_cov(idx, others)
      coefs = -(precision(others, idx)/(precision(idx, idx) + 1000.0_dp*ep))
      call enet_coordinate_descent_gram(coefs, alpha, 0.0_dp, sub, row, row, max(20, mi), et, &
         gap, nit)
      precision(idx, idx) = 1.0_dp/(covariance(idx, idx) - dot_product(covariance(others, idx), &
         coefs))
      precision(others, idx) = -precision(idx, idx)*coefs
      precision(idx, others) = -precision(idx, idx)*coefs
      coefs = matmul(sub, coefs)
      covariance(idx, others) = coefs
      covariance(others, idx) = coefs
   end do
   if (.not. is_finite(sum(precision))) then
      ok = .false.
      exit
   end if
   d_gap = sum(emp_cov*precision) - p + alpha*l1_offdiag(precision)
   cost = -2.0_dp*glasso_log_likelihood(emp_cov, precision) + p*log(2.0_dp*acos(-1.0_dp)) + &
      alpha*l1_offdiag(precision)
   cbuf(i, :) = [cost, d_gap]
   if (abs(d_gap) < t) then
      converged = .true.
      exit
   end if
   if (.not. is_finite(cost) .and. i > 1) then
      ok = .false.
      exit
   end if
end do
costs = cbuf(1:n_iter, :)
end subroutine graphical_lasso

!> first and last rows (1-based) of the test fold k of KFold(n_splits) on n observations
subroutine kfold_test_bounds(n, n_splits, k, first, last)
integer, intent(in) :: n, n_splits, k
integer, intent(out) :: first, last
integer :: i, size_k
first = 1
do i = 1, k
   size_k = n/n_splits
   if (i <= mod(n, n_splits)) size_k = size_k + 1
   if (i == k) then
      last = first + size_k - 1
   else
      first = first + size_k
   end if
end do
end subroutine kfold_test_bounds

subroutine split_fold(x, n_splits, k, xtrain, xtest)
real(kind=dp), intent(in) :: x(:, :)
integer, intent(in) :: n_splits, k
real(kind=dp), allocatable, intent(out) :: xtrain(:, :), xtest(:, :)
integer :: a, b, n
n = size(x, 1)
call kfold_test_bounds(n, n_splits, k, a, b)
xtest = x(a:b, :)
allocate (xtrain(n - (b - a + 1), size(x, 2)))
xtrain(1:a - 1, :) = x(1:a - 1, :)
xtrain(a:, :) = x(b + 1:, :)
end subroutine split_fold

subroutine glasso_cv_fit(self, x, stat, y, sample_weight, active_mask, estimation_mask, &
   implied_vol)
class(graphical_lasso_cv), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: y(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
logical, intent(in), optional :: active_mask(:, :), estimation_mask(:, :)
real(kind=dp), intent(in), optional :: implied_vol(:, :)
real(kind=dp), allocatable :: emp_cov(:, :), grid(:), path_alpha(:), path_scores(:, :), &
   new_scores(:, :), xtr(:, :), xte(:, :), emp_tr(:, :), test_cov(:, :), cov_w(:, :), &
   cov(:, :), prec(:, :), costs(:, :), loc(:), tmp_a(:), tmp_s(:, :)
integer, allocatable :: order(:)
real(kind=dp) :: alpha_1, alpha_0, best_score, this_score, sc
integer :: p, n, nr, it, f, ia, best_index, last_finite, idx, nsplit, npath, ni
logical :: explicit, ok
if (present(stat)) stat = skf_ok
if (trim(self%mode) /= 'cd') then
   call raise_error(skf_not_implemented, "GraphicalLassoCV: only mode='cd' is translated", stat)
   return
end if
n = size(x, 1)
p = size(x, 2)
if (p < 2) then
   call raise_error(skf_value_error, 'GraphicalLassoCV requires at least 2 features', stat)
   return
end if
self%n_features_in = p
if (allocated(self%location)) deallocate (self%location)
allocate (self%location(p))
if (self%assume_centered) then
   self%location = 0.0_dp
else
   self%location = sum(x, dim=1)/n
end if
emp_cov = empirical_covariance_matrix(x, self%assume_centered)
nsplit = self%cv
explicit = allocated(self%alphas)
if (explicit) then
   if (any(self%alphas < 0.0_dp)) then
      call raise_error(skf_value_error, 'alphas must be non-negative', stat)
      return
   end if
   grid = self%alphas
   nr = 1
else
   nr = self%n_refinements
   alpha_1 = 0.0_dp
   do ia = 1, p
      do f = 1, p
         if (ia /= f) alpha_1 = max(alpha_1, abs(emp_cov(f, ia)))
      end do
   end do
   alpha_0 = 0.01_dp*alpha_1
   grid = logspace(log10(alpha_0), log10(alpha_1), self%n_alphas)
   grid = grid(size(grid):1:-1)
end if
allocate (path_alpha(0), path_scores(0, nsplit))
best_index = 1
do it = 1, nr
   allocate (new_scores(size(grid), nsplit))
   do f = 1, nsplit
      call split_fold(x, nsplit, f, xtr, xte)
      emp_tr = empirical_covariance_matrix(xtr)
      test_cov = empirical_covariance_matrix(xte)
      cov_w = emp_tr
      do ia = 1, size(grid)
         call graphical_lasso(emp_tr, grid(ia), cov, prec, costs, ni, ok, cov_init=cov_w, &
            tol=self%tol, enet_tol=self%enet_tol, max_iter=int(0.1_dp*self%max_iter), &
            eps=self%eps)
         if (ok) then
            cov_w = cov
            sc = glasso_log_likelihood(test_cov, prec)
            if (.not. is_finite(sc)) sc = neg_inf()
         else
            sc = neg_inf()
         end if
         new_scores(ia, f) = sc
      end do
   end do
   path_alpha = [path_alpha, grid]
   tmp_s = path_scores
   deallocate (path_scores)
   allocate (path_scores(size(path_alpha), nsplit))
   path_scores(1:size(tmp_s, 1), :) = tmp_s
   path_scores(size(tmp_s, 1) + 1:, :) = new_scores
   deallocate (new_scores)
   ! stable sort by decreasing alpha
   order = argsort(-path_alpha)
   path_alpha = path_alpha(order)
   path_scores = path_scores(order, :)
   npath = size(path_alpha)
   best_score = neg_inf()
   last_finite = 1
   do idx = 1, npath
      this_score = sum(path_scores(idx, :))/nsplit
      if (this_score >= 0.1_dp/epsilon(1.0_dp)) this_score = nan()
      if (is_finite(this_score)) last_finite = idx
      if (this_score >= best_score) then
         best_score = this_score
         best_index = idx
      end if
   end do
   if (best_index == 1) then
      alpha_1 = path_alpha(1)
      alpha_0 = path_alpha(2)
   else if (best_index == last_finite .and. best_index /= npath) then
      alpha_1 = path_alpha(best_index)
      alpha_0 = path_alpha(best_index + 1)
   else if (best_index == npath) then
      alpha_1 = path_alpha(best_index)
      alpha_0 = 0.01_dp*path_alpha(best_index)
   else
      alpha_1 = path_alpha(best_index - 1)
      alpha_0 = path_alpha(best_index + 1)
   end if
   if (.not. explicit) then
      tmp_a = logspace(log10(alpha_1), log10(alpha_0), self%n_alphas + 2)
      grid = tmp_a(2:self%n_alphas + 1)
   end if
end do
! cv results, with the empirical covariance (alpha = 0) scored last
npath = size(path_alpha)
self%cv_alphas = [path_alpha, 0.0_dp]
if (allocated(tmp_s)) deallocate (tmp_s)
allocate (tmp_s(npath + 1, nsplit))
tmp_s(1:npath, :) = path_scores
do f = 1, nsplit
   call split_fold(x, nsplit, f, xtr, xte)
   loc = sum(xtr, dim=1)/size(xtr, 1)
   prec = pinvh(empirical_covariance_matrix(xtr))
   tmp_s(npath + 1, f) = glasso_log_likelihood(empirical_covariance_matrix(xte - &
      spread(loc, 1, size(xte, 1)), .true.), prec)
end do
self%cv_split_scores = tmp_s
self%cv_mean_test_score = sum(tmp_s, dim=2)/nsplit
self%cv_std_test_score = sqrt(sum((tmp_s - spread(self%cv_mean_test_score, 2, nsplit))**2, &
   dim=2)/nsplit)
self%alpha = path_alpha(best_index)
call graphical_lasso(emp_cov, self%alpha, cov, self%precision, self%costs, self%n_iter, ok, &
   tol=self%tol, enet_tol=self%enet_tol, max_iter=self%max_iter, eps=self%eps)
if (.not. ok) then
   call raise_error(skf_value_error, 'The system is too ill-conditioned for this solver', stat)
   return
end if
call self%set_covariance(cov, stat)
end subroutine glasso_cv_fit

end module skf_covariance_glasso

!> Translation of skfolio/utils/stats.py: covariance/correlation conversions, nearest positive
!> definite covariance (eigenvalue clipping and Higham 2002), matrix checks, Cholesky helpers,
!> Mahalanobis distances, histogram bin rules, random weights, optimal number of clusters,
!> relative weight deviation projection, combinatorial unranking and cross-sectional
!> (weighted Pearson / Spearman) correlations and ranks.
!> Optimizers used by skfolio (scipy fmin, cvxpy) are replaced by self-contained methods:
!> a faithful Nelder-Mead (scipy.optimize.fmin) and an exact bisection on the Lagrange
!> multiplier of the diagonal QP of minimize_relative_weight_deviation.
!> Indices are 1-based (combination_by_index and sample_unique_subsets return elements in 1..n).
module skf_stats
use, intrinsic :: iso_fortran_env, only: int64
use skf_kinds, only: dp, nan, is_nan, is_finite, pos_inf, raise_error, skf_warn, skf_ok, &
   skf_value_error, skf_optimization_error
use skf_linalg, only: cholesky, eigh, eye, solve
use skf_linalg_extra, only: eigvalsh, argsort, sort_values, percentile, linspace, solve_lower
implicit none
private
public :: correlation_pearson, correlation_spearman, cs_weighting_benchmark, &
   cs_weighting_regression, cs_weighting_inverse_idio_variance, cs_weighting_identity, &
   nbins_freedman, nbins_knuth
public :: safe_divide, n_bins_freedman, n_bins_knuth, rand_weights_dirichlet, rand_weights, &
   is_cholesky_dec, is_positive_definite, is_positive_semidefinite_atol, assert_is_square, &
   assert_is_symmetric, assert_is_distance, cov_to_corr, corr_to_cov, cov_nearest, &
   commutation_matrix, compute_optimal_n_clusters, cut_tree, &
   minimize_relative_weight_deviation, combination_by_index, sample_unique_subsets, comb, &
   inverse_multiply, multiply_by_inverse, symmetric_step_up_matrix, symmetrize, &
   safe_cholesky, squared_standardized_euclidean_dist, squared_mahalanobis_dist, &
   squared_mahalanobis_dist_from_cholesky, cs_pearson_correlation, cs_rank, &
   cs_spearman_correlation, inverse_volatility_weights, forward_mean_return, market_returns, &
   nelder_mead, failed, digamma

! CorrelationMethod
integer, parameter :: correlation_pearson = 1, correlation_spearman = 2
! CSWeighting
integer, parameter :: cs_weighting_benchmark = 1, cs_weighting_regression = 2, &
   cs_weighting_inverse_idio_variance = 3, cs_weighting_identity = 4
! NBinsMethod
integer, parameter :: nbins_freedman = 1, nbins_knuth = 2

real(kind=dp), parameter :: numerical_threshold = 1.0e-12_dp
integer, parameter :: max_ridge_tries = 3
real(kind=dp), parameter :: ridge_escalation_factor = 10.0_dp
real(kind=dp), parameter :: distance_atol = 1.0e-5_dp, distance_rtol = 0.0_dp
real(kind=dp), parameter :: clipping_value = 1.0e-13_dp

abstract interface
   function objective_fn(x) result(f)
      import :: dp
      real(kind=dp), intent(in) :: x(:)
      real(kind=dp) :: f
   end function objective_fn
end interface

interface squared_mahalanobis_dist
   module procedure squared_mahalanobis_dist_mat, squared_mahalanobis_dist_vec
end interface squared_mahalanobis_dist

interface squared_mahalanobis_dist_from_cholesky
   module procedure mahalanobis_from_cholesky_mat, mahalanobis_from_cholesky_vec
end interface squared_mahalanobis_dist_from_cholesky

interface cs_pearson_correlation
   module procedure cs_pearson_1d, cs_pearson_2d, cs_pearson_2d_3d
end interface cs_pearson_correlation

interface cs_rank
   module procedure cs_rank_1d, cs_rank_2d
end interface cs_rank

interface cs_spearman_correlation
   module procedure cs_spearman_1d, cs_spearman_2d
end interface cs_spearman_correlation

contains

!> true if stat is present and holds an error code
logical function failed(stat)
integer, intent(in), optional :: stat
failed = .false.
if (present(stat)) failed = stat /= skf_ok
end function failed

!> numerator/denominator where |denominator| > atol and the result is finite, else fill_value
elemental function safe_divide(numerator, denominator, fill_value, atol) result(q)
real(kind=dp), intent(in) :: numerator, denominator
real(kind=dp), intent(in), optional :: fill_value, atol
real(kind=dp) :: q, fv, at
fv = 0.0_dp
at = 0.0_dp
if (present(fill_value)) fv = fill_value
if (present(atol)) at = atol
q = fv
if (abs(denominator) > at) then
   q = numerator/denominator
   if (.not. is_finite(q)) q = fv
end if
end function safe_divide

!> optimal number of histogram bins by the Freedman-Diaconis rule
integer function n_bins_freedman(x) result(n_bins)
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: p25, p75, d
integer :: n
n = size(x)
p25 = percentile(x, 25.0_dp)
p75 = percentile(x, 75.0_dp)
d = 2.0_dp*(p75 - p25)/(real(n, dp)**(1.0_dp/3.0_dp))
if (d == 0.0_dp) then
   n_bins = 5
   return
end if
n_bins = nint(max(1.0_dp, real(ceiling((maxval(x) - minval(x))/d), dp)))
end function n_bins_freedman

!> optimal number of histogram bins by Knuth's rule, bounded to [1, n]
!> (Nelder-Mead from the Freedman-Diaconis estimate, as scipy.optimize.fmin)
integer function n_bins_knuth(x) result(n_bins)
real(kind=dp), intent(in) :: x(:)
real(kind=dp), allocatable :: xs(:)
real(kind=dp) :: xopt(1)
integer :: n
xs = sort_values(x)
n = size(x)
xopt(1) = real(min(n_bins_freedman(xs), n), dp)
call nelder_mead(knuth_func, xopt)
n_bins = min(nint_half_even(xopt(1)), n)
contains
function knuth_func(y) result(f)
real(kind=dp), intent(in) :: y(:)
real(kind=dp) :: f
real(kind=dp), allocatable :: edges(:)
integer, allocatable :: hist(:)
real(kind=dp) :: yy
integer :: nb
yy = y(1)
if (.not. (yy >= 1.0_dp .and. yy < n + 1.0_dp)) then
   f = pos_inf()
   return
end if
nb = int(yy)
edges = linspace(xs(1), xs(n), nb + 1)
hist = histogram(xs, edges)
f = -(n*log(yy) + log_gamma(0.5_dp*yy) - yy*log_gamma(0.5_dp) - log_gamma(n + 0.5_dp*yy) &
   + sum(log_gamma(hist + 0.5_dp)))
end function knuth_func
end function n_bins_knuth

!> Python round() of a float: round half to even
integer function nint_half_even(x) result(k)
real(kind=dp), intent(in) :: x
real(kind=dp) :: f
f = floor(x)
if (x - f > 0.5_dp) then
   k = int(f) + 1
else if (x - f < 0.5_dp) then
   k = int(f)
else if (mod(f, 2.0_dp) == 0.0_dp) then
   k = int(f)
else
   k = int(f) + 1
end if
end function nint_half_even

!> numpy.histogram counts for monotonic edges (last bin closed)
function histogram(x, edges) result(counts)
real(kind=dp), intent(in) :: x(:), edges(:)
integer :: counts(size(edges) - 1)
integer :: nb, i, k
real(kind=dp) :: lo, hi
nb = size(edges) - 1
counts = 0
lo = edges(1)
hi = edges(nb + 1)
do i = 1, size(x)
   if (x(i) < lo .or. x(i) > hi) cycle
   if (hi > lo) then
      k = int((x(i) - lo)/(hi - lo)*nb) + 1
   else
      k = 1
   end if
   k = min(max(k, 1), nb)
   if (k > 1) then
      if (x(i) < edges(k)) k = k - 1
   end if
   if (k < nb) then
      if (x(i) >= edges(k + 1)) k = k + 1
   end if
   counts(k) = counts(k) + 1
end do
end function histogram

!> Nelder-Mead simplex minimization, a translation of scipy.optimize.fmin
!> (initial simplex with 5% perturbations, xatol = fatol = 1e-4, maxiter = maxfun = 200 n)
subroutine nelder_mead(f, x, xatol, fatol, maxiter, fopt)
procedure(objective_fn) :: f
real(kind=dp), intent(inout) :: x(:)
real(kind=dp), intent(in), optional :: xatol, fatol
integer, intent(in), optional :: maxiter
real(kind=dp), intent(out), optional :: fopt
real(kind=dp), parameter :: rho = 1.0_dp, chi = 2.0_dp, psi = 0.5_dp, sigma = 0.5_dp
real(kind=dp), allocatable :: sim(:, :), fsim(:), xbar(:), xr(:), xe(:), xc(:), xcc(:), y(:)
real(kind=dp) :: xat, fat, fxr, fxe, fxc, fxcc
integer, allocatable :: ind(:)
integer :: n, k, j, iterations, fcalls, maxit, maxfun
logical :: doshrink
n = size(x)
xat = 1.0e-4_dp
fat = 1.0e-4_dp
if (present(xatol)) xat = xatol
if (present(fatol)) fat = fatol
maxit = 200*n
if (present(maxiter)) maxit = maxiter
maxfun = 200*n
allocate (sim(n, n + 1), fsim(n + 1))
sim(:, 1) = x
do k = 1, n
   y = x
   if (y(k) /= 0.0_dp) then
      y(k) = 1.05_dp*y(k)
   else
      y(k) = 0.00025_dp
   end if
   sim(:, k + 1) = y
end do
do k = 1, n + 1
   fsim(k) = f(sim(:, k))
end do
fcalls = n + 1
ind = argsort(fsim)
sim = sim(:, ind)
fsim = fsim(ind)
iterations = 1
do while (fcalls < maxfun .and. iterations < maxit)
   if (maxval(abs(sim(:, 2:) - spread(sim(:, 1), 2, n))) <= xat .and. &
       maxval(abs(fsim(1) - fsim(2:))) <= fat) exit
   xbar = sum(sim(:, 1:n), dim=2)/n
   xr = (1.0_dp + rho)*xbar - rho*sim(:, n + 1)
   fxr = f(xr)
   fcalls = fcalls + 1
   doshrink = .false.
   if (fxr < fsim(1)) then
      xe = (1.0_dp + rho*chi)*xbar - rho*chi*sim(:, n + 1)
      fxe = f(xe)
      fcalls = fcalls + 1
      if (fxe < fxr) then
         sim(:, n + 1) = xe
         fsim(n + 1) = fxe
      else
         sim(:, n + 1) = xr
         fsim(n + 1) = fxr
      end if
   else if (fxr < fsim(n)) then
      sim(:, n + 1) = xr
      fsim(n + 1) = fxr
   else
      if (fxr < fsim(n + 1)) then
         xc = (1.0_dp + psi*rho)*xbar - psi*rho*sim(:, n + 1)
         fxc = f(xc)
         fcalls = fcalls + 1
         if (fxc <= fxr) then
            sim(:, n + 1) = xc
            fsim(n + 1) = fxc
         else
            doshrink = .true.
         end if
      else
         xcc = (1.0_dp - psi)*xbar + psi*sim(:, n + 1)
         fxcc = f(xcc)
         fcalls = fcalls + 1
         if (fxcc < fsim(n + 1)) then
            sim(:, n + 1) = xcc
            fsim(n + 1) = fxcc
         else
            doshrink = .true.
         end if
      end if
      if (doshrink) then
         do j = 2, n + 1
            sim(:, j) = sim(:, 1) + sigma*(sim(:, j) - sim(:, 1))
            fsim(j) = f(sim(:, j))
            fcalls = fcalls + 1
         end do
      end if
   end if
   iterations = iterations + 1
   ind = argsort(fsim)
   sim = sim(:, ind)
   fsim = fsim(ind)
end do
x = sim(:, 1)
if (present(fopt)) fopt = fsim(1)
end subroutine nelder_mead

!> n random weights summing to one, uniform over the simplex (Dirichlet(1, ..., 1))
function rand_weights_dirichlet(n) result(w)
integer, intent(in) :: n
real(kind=dp) :: w(n)
real(kind=dp) :: u(n)
call random_number(u)
w = -log(1.0_dp - u)
w = w/sum(w)
end function rand_weights_dirichlet

!> n random uniform weights normalized to sum to one, with zeros of them set to zero
!> (chosen at random). If seed is given, the generator is seeded first.
function rand_weights(n, zeros, seed) result(w)
integer, intent(in) :: n
integer, intent(in), optional :: zeros, seed
real(kind=dp) :: w(n)
real(kind=dp) :: u
integer :: nz, k, i, j, tmp
integer, allocatable :: perm(:), s(:)
if (present(seed)) then
   call random_seed(size=k)
   allocate (s(k))
   s = [(seed + 7919*i, i=1, k)]
   call random_seed(put=s)
end if
call random_number(w)
nz = 0
if (present(zeros)) nz = zeros
if (nz > 0) then
   perm = [(i, i=1, n)]
   do i = 1, nz
      call random_number(u)
      j = i + int(u*(n - i + 1))
      j = min(j, n)
      tmp = perm(i); perm(i) = perm(j); perm(j) = tmp
   end do
   w(perm(1:nz)) = 0.0_dp
end if
w = w/sum(w)
end function rand_weights

!> true if the Cholesky factorization of x succeeds (lower triangle read)
logical function is_cholesky_dec(x)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), allocatable :: l(:, :)
allocate (l(size(x, 1), size(x, 1)))
call cholesky(x, l, is_cholesky_dec)
end function is_cholesky_dec

!> true if all eigenvalues are positive (x assumed symmetric)
logical function is_positive_definite(x)
real(kind=dp), intent(in) :: x(:, :)
is_positive_definite = all(eigvalsh(x) > 0.0_dp)
end function is_positive_definite

!> skfolio's is_positive_semidefinite: all eigenvalues >= -atol (default 0)
logical function is_positive_semidefinite_atol(x, atol) result(ok)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: atol
real(kind=dp) :: at
at = 0.0_dp
if (present(atol)) at = atol
ok = all(eigvalsh(x) >= -at)
end function is_positive_semidefinite_atol

!> error if the matrix is not square
subroutine assert_is_square(x, stat)
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
if (present(stat)) stat = skf_ok
if (size(x, 1) /= size(x, 2)) call raise_error(skf_value_error, 'The matrix must be square', stat)
end subroutine assert_is_square

!> error if the matrix is not symmetric (numpy.allclose(x, x^T, rtol, atol))
subroutine assert_is_symmetric(x, rtol, atol, stat)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: rtol, atol
integer, intent(out), optional :: stat
real(kind=dp) :: rt, at
rt = 1.0e-5_dp
at = 1.0e-8_dp
if (present(rtol)) rt = rtol
if (present(atol)) at = atol
call assert_is_square(x, stat)
if (failed(stat)) return
if (.not. allclose(x, transpose(x), rt, at)) &
   call raise_error(skf_value_error, 'The matrix must be symmetric', stat)
end subroutine assert_is_symmetric

logical function allclose(a, b, rtol, atol)
real(kind=dp), intent(in) :: a(:, :), b(:, :), rtol, atol
allclose = all(abs(a - b) <= atol + rtol*abs(b))
end function allclose

!> error if the matrix is not a distance matrix (symmetric with zero diagonal)
subroutine assert_is_distance(x, stat)
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
integer :: i
call assert_is_symmetric(x, rtol=distance_rtol, atol=distance_atol, stat=stat)
if (failed(stat)) return
do i = 1, size(x, 1)
   if (.not. abs(x(i, i)) <= distance_atol) then
      call raise_error(skf_value_error, &
         'The distance matrix must have diagonal elements close to zeros', stat)
      return
   end if
end do
end subroutine assert_is_distance

!> correlation matrix and standard deviations of a covariance matrix
subroutine cov_to_corr(cov, corr, std)
real(kind=dp), intent(in) :: cov(:, :)
real(kind=dp), intent(out) :: corr(:, :), std(:)
integer :: i, j, n
n = size(cov, 1)
do i = 1, n
   std(i) = sqrt(cov(i, i))
end do
do j = 1, n
   do i = 1, n
      corr(i, j) = safe_divide(cov(i, j), std(i)*std(j), fill_value=nan())
   end do
   corr(j, j) = 1.0_dp
end do
end subroutine cov_to_corr

!> covariance matrix from a correlation matrix and standard deviations
pure function corr_to_cov(corr, std) result(cov)
real(kind=dp), intent(in) :: corr(:, :), std(:)
real(kind=dp) :: cov(size(corr, 1), size(corr, 2))
integer :: j
do j = 1, size(corr, 2)
   cov(:, j) = corr(:, j)*std(j)*std
end do
end function corr_to_cov

!> nearest covariance matrix that is positive definite and admits a Cholesky decomposition,
!> with unchanged variances, by eigenvalue clipping of the correlation matrix (optionally
!> after Higham's 2002 alternating projections)
function cov_nearest(cov, higham, higham_max_iteration, warn, stat) result(out)
real(kind=dp), intent(in) :: cov(:, :)
logical, intent(in), optional :: higham, warn
integer, intent(in), optional :: higham_max_iteration
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: out(:, :)
real(kind=dp), allocatable :: corr(:, :), std(:), variances(:), x(:, :), xadj(:, :), &
   diff(:, :), w(:), v(:, :), ev(:), xc(:, :), sd(:)
real(kind=dp) :: eps, tolerance, clip
logical :: use_higham, do_warn, chol_ok, converged
integer :: n, i, it, max_it, k
use_higham = .false.
do_warn = .false.
max_it = 100
if (present(higham)) use_higham = higham
if (present(warn)) do_warn = warn
if (present(higham_max_iteration)) max_it = higham_max_iteration
if (present(stat)) stat = skf_ok
out = cov
call assert_is_symmetric(cov, stat=stat)
if (failed(stat)) return
n = size(cov, 1)
allocate (variances(n), corr(n, n), std(n), w(n), v(n, n), sd(n), xc(n, n))
do i = 1, n
   variances(i) = cov(i, i)
end do
if (.not. all(is_finite(cov)) .or. any(variances <= 0.0_dp)) then
   call raise_error(skf_value_error, 'The covariance matrix must contain only finite values '// &
      'and strictly positive variances', stat)
   return
end if
call cov_to_corr(cov, corr, std)
if (is_cholesky_dec(cov)) then
   ev = eigvalsh(corr)
   if (ev(1) >= clipping_value/2) then
      ev = eigvalsh(cov)
      if (ev(1) > 0.0_dp) return
   end if
end if
if (do_warn) then
   if (use_higham) then
      call skf_warn('The covariance matrix is not positive definite. The Higham algorithm '// &
         'will be used to find the nearest positive definite covariance.')
   else
      call skf_warn('The covariance matrix is not positive definite. The Clipping algorithm '// &
         'will be used to find the nearest positive definite covariance.')
   end if
end if
eps = epsilon(1.0_dp)
if (use_higham) then
   allocate (diff(n, n))
   diff = 0.0_dp
   x = corr
   converged = .false.
   do it = 1, max_it
      xadj = x - diff
      call eigh(xadj, w, v)
      x = matmul(v*spread(max(w, 5.0_dp*eps), 1, n), transpose(v))
      diff = x - xadj
      do i = 1, n
         x(i, i) = 1.0_dp
      end do
      ev = eigvalsh(x)
      tolerance = n*eps*maxval(abs(ev))
      if (ev(1) >= -tolerance) then
         converged = .true.
         exit
      end if
   end do
   if (.not. converged) then
      call raise_error(skf_value_error, 'Unable to find the nearest positive definite matrix', &
         stat)
      return
   end if
   corr = x
end if
call eigh(corr, w, v)
do k = 1, 2
   clip = clipping_value
   if (k == 2) clip = 10.0_dp*clipping_value
   x = matmul(v*spread(max(w, clip), 1, n), transpose(v))
   call cov_to_corr(x, xc, sd)
   out = corr_to_cov(xc, std)
   call symmetrize(out)
   do i = 1, n
      out(i, i) = variances(i)
   end do
   chol_ok = is_cholesky_dec(out)
   ev = eigvalsh(out)
   if (chol_ok .and. ev(1) > 0.0_dp) then
      if (minval(eigvalsh(xc)) >= clipping_value/2) return
   end if
end do
tolerance = n*eps*maxval(abs(ev))
if (chol_ok .and. ev(1) >= -tolerance) return
call raise_error(skf_value_error, 'Unable to find the nearest positive definite matrix', stat)
end function cov_nearest

!> commutation matrix K (dense, of order m n) of an m x n matrix x: K vec(x) = vec(x^T)
function commutation_matrix(x) result(k)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), allocatable :: k(:, :)
integer :: m, n, r, c, i, j
m = size(x, 1)
n = size(x, 2)
allocate (k(m*n, m*n))
k = 0.0_dp
! skfolio: row = arange(m n), col = row.reshape((m, n), order='F').ravel() (C order)
do i = 0, m - 1
   do j = 0, n - 1
      r = i*n + j
      c = i + j*m
      k(r + 1, c + 1) = 1.0_dp
   end do
end do
end function commutation_matrix

!> scipy.cluster.hierarchy.cut_tree(linkage): column j (1-based) holds the cluster labels
!> (0-based) after the first j-1 merges, i.e. with n-j+1 clusters
function cut_tree(linkage_matrix, n) result(groups)
real(kind=dp), intent(in) :: linkage_matrix(:, :)
integer, intent(in) :: n
integer :: groups(n, n)
integer, allocatable :: last(:), this(:), members(:, :), nmem(:), order(:)
logical, allocatable :: in_node(:)
integer :: i, a, b, node, gmin, gmax, k
real(kind=dp), allocatable :: dist(:)
allocate (last(n), this(n), members(n, 2*n - 1), nmem(2*n - 1), in_node(n))
last = [(i - 1, i=1, n)]
groups(:, 1) = last
nmem = 0
do i = 1, n
   nmem(i) = 1
   members(1, i) = i
end do
do i = 1, n - 1
   a = nint(linkage_matrix(i, 1)) + 1
   b = nint(linkage_matrix(i, 2)) + 1
   node = n + i
   nmem(node) = nmem(a) + nmem(b)
   members(1:nmem(a), node) = members(1:nmem(a), a)
   members(nmem(a) + 1:nmem(node), node) = members(1:nmem(b), b)
end do
! nodes in order of their merge distance (stable)
dist = linkage_matrix(:, 3)
order = argsort(dist)
do i = 1, n - 1
   node = n + order(i)
   in_node = .false.
   in_node(members(1:nmem(node), node)) = .true.
   gmin = minval(last, mask=in_node)
   gmax = maxval(last, mask=in_node)
   this = last
   where (in_node) this = gmin
   where (this > gmax) this = this - 1
   groups(:, i + 1) = this
   last = this
end do
k = 0
end function cut_tree

!> optimal number of clusters by the Two-Order Difference to Gap Statistic
!> (Yue, Wang & Wei 2009), from a distance matrix and a scipy linkage matrix (n-1, 4)
integer function compute_optimal_n_clusters(distance, linkage_matrix) result(k_opt)
real(kind=dp), intent(in) :: distance(:, :), linkage_matrix(:, :)
integer, allocatable :: tree(:, :), level(:), idx(:)
real(kind=dp), allocatable :: dispersion(:), gaps(:)
real(kind=dp) :: density, s
integer :: n, max_clusters, k, c, i, j, m, np
n = size(distance, 1)
if (n == 2) then
   k_opt = 2
   return
end if
tree = cut_tree(linkage_matrix, n)
max_clusters = min(n, max(8, nint_half_even(sqrt(real(n, dp)))))
allocate (dispersion(max_clusters))
do k = 0, max_clusters - 1
   level = tree(:, n - k)
   density = 0.0_dp
   do c = 0, maxval(level)
      idx = pack([(i, i=1, n)], level == c)
      m = size(idx)
      np = m*(m - 1)/2
      if (np == 0) cycle
      s = 0.0_dp
      do j = 2, m
         do i = 1, j - 1
            s = s + distance(idx(i), idx(j))
         end do
      end do
      s = s/np
      if (is_nan(s)) s = 0.0_dp
      density = density + s
   end do
   dispersion(k + 1) = density
end do
allocate (gaps(max_clusters - 2))
do k = 1, max_clusters - 2
   gaps(k) = dispersion(k + 2) + dispersion(k) - 2.0_dp*dispersion(k + 1)
end do
k_opt = maxloc(gaps, dim=1) + 1
end function compute_optimal_n_clusters

!> weights closest to the initial weights in relative deviation, ||w/w0 - 1||_2, subject to
!> sum(w) = 1 and min_weights <= w <= max_weights. The diagonal QP is solved exactly through
!> its KKT conditions w_i = clip(w0_i + nu w0_i^2, lo_i, hi_i) and bisection on nu.
function minimize_relative_weight_deviation(weights, min_weights, max_weights, stat) result(w)
real(kind=dp), intent(in) :: weights(:), min_weights(:), max_weights(:)
integer, intent(out), optional :: stat
real(kind=dp) :: w(size(weights))
real(kind=dp) :: lo, hi, mid, s
integer :: it
if (present(stat)) stat = skf_ok
w = weights
if (size(min_weights) /= size(weights) .or. size(max_weights) /= size(weights)) then
   call raise_error(skf_value_error, '`min_weights` and `max_weights` must have same size', stat)
   return
end if
if (any(weights <= 0.0_dp)) then
   call raise_error(skf_value_error, 'Initial weights must be strictly positive', stat)
   return
end if
if (abs(sum(weights) - 1.0_dp) > 1.0e-8_dp + 1.0e-5_dp) then
   call raise_error(skf_value_error, 'Initial weights must sum to one', stat)
   return
end if
if (any(max_weights < min_weights)) then
   call raise_error(skf_value_error, '`min_weights` must be lower or equal to `max_weights`', &
      stat)
   return
end if
if (all(weights >= min_weights .and. weights <= max_weights)) return
if (sum(min_weights) > 1.0_dp + 1.0e-12_dp .or. sum(max_weights) < 1.0_dp - 1.0e-12_dp) then
   call raise_error(skf_optimization_error, 'minimize_relative_weight_deviation: infeasible '// &
      'bounds', stat)
   return
end if
lo = -1.0_dp
do while (sum(clipped(lo)) > 1.0_dp)
   lo = 2.0_dp*lo
end do
hi = 1.0_dp
do while (sum(clipped(hi)) < 1.0_dp)
   hi = 2.0_dp*hi
end do
do it = 1, 300
   mid = 0.5_dp*(lo + hi)
   s = sum(clipped(mid))
   if (s < 1.0_dp) then
      lo = mid
   else
      hi = mid
   end if
   if (hi - lo <= 4.0_dp*epsilon(1.0_dp)*max(abs(lo), abs(hi))) exit
end do
w = clipped(0.5_dp*(lo + hi))
contains
function clipped(nu) result(x)
real(kind=dp), intent(in) :: nu
real(kind=dp) :: x(size(weights))
x = min(max(weights + nu*weights**2, min_weights), max_weights)
end function clipped
end function minimize_relative_weight_deviation

!> binomial coefficient C(n, k) as a 64-bit integer
integer(int64) function comb(n, k)
integer, intent(in) :: n, k
integer :: i, kk
if (k < 0 .or. k > n) then
   comb = 0
   return
end if
kk = min(k, n - k)
comb = 1
do i = 1, kk
   comb = comb*(n - kk + i)/i
end do
end function comb

!> the k-combination of {1, ..., n} of 0-based lexicographic rank idx (combinadic
!> unranking, Knuth TAOCP 7.2.1.3)
function combination_by_index(idx, n, k, stat) result(combination)
integer(int64), intent(in) :: idx
integer, intent(in) :: n, k
integer, intent(out), optional :: stat
integer :: combination(k)
integer(int64) :: remaining, block
integer :: pos, x, next_element
if (present(stat)) stat = skf_ok
combination = 0
if (idx < 0 .or. idx >= comb(n, k)) then
   call raise_error(skf_value_error, 'combination_by_index: index out of range', stat)
   return
end if
remaining = idx
next_element = 0
do pos = 1, k
   x = next_element
   block = comb(n - x - 1, k - pos)
   do while (block <= remaining)
      remaining = remaining - block
      x = x + 1
      block = comb(n - x - 1, k - pos)
   end do
   combination(pos) = x + 1
   next_element = x + 1
end do
end function combination_by_index

!> n_subsets distinct sorted k-subsets of {1, ..., n} drawn uniformly without replacement
!> (ranks sampled without replacement, then unranked)
function sample_unique_subsets(n, k, n_subsets, stat) result(subsets)
integer, intent(in) :: n, k, n_subsets
integer, intent(out), optional :: stat
integer, allocatable :: subsets(:, :)
integer(int64), allocatable :: ranks(:)
integer(int64) :: total, r
real(kind=dp) :: u
integer :: i, j
logical :: dup
if (present(stat)) stat = skf_ok
allocate (subsets(max(n_subsets, 0), max(k, 0)))
if (n < 0 .or. k < 0 .or. k > n) then
   call raise_error(skf_value_error, 'sample_unique_subsets: k must satisfy 0 <= k <= n', stat)
   return
end if
total = comb(n, k)
if (n_subsets < 0 .or. n_subsets > total) then
   call raise_error(skf_value_error, 'sample_unique_subsets: n_subsets must satisfy '// &
      '0 <= n_subsets <= C(n, k)', stat)
   return
end if
allocate (ranks(n_subsets))
do i = 1, n_subsets
   do
      call random_number(u)
      r = min(int(u*real(total, dp), int64), total - 1)
      dup = .false.
      do j = 1, i - 1
         if (ranks(j) == r) then
            dup = .true.
            exit
         end if
      end do
      if (.not. dup) exit
   end do
   ranks(i) = r
   subsets(i, :) = combination_by_index(r, n, k)
end do
end function sample_unique_subsets

!> a^-1 b by solving a x = b
function inverse_multiply(a, b, stat) result(m)
real(kind=dp), intent(in) :: a(:, :), b(:, :)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: m(:, :)
call assert_is_square(a, stat)
if (failed(stat)) return
if (size(a, 2) /= size(b, 1)) then
   call raise_error(skf_value_error, 'Wrong dimension', stat)
   return
end if
m = solve(a, b)
end function inverse_multiply

!> a b^-1
function multiply_by_inverse(a, b, stat) result(m)
real(kind=dp), intent(in) :: a(:, :), b(:, :)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: m(:, :)
m = transpose(inverse_multiply(transpose(b), transpose(a), stat))
end function multiply_by_inverse

!> symmetric step-up matrix m (n1 x n2, |n1 - n2| <= 1) with m 1 = 1
recursive function symmetric_step_up_matrix(n1, n2) result(m)
integer, intent(in) :: n1, n2
real(kind=dp) :: m(n1, n2)
real(kind=dp) :: mj(n1, n2), e(n2, n2)
integer :: j
if (n1 == n2) then
   m = eye(n1)
   return
end if
if (n1 < n2) then
   m = transpose(symmetric_step_up_matrix(n2, n1))*n1/real(n2, dp)
   return
end if
m = 0.0_dp
e = eye(n2)
do j = 0, n1 - 1
   mj(1:j, :) = e(1:j, :)
   mj(j + 1, :) = 1.0_dp/n2
   mj(j + 2:n1, :) = e(j + 1:n2, :)
   m = m + mj/n1
end do
end function symmetric_step_up_matrix

!> in-place symmetrization m = (m + m^T)/2, restricted to the rows/columns in where
subroutine symmetrize(matrix, where)
real(kind=dp), intent(inout) :: matrix(:, :)
logical, intent(in), optional :: where(:)
integer, allocatable :: idx(:)
integer :: i
if (.not. present(where)) then
   matrix = 0.5_dp*(matrix + transpose(matrix))
else if (all(where)) then
   matrix = 0.5_dp*(matrix + transpose(matrix))
else if (any(where)) then
   idx = pack([(i, i=1, size(where))], where)
   matrix(idx, idx) = 0.5_dp*(matrix(idx, idx) + transpose(matrix(idx, idx)))
end if
end subroutine symmetrize

!> lower Cholesky factor of a covariance, adding an escalating ridge if the plain
!> factorization fails
function safe_cholesky(covariance, ridge_scale, max_tries, stat) result(l)
real(kind=dp), intent(in) :: covariance(:, :)
real(kind=dp), intent(in), optional :: ridge_scale
integer, intent(in), optional :: max_tries
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: l(:, :), cov(:, :)
real(kind=dp) :: rs, base, scale, ridge
integer :: mt, n, i, it
logical :: ok
rs = numerical_threshold
mt = max_ridge_tries
if (present(ridge_scale)) rs = ridge_scale
if (present(max_tries)) mt = max_tries
if (present(stat)) stat = skf_ok
n = size(covariance, 1)
allocate (l(n, n))
call cholesky(covariance, l, ok)
if (ok) return
cov = 0.5_dp*(covariance + transpose(covariance))
base = 0.0_dp
do i = 1, n
   base = base + abs(cov(i, i))
end do
base = base/n
if (base > 0.0_dp .and. is_finite(base)) then
   scale = base
else
   scale = max(maxval(abs(cov)), 1.0_dp)
end if
ridge = max(rs*scale, epsilon(1.0_dp)*scale)
do it = 1, mt
   call cholesky(cov + ridge*eye(n), l, ok)
   if (ok) return
   ridge = ridge*ridge_escalation_factor
end do
call raise_error(skf_value_error, 'Cholesky failed after the maximum number of ridge attempts', &
   stat)
end function safe_cholesky

!> squared standardized Euclidean distance sum((r_i/sigma_i)^2)
real(kind=dp) function squared_standardized_euclidean_dist(returns, covariance) result(d2)
real(kind=dp), intent(in) :: returns(:), covariance(:, :)
integer :: i
d2 = 0.0_dp
do i = 1, size(returns)
   d2 = d2 + returns(i)**2/max(covariance(i, i), numerical_threshold)
end do
end function squared_standardized_euclidean_dist

!> squared Mahalanobis distances of the rows of x from a lower Cholesky factor
function mahalanobis_from_cholesky_mat(x, cholesky_factor, mean) result(d2)
real(kind=dp), intent(in) :: x(:, :), cholesky_factor(:, :)
real(kind=dp), intent(in), optional :: mean(:)
real(kind=dp) :: d2(size(x, 1))
real(kind=dp), allocatable :: r(:)
integer :: t
do t = 1, size(x, 1)
   r = x(t, :)
   if (present(mean)) r = r - mean
   r = solve_lower(cholesky_factor, r)
   d2(t) = max(sum(r*r), 0.0_dp)
end do
end function mahalanobis_from_cholesky_mat

real(kind=dp) function mahalanobis_from_cholesky_vec(x, cholesky_factor, mean) result(d2)
real(kind=dp), intent(in) :: x(:), cholesky_factor(:, :)
real(kind=dp), intent(in), optional :: mean(:)
real(kind=dp) :: v(1)
v = mahalanobis_from_cholesky_mat(reshape(x, [1, size(x)]), cholesky_factor, mean)
d2 = v(1)
end function mahalanobis_from_cholesky_vec

!> squared Mahalanobis distances (r - mu)^T Sigma^-1 (r - mu) of the rows of x
function squared_mahalanobis_dist_mat(x, covariance, mean, ridge_scale, max_tries, stat) &
   result(d2)
real(kind=dp), intent(in) :: x(:, :), covariance(:, :)
real(kind=dp), intent(in), optional :: mean(:), ridge_scale
integer, intent(in), optional :: max_tries
integer, intent(out), optional :: stat
real(kind=dp) :: d2(size(x, 1))
real(kind=dp), allocatable :: l(:, :)
d2 = nan()
l = safe_cholesky(covariance, ridge_scale, max_tries, stat)
if (failed(stat)) return
d2 = mahalanobis_from_cholesky_mat(x, l, mean)
end function squared_mahalanobis_dist_mat

real(kind=dp) function squared_mahalanobis_dist_vec(x, covariance, mean, ridge_scale, &
   max_tries, stat) result(d2)
real(kind=dp), intent(in) :: x(:), covariance(:, :)
real(kind=dp), intent(in), optional :: mean(:), ridge_scale
integer, intent(in), optional :: max_tries
integer, intent(out), optional :: stat
real(kind=dp) :: v(1)
v = squared_mahalanobis_dist_mat(reshape(x, [1, size(x)]), covariance, mean, ridge_scale, &
   max_tries, stat)
d2 = v(1)
end function squared_mahalanobis_dist_vec

!> weighted Pearson correlation of two vectors over their jointly finite entries
!> (with positive finite weight); NaN if fewer than min_count (default 3) observations or a
!> denominator <= eps (default 1e-12)
real(kind=dp) function cs_pearson_1d(a, b, weights, min_count, eps) result(corr)
real(kind=dp), intent(in) :: a(:), b(:)
real(kind=dp), intent(in), optional :: weights(:)
integer, intent(in), optional :: min_count
real(kind=dp), intent(in), optional :: eps
real(kind=dp), allocatable :: w(:), aa(:), bb(:)
logical, allocatable :: valid(:)
real(kind=dp) :: ws, am, bm, cov, va, vb, denom, ep
integer :: mc, nv
mc = 3
ep = 1.0e-12_dp
if (present(min_count)) mc = min_count
if (present(eps)) ep = eps
valid = is_finite(a) .and. is_finite(b)
if (present(weights)) then
   w = weights
   valid = valid .and. is_finite(w)
   where (valid) valid = w > 0.0_dp
   where (.not. valid) w = 0.0_dp
else
   allocate (w(size(a)))
   w = merge(1.0_dp, 0.0_dp, valid)
end if
nv = count(valid)
ws = sum(w)
aa = merge(a, 0.0_dp, valid)
bb = merge(b, 0.0_dp, valid)
am = sum(w*aa)/ws
bm = sum(w*bb)/ws
aa = merge(aa - am, 0.0_dp, valid)
bb = merge(bb - bm, 0.0_dp, valid)
cov = sum(w*aa*bb)
va = sum(w*aa**2)
vb = sum(w*bb**2)
denom = sqrt(va*vb)
if (denom > ep) then
   corr = cov/denom
else
   corr = nan()
end if
if (nv < mc) corr = nan()
end function cs_pearson_1d

!> cross-sectional Pearson correlation of the columns (dim = 1, default) or rows (dim = 2)
!> of a and b; weights are given along dim (weights) or with the shape of a (weight_matrix)
function cs_pearson_2d(a, b, weights, dim, min_count, eps, weight_matrix) result(corr)
real(kind=dp), intent(in) :: a(:, :), b(:, :)
real(kind=dp), intent(in), optional :: weights(:)
integer, intent(in), optional :: dim, min_count
real(kind=dp), intent(in), optional :: eps
real(kind=dp), intent(in), optional :: weight_matrix(:, :)
real(kind=dp), allocatable :: corr(:)
integer :: d, j
d = 1
if (present(dim)) d = dim
if (d == 1) then
   allocate (corr(size(a, 2)))
   do j = 1, size(a, 2)
      if (present(weight_matrix)) then
         corr(j) = cs_pearson_1d(a(:, j), b(:, j), weight_matrix(:, j), min_count, eps)
      else
         corr(j) = cs_pearson_1d(a(:, j), b(:, j), weights, min_count, eps)
      end if
   end do
else
   allocate (corr(size(a, 1)))
   do j = 1, size(a, 1)
      if (present(weight_matrix)) then
         corr(j) = cs_pearson_1d(a(j, :), b(j, :), weight_matrix(j, :), min_count, eps)
      else
         corr(j) = cs_pearson_1d(a(j, :), b(j, :), weights, min_count, eps)
      end if
   end do
end if
end function cs_pearson_2d

!> cross-sectional weighted Pearson correlation of a(t, n) with each series of b(t, n, k)
!> over the asset axis, giving (t, k) (skfolio's 2D/3D fast path); weights of shape (n) or
!> (t, n) through weights or weight_matrix
function cs_pearson_2d_3d(a, b, weights, min_count, eps, weight_matrix) result(corr)
real(kind=dp), intent(in) :: a(:, :), b(:, :, :)
real(kind=dp), intent(in), optional :: weights(:)
integer, intent(in), optional :: min_count
real(kind=dp), intent(in), optional :: eps
real(kind=dp), intent(in), optional :: weight_matrix(:, :)
real(kind=dp), allocatable :: corr(:, :)
real(kind=dp), allocatable :: aw(:), ac(:), bc(:)
logical, allocatable :: af(:), bf(:), eff(:)
real(kind=dp) :: aws, acenter, nvalid, wsum, bcenter, asum, asq, bsum, bsq, cross, cov, &
   avar, bvar, denom, ep
integer :: t, k, nt, na, mc
mc = 3
ep = 1.0e-12_dp
if (present(min_count)) mc = min_count
if (present(eps)) ep = eps
nt = size(a, 1)
na = size(a, 2)
allocate (corr(nt, size(b, 3)), aw(na))
do t = 1, nt
   af = is_finite(a(t, :))
   if (present(weights) .or. present(weight_matrix)) then
      if (present(weight_matrix)) then
         aw = weight_matrix(t, :)
      else
         aw = weights
      end if
      eff = is_finite(aw) .and. af
      where (eff) eff = aw > 0.0_dp
      aw = merge(aw, 0.0_dp, eff)
   else
      eff = af
      aw = merge(1.0_dp, 0.0_dp, af)
   end if
   aws = sum(aw)
   acenter = safe_divide(sum(merge(aw*a(t, :), 0.0_dp, af)), aws, 0.0_dp)
   ac = merge(a(t, :) - acenter, 0.0_dp, af)
   do k = 1, size(b, 3)
      bf = is_finite(b(t, :, k))
      nvalid = count(eff .and. bf)
      wsum = sum(merge(aw, 0.0_dp, bf))
      bc = merge(b(t, :, k), 0.0_dp, bf)
      bcenter = safe_divide(sum(aw*bc), wsum, 0.0_dp)
      bc = merge(bc - bcenter, 0.0_dp, bf)
      asum = sum(merge(aw*ac, 0.0_dp, bf))
      asq = sum(merge(aw*ac*ac, 0.0_dp, bf))
      bsum = sum(aw*bc)
      bsq = sum(aw*bc*bc)
      cross = sum(aw*ac*bc)
      cov = cross - safe_divide(asum*bsum, wsum, nan())
      avar = max(asq - safe_divide(asum**2, wsum, nan()), 0.0_dp)
      bvar = max(bsq - safe_divide(bsum**2, wsum, nan()), 0.0_dp)
      denom = sqrt(avar*bvar)
      corr(t, k) = safe_divide(cov, denom, nan(), ep)
      if (nvalid < mc .or. wsum <= ep .or. avar <= ep .or. bvar <= ep) corr(t, k) = nan()
      if (is_nan(avar) .or. is_nan(bvar)) corr(t, k) = nan()
   end do
end do
end function cs_pearson_2d_3d

!> 1-based average ranks of the finite values (ties get the average rank), NaN elsewhere
function cs_rank_1d(a) result(ranks)
real(kind=dp), intent(in) :: a(:)
real(kind=dp) :: ranks(size(a))
integer, allocatable :: idx(:), order(:)
real(kind=dp), allocatable :: v(:)
integer :: n, i, j, k
ranks = nan()
idx = pack([(i, i=1, size(a))], is_finite(a))
n = size(idx)
if (n == 0) return
v = a(idx)
order = argsort(v)
i = 1
do while (i <= n)
   j = i
   do while (j < n)
      if (v(order(j + 1)) /= v(order(i))) exit
      j = j + 1
   end do
   do k = i, j
      ranks(idx(order(k))) = 0.5_dp*(i + j)
   end do
   i = j + 1
end do
end function cs_rank_1d

!> cross-sectional ranks along dim (1: within each column, 2: within each row)
function cs_rank_2d(a, dim) result(ranks)
real(kind=dp), intent(in) :: a(:, :)
integer, intent(in) :: dim
real(kind=dp) :: ranks(size(a, 1), size(a, 2))
integer :: j
if (dim == 1) then
   do j = 1, size(a, 2)
      ranks(:, j) = cs_rank_1d(a(:, j))
   end do
else
   do j = 1, size(a, 1)
      ranks(j, :) = cs_rank_1d(a(j, :))
   end do
end if
end function cs_rank_2d

!> Spearman rank correlation of two vectors over their jointly finite entries
real(kind=dp) function cs_spearman_1d(a, b, min_count, eps) result(corr)
real(kind=dp), intent(in) :: a(:), b(:)
integer, intent(in), optional :: min_count
real(kind=dp), intent(in), optional :: eps
logical, allocatable :: valid(:)
valid = is_finite(a) .and. is_finite(b)
corr = cs_pearson_1d(cs_rank_1d(merge(a, nan(), valid)), cs_rank_1d(merge(b, nan(), valid)), &
   min_count=min_count, eps=eps)
end function cs_spearman_1d

!> cross-sectional Spearman correlation along dim (1: columns, default; 2: rows)
function cs_spearman_2d(a, b, dim, min_count, eps) result(corr)
real(kind=dp), intent(in) :: a(:, :), b(:, :)
integer, intent(in), optional :: dim, min_count
real(kind=dp), intent(in), optional :: eps
real(kind=dp), allocatable :: corr(:)
integer :: d, j
d = 1
if (present(dim)) d = dim
if (d == 1) then
   allocate (corr(size(a, 2)))
   do j = 1, size(a, 2)
      corr(j) = cs_spearman_1d(a(:, j), b(:, j), min_count, eps)
   end do
else
   allocate (corr(size(a, 1)))
   do j = 1, size(a, 1)
      corr(j) = cs_spearman_1d(a(j, :), b(j, :), min_count, eps)
   end do
end if
end function cs_spearman_2d

!> inverse-volatility weights w_i proportional to 1/sigma_i, summing to one
function inverse_volatility_weights(covariance) result(w)
real(kind=dp), intent(in) :: covariance(:, :)
real(kind=dp) :: w(size(covariance, 1))
integer :: i
do i = 1, size(w)
   w(i) = 1.0_dp/sqrt(max(covariance(i, i), numerical_threshold))
end do
w = w/sum(w)
end function inverse_volatility_weights

!> forward H-period mean return y_t = mean(X_{t+lag}, ..., X_{t+lag+H-1}) ignoring NaN;
!> the last lag + horizon - 1 rows are NaN
function forward_mean_return(x, horizon, lag, stat) result(y)
real(kind=dp), intent(in) :: x(:, :)
integer, intent(in), optional :: horizon, lag
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
integer :: h, l, n, t, s, j, gap
real(kind=dp) :: sm, cnt
h = 5
l = 1
if (present(horizon)) h = horizon
if (present(lag)) l = lag
if (present(stat)) stat = skf_ok
n = size(x, 1)
allocate (y(n, size(x, 2)))
y = nan()
if (h < 1 .or. l < 0) then
   call raise_error(skf_value_error, 'horizon must be >= 1 and lag >= 0', stat)
   return
end if
gap = l + h - 1
do j = 1, size(x, 2)
   do t = 1, n - gap
      sm = 0.0_dp
      cnt = 0.0_dp
      do s = t + l, t + l + h - 1
         if (is_finite(x(s, j))) then
            sm = sm + x(s, j)
            cnt = cnt + 1.0_dp
         end if
      end do
      y(t, j) = safe_divide(sm, cnt, nan())
   end do
end do
end function forward_mean_return

!> market (weight-normalized) return of each observation over the eligible assets
function market_returns(asset_returns, weights, estimation_mask, stat) result(r)
real(kind=dp), intent(in) :: asset_returns(:, :), weights(:, :)
logical, intent(in), optional :: estimation_mask(:, :)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: r(:)
logical, allocatable :: valid(:, :)
real(kind=dp), allocatable :: w(:)
integer :: t
if (present(stat)) stat = skf_ok
allocate (r(size(asset_returns, 1)))
r = nan()
if (any(shape(weights) /= shape(asset_returns))) then
   call raise_error(skf_value_error, 'weights must have the same shape as asset_returns', stat)
   return
end if
valid = is_finite(asset_returns) .and. is_finite(weights)
if (present(estimation_mask)) valid = valid .and. estimation_mask
do t = 1, size(asset_returns, 1)
   w = merge(weights(t, :), 0.0_dp, valid(t, :))
   if (.not. sum(w) > 0.0_dp) then
      call raise_error(skf_value_error, 'Market return is undefined because no estimable '// &
         'asset has finite returns and finite positive total weight', stat)
      return
   end if
   r(t) = sum(w/sum(w)*merge(asset_returns(t, :), 0.0_dp, valid(t, :)))
end do
end function market_returns

!> digamma function psi(x) for x > 0 (recurrence and asymptotic series)
elemental real(kind=dp) function digamma(x) result(psi)
real(kind=dp), intent(in) :: x
real(kind=dp) :: y, f
psi = 0.0_dp
y = x
do while (y < 10.0_dp)
   psi = psi - 1.0_dp/y
   y = y + 1.0_dp
end do
f = 1.0_dp/(y*y)
psi = psi + log(y) - 0.5_dp/y - f*(1.0_dp/12 - f*(1.0_dp/120 - f*(1.0_dp/252 - f*(1.0_dp/240 &
   - f*(1.0_dp/132 - f*691.0_dp/32760)))))
end function digamma

end module skf_stats

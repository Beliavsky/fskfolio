!> Translation of skfolio/uncertainty_set (_model/_uncertainty_set.py, _base.py, _empirical.py,
!> _bootstrap.py, _orthogonal.py): ellipsoidal uncertainty sets of the expected returns and of
!> the covariance, used by the robust MeanRisk optimizations.
!>
!> - uncertainty_set: {x : ||G^{-1}(x - x0)||_norm <= radius} described by radius, geometry G
!>   and norm (the convex problems use the dual norm of G'w);
!> - compact_covariance_uncertainty_set: the factor-orthogonal covariance set (radius,
!>   metric_sqrt, basis).
!>
!> The bootstrap estimators draw stationary-bootstrap samples with skf_bootstrap, whose
!> generator reproduces numpy's RandomState: with the same `seed` the samples are skfolio's.
!> The draws may also be given explicitly in the component `indices` (1-based row indices,
!> shape (n_observations, n_bootstrap_samples)).
!>
!> The orthogonal estimators need the factor-model internals (effective loading matrix,
!> cross-sectional weights, idiosyncratic variances), which are given as components
!> (`loading_matrix`, `cs_weights`, `idio_variance`) instead of being read from a fitted
!> factor-model prior.
module skf_uncertainty_set
use skf_kinds, only: dp, raise_error, skf_value_error, is_finite
use skf_linalg, only: eigh
use skf_brent, only: brentq
use skf_prior_base, only: base_prior, return_distribution
use skf_empirical_prior, only: empirical_prior
use skf_bootstrap, only: stationary_bootstrap_indices
implicit none
private
public :: uncertainty_set, compact_covariance_uncertainty_set, &
   base_mu_uncertainty_set, base_covariance_uncertainty_set, &
   empirical_mu_uncertainty_set, empirical_covariance_uncertainty_set, &
   bootstrap_mu_uncertainty_set, bootstrap_covariance_uncertainty_set, &
   orthogonal_mu_uncertainty_set, orthogonal_covariance_uncertainty_set, &
   chi2_ppf, sqrtm_psd, shape_identity, shape_idio_variance

integer, parameter :: shape_identity = 1, shape_idio_variance = 2

!> ellipsoidal uncertainty set (UncertaintySet)
type :: uncertainty_set
   real(kind=dp) :: radius = 0.0_dp
   real(kind=dp), allocatable :: geometry(:, :)   !< (n, k)
   real(kind=dp) :: norm = 2.0_dp
contains
   procedure :: dual_norm => us_dual_norm
end type uncertainty_set

!> CompactCovarianceUncertaintySet: covariance perturbations orthogonal to a factor basis
type :: compact_covariance_uncertainty_set
   real(kind=dp) :: radius = 0.0_dp
   real(kind=dp), allocatable :: metric_sqrt(:)   !< (n)
   real(kind=dp), allocatable :: basis(:, :)      !< (n, rank)
end type compact_covariance_uncertainty_set

!> base of the expected-returns uncertainty set estimators
type, abstract :: base_mu_uncertainty_set
   class(base_prior), allocatable :: prior_estimator   !< default EmpiricalPrior
   type(uncertainty_set) :: uncertainty_set            !< fitted set
contains
   procedure(mu_fit_iface), deferred :: fit
end type base_mu_uncertainty_set

!> base of the covariance uncertainty set estimators; the fitted set is uncertainty_set, or
!> compact_set when is_compact
type, abstract :: base_covariance_uncertainty_set
   class(base_prior), allocatable :: prior_estimator
   type(uncertainty_set) :: uncertainty_set
   type(compact_covariance_uncertainty_set) :: compact_set
   logical :: is_compact = .false.
contains
   procedure(cov_fit_iface), deferred :: fit
end type base_covariance_uncertainty_set

abstract interface
   !> fit on returns x (and optional y); return_distribution is the optimizer's distribution
   !> (used by the orthogonal sets only)
   subroutine mu_fit_iface(self, x, y, rd, stat)
      import :: base_mu_uncertainty_set, dp, return_distribution
      class(base_mu_uncertainty_set), intent(inout) :: self
      real(kind=dp), intent(in) :: x(:, :)
      real(kind=dp), intent(in), optional :: y(:, :)
      type(return_distribution), intent(in), optional :: rd
      integer, intent(out), optional :: stat
   end subroutine mu_fit_iface
   subroutine cov_fit_iface(self, x, y, rd, stat)
      import :: base_covariance_uncertainty_set, dp, return_distribution
      class(base_covariance_uncertainty_set), intent(inout) :: self
      real(kind=dp), intent(in) :: x(:, :)
      real(kind=dp), intent(in), optional :: y(:, :)
      type(return_distribution), intent(in), optional :: rd
      integer, intent(out), optional :: stat
   end subroutine cov_fit_iface
end interface

!> EmpiricalMuUncertaintySet
type, extends(base_mu_uncertainty_set) :: empirical_mu_uncertainty_set
   real(kind=dp) :: confidence_level = 0.95_dp
   logical :: diagonal = .true.
   real(kind=dp) :: n_eff_param = 0.0_dp     !< n_eff (<= 0: None, the number of observations)
   real(kind=dp) :: n_eff = 0.0_dp           !< fitted n_eff_
contains
   procedure :: fit => emp_mu_fit
end type empirical_mu_uncertainty_set

!> EmpiricalCovarianceUncertaintySet
type, extends(base_covariance_uncertainty_set) :: empirical_covariance_uncertainty_set
   real(kind=dp) :: confidence_level = 0.95_dp
   logical :: diagonal = .true.
   real(kind=dp) :: n_eff_param = 0.0_dp
   real(kind=dp) :: n_eff = 0.0_dp
contains
   procedure :: fit => emp_cov_fit
end type empirical_covariance_uncertainty_set

!> BootstrapMuUncertaintySet
type, extends(base_mu_uncertainty_set) :: bootstrap_mu_uncertainty_set
   real(kind=dp) :: confidence_level = 0.95_dp
   logical :: diagonal = .true.
   integer :: n_bootstrap_samples = 1000
   real(kind=dp) :: block_size = 0.0_dp      !< <= 0: None (Politis-White estimate)
   integer :: seed = -1                      !< < 0: None
   integer, allocatable :: indices(:, :)     !< optional explicit draws (n_obs, n_samples)
contains
   procedure :: fit => boot_mu_fit
end type bootstrap_mu_uncertainty_set

!> BootstrapCovarianceUncertaintySet
type, extends(base_covariance_uncertainty_set) :: bootstrap_covariance_uncertainty_set
   real(kind=dp) :: confidence_level = 0.95_dp
   logical :: diagonal = .true.
   integer :: n_bootstrap_samples = 1000
   real(kind=dp) :: block_size = 0.0_dp
   integer :: seed = -1
   integer, allocatable :: indices(:, :)
contains
   procedure :: fit => boot_cov_fit
end type bootstrap_covariance_uncertainty_set

!> OrthogonalMuUncertaintySet (factor-model internals given as components)
type, extends(base_mu_uncertainty_set) :: orthogonal_mu_uncertainty_set
   real(kind=dp) :: confidence_level = 0.95_dp
   integer :: uncertainty_shape = shape_identity
   real(kind=dp), allocatable :: loading_matrix(:, :)  !< effective loading matrix (n, k)
   real(kind=dp), allocatable :: cs_weights(:)         !< unallocated: no weighting
   real(kind=dp), allocatable :: idio_variance(:)      !< for shape_idio_variance
contains
   procedure :: fit => orth_mu_fit
end type orthogonal_mu_uncertainty_set

!> OrthogonalCovarianceUncertaintySet (factor-model internals given as components)
type, extends(base_covariance_uncertainty_set) :: orthogonal_covariance_uncertainty_set
   real(kind=dp) :: radius = 1.0_dp
   real(kind=dp), allocatable :: loading_matrix(:, :)
   real(kind=dp), allocatable :: cs_weights(:)
contains
   procedure :: fit => orth_cov_fit
end type orthogonal_covariance_uncertainty_set

contains

real(kind=dp) function us_dual_norm(self) result(d)
class(uncertainty_set), intent(in) :: self
if (self%norm == 1.0_dp) then
   d = huge(1.0_dp)
else if (self%norm >= huge(1.0_dp)) then
   d = 1.0_dp
else
   d = self%norm/(self%norm - 1.0_dp)
end if
end function us_dual_norm

! ---------------------------------------------------------------- helpers

subroutine fit_prior(prior, x, y, rd, stat)
class(base_prior), allocatable, intent(inout) :: prior
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
type(return_distribution), intent(out) :: rd
integer, intent(out) :: stat
if (.not. allocated(prior)) allocate (empirical_prior :: prior)
call prior%fit(x, y, stat)
if (stat /= 0) return
rd = prior%return_distribution
end subroutine fit_prior

!> principal square root of a symmetric positive semidefinite matrix (negative eigenvalues
!> from rounding are set to zero)
function sqrtm_psd(a) result(s)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), allocatable :: s(:, :)
real(kind=dp), allocatable :: w(:), v(:, :)
integer :: n, i
n = size(a, 1)
allocate (w(n), v(n, n), s(n, n))
call eigh(a, w, v)
do i = 1, n
   v(:, i) = v(:, i)*sqrt(sqrt(max(w(i), 0.0_dp)))
end do
s = matmul(v, transpose(v))
end function sqrtm_psd

function diag(v) result(a)
real(kind=dp), intent(in) :: v(:)
real(kind=dp), allocatable :: a(:, :)
integer :: i
allocate (a(size(v), size(v)))
a = 0.0_dp
do i = 1, size(v)
   a(i, i) = v(i)
end do
end function diag

!> sample covariance of the columns of x (ddof = 1)
function cov_ddof1(x) result(c)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), allocatable :: c(:, :), xc(:, :)
integer :: n, j
n = size(x, 1)
xc = x
do j = 1, size(x, 2)
   xc(:, j) = x(:, j) - sum(x(:, j))/n
end do
c = matmul(transpose(xc), xc)/real(n - 1, dp)
end function cov_ddof1

!> sample variance of each column (ddof = 1)
function var_ddof1(x) result(v)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), allocatable :: v(:)
integer :: n, j
n = size(x, 1)
allocate (v(size(x, 2)))
do j = 1, size(x, 2)
   v(j) = sum((x(:, j) - sum(x(:, j))/n)**2)/real(n - 1, dp)
end do
end function var_ddof1

!> regularized lower incomplete gamma function P(a, x)
real(kind=dp) function gammainc(a, x) result(p)
real(kind=dp), intent(in) :: a, x
real(kind=dp) :: ap, s, del, b, c, d, h, an, lg
integer :: i
real(kind=dp), parameter :: tiny_ = 1.0e-300_dp, eps = 1.0e-16_dp
if (x <= 0.0_dp) then
   p = 0.0_dp
   return
end if
lg = -x + a*log(x) - log_gamma(a)
if (x < a + 1.0_dp) then
   ap = a
   s = 1.0_dp/a
   del = s
   do i = 1, 100000
      ap = ap + 1.0_dp
      del = del*x/ap
      s = s + del
      if (abs(del) < abs(s)*eps) exit
   end do
   p = s*exp(lg)
else
   b = x + 1.0_dp - a
   c = 1.0_dp/tiny_
   d = 1.0_dp/b
   h = d
   do i = 1, 100000
      an = -i*(i - a)
      b = b + 2.0_dp
      d = an*d + b
      if (abs(d) < tiny_) d = tiny_
      c = b + an/c
      if (abs(c) < tiny_) c = tiny_
      d = 1.0_dp/d
      del = d*c
      h = h*del
      if (abs(del - 1.0_dp) < eps) exit
   end do
   p = 1.0_dp - exp(lg)*h
end if
end function gammainc

!> quantile function of the chi-squared distribution with df degrees of freedom
real(kind=dp) function chi2_ppf(q, df) result(x)
real(kind=dp), intent(in) :: q
integer, intent(in) :: df
real(kind=dp) :: hi
if (q <= 0.0_dp) then
   x = 0.0_dp
   return
end if
hi = real(df, dp) + 10.0_dp*sqrt(2.0_dp*df) + 50.0_dp
do while (gammainc(0.5_dp*df, 0.5_dp*hi) < q)
   hi = 2.0_dp*hi
end do
x = brentq(f, 0.0_dp, hi, xtol=1.0e-14_dp, rtol=1.0e-15_dp, maxiter=500)
contains
   real(kind=dp) function f(t)
   real(kind=dp), intent(in) :: t
   f = gammainc(0.5_dp*df, 0.5_dp*t) - q
   end function f
end function chi2_ppf

subroutine get_indices(indices, returns, n_samples, block_size, seed, idx, stat)
integer, allocatable, intent(in) :: indices(:, :)
real(kind=dp), intent(in) :: returns(:, :)
integer, intent(in) :: n_samples, seed
real(kind=dp), intent(in) :: block_size
integer, allocatable, intent(out) :: idx(:, :)
integer, intent(out) :: stat
stat = 0
if (allocated(indices)) then
   if (size(indices, 1) /= size(returns, 1) .or. any(indices < 1) .or. &
      any(indices > size(returns, 1))) then
      call raise_error(skf_value_error, '`indices` must be of shape (n_observations, '// &
         'n_bootstrap_samples) with values in 1..n_observations', stat)
      return
   end if
   idx = indices
else if (block_size > 0.0_dp .and. seed >= 0) then
   idx = stationary_bootstrap_indices(returns, n_samples, block_size=block_size, seed=seed)
else if (block_size > 0.0_dp) then
   idx = stationary_bootstrap_indices(returns, n_samples, block_size=block_size)
else if (seed >= 0) then
   idx = stationary_bootstrap_indices(returns, n_samples, seed=seed)
else
   idx = stationary_bootstrap_indices(returns, n_samples)
end if
end subroutine get_indices

! ---------------------------------------------------------------- empirical

subroutine emp_mu_fit(self, x, y, rd, stat)
class(empirical_mu_uncertainty_set), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
type(return_distribution), intent(in), optional :: rd
integer, intent(out), optional :: stat
type(return_distribution) :: dist
integer :: st, n, i
call fit_prior(self%prior_estimator, x, y, dist, st)
if (present(stat)) stat = st
if (st /= 0) return
n = size(dist%mu)
self%n_eff = real(size(dist%returns, 1), dp)
if (self%n_eff_param > 0.0_dp) self%n_eff = self%n_eff_param
self%uncertainty_set%radius = sqrt(chi2_ppf(self%confidence_level, n))
self%uncertainty_set%norm = 2.0_dp
if (self%diagonal) then
   self%uncertainty_set%geometry = diag([(sqrt(dist%covariance(i, i)/self%n_eff), i=1, n)])
else
   self%uncertainty_set%geometry = sqrtm_psd(dist%covariance/self%n_eff)
end if
end subroutine emp_mu_fit

subroutine emp_cov_fit(self, x, y, rd, stat)
class(empirical_covariance_uncertainty_set), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
type(return_distribution), intent(in), optional :: rd
integer, intent(out), optional :: stat
type(return_distribution) :: dist
real(kind=dp), allocatable :: cd(:), sd(:), kr(:, :), shp(:, :)
integer :: st, n, i, j, k, l
call fit_prior(self%prior_estimator, x, y, dist, st)
if (present(stat)) stat = st
if (st /= 0) return
n = size(dist%mu)
self%is_compact = .false.
self%n_eff = real(size(dist%returns, 1), dp)
if (self%n_eff_param > 0.0_dp) self%n_eff = self%n_eff_param
self%uncertainty_set%radius = sqrt(chi2_ppf(self%confidence_level, n**2))
self%uncertainty_set%norm = 2.0_dp
if (self%diagonal) then
   cd = [(dist%covariance(i, i), i=1, n)]
   allocate (sd(n*n))
   do i = 1, n
      do j = 1, n
         sd((i - 1)*n + j) = cd(i)*cd(j)/self%n_eff
      end do
   end do
   do i = 1, n
      sd((i - 1)*(n + 1) + 1) = 2.0_dp*sd((i - 1)*(n + 1) + 1)
   end do
   self%uncertainty_set%geometry = diag(sqrt(sd))
else
   ! (I + K) kron(C, C) / n_eff, K the commutation matrix: entry ((i,j),(k,l)) of
   ! kron(C,C) is C(i,k) C(j,l) (row-major pairs as numpy's kron); K permutes (i,j)->(j,i)
   allocate (kr(n*n, n*n), shp(n*n, n*n))
   do i = 1, n
      do j = 1, n
         do k = 1, n
            do l = 1, n
               kr((i - 1)*n + j, (k - 1)*n + l) = dist%covariance(i, k)*dist%covariance(j, l)
            end do
         end do
      end do
   end do
   do i = 1, n
      do j = 1, n
         shp((i - 1)*n + j, :) = kr((i - 1)*n + j, :) + kr((j - 1)*n + i, :)
      end do
   end do
   self%uncertainty_set%geometry = sqrtm_psd(0.5_dp*(shp + transpose(shp))/self%n_eff)
end if
end subroutine emp_cov_fit

! ---------------------------------------------------------------- bootstrap

subroutine boot_mu_fit(self, x, y, rd, stat)
class(bootstrap_mu_uncertainty_set), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
type(return_distribution), intent(in), optional :: rd
integer, intent(out), optional :: stat
type(return_distribution) :: dist
integer, allocatable :: idx(:, :)
real(kind=dp), allocatable :: dev(:, :)
integer :: st, n, i, j, nobs
call fit_prior(self%prior_estimator, x, y, dist, st)
if (present(stat)) stat = st
if (st /= 0) return
n = size(dist%mu)
nobs = size(dist%returns, 1)
self%uncertainty_set%radius = sqrt(chi2_ppf(self%confidence_level, n))
self%uncertainty_set%norm = 2.0_dp
call get_indices(self%indices, dist%returns, self%n_bootstrap_samples, self%block_size, &
   self%seed, idx, st)
if (present(stat)) stat = st
if (st /= 0) return
allocate (dev(size(idx, 2), n))
do i = 1, size(idx, 2)
   do j = 1, n
      dev(i, j) = sum(dist%returns(idx(:, i), j))/nobs - dist%mu(j)
   end do
end do
if (self%diagonal) then
   self%uncertainty_set%geometry = diag(sqrt(var_ddof1(dev)))
else
   self%uncertainty_set%geometry = sqrtm_psd(cov_ddof1(dev))
end if
end subroutine boot_mu_fit

subroutine boot_cov_fit(self, x, y, rd, stat)
class(bootstrap_covariance_uncertainty_set), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
type(return_distribution), intent(in), optional :: rd
integer, intent(out), optional :: stat
type(return_distribution) :: dist
integer, allocatable :: idx(:, :)
real(kind=dp), allocatable :: dev(:, :), c(:, :)
integer :: st, n, i
call fit_prior(self%prior_estimator, x, y, dist, st)
if (present(stat)) stat = st
if (st /= 0) return
n = size(dist%mu)
self%is_compact = .false.
self%uncertainty_set%radius = sqrt(chi2_ppf(self%confidence_level, n**2))
self%uncertainty_set%norm = 2.0_dp
call get_indices(self%indices, dist%returns, self%n_bootstrap_samples, self%block_size, &
   self%seed, idx, st)
if (present(stat)) stat = st
if (st /= 0) return
allocate (dev(size(idx, 2), n*n))
do i = 1, size(idx, 2)
   c = cov_ddof1(dist%returns(idx(:, i), :))
   dev(i, :) = reshape(c, [n*n])
end do
if (self%diagonal) then
   self%uncertainty_set%geometry = diag(sqrt(var_ddof1(dev)))
else
   self%uncertainty_set%geometry = sqrtm_psd(cov_ddof1(dev))
end if
end subroutine boot_cov_fit

! ---------------------------------------------------------------- orthogonal

!> orthonormal basis of the column space of a (n, k) of rank above the SVD tolerance of scipy
!> (max(shape) * eps * largest singular value), from the eigendecomposition of a'a
function factor_basis(a) result(u)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), allocatable :: u(:, :)
real(kind=dp), allocatable :: w(:), v(:, :), s(:)
real(kind=dp) :: tol
integer :: k, i, r
k = size(a, 2)
allocate (w(k), v(k, k))
call eigh(matmul(transpose(a), a), w, v)
s = sqrt(max(w, 0.0_dp))
if (k == 0) then
   allocate (u(size(a, 1), 0))
   return
end if
tol = max(size(a, 1), size(a, 2))*epsilon(1.0_dp)*maxval(s)
r = count(s > tol)
allocate (u(size(a, 1), r))
r = 0
do i = 1, k
   if (s(i) > tol) then
      r = r + 1
      u(:, r) = matmul(a, v(:, i))/s(i)
   end if
end do
u = gram_schmidt(u)
end function factor_basis

!> orthonormalized columns (modified Gram-Schmidt, twice)
function gram_schmidt(a) result(q)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), allocatable :: q(:, :)
integer :: j, i, pass
q = a
do j = 1, size(q, 2)
   do pass = 1, 2
      do i = 1, j - 1
         q(:, j) = q(:, j) - dot_product(q(:, i), q(:, j))*q(:, i)
      end do
   end do
   q(:, j) = q(:, j)/norm2(q(:, j))
end do
end function gram_schmidt

subroutine check_factor_inputs(loading, cs_weights, ws, stat)
real(kind=dp), allocatable, intent(in) :: loading(:, :), cs_weights(:)
real(kind=dp), allocatable, intent(out) :: ws(:)
integer, intent(out) :: stat
stat = 0
if (.not. allocated(loading)) then
   call raise_error(skf_value_error, 'The orthogonal uncertainty sets require the factor '// &
      'model: set `loading_matrix` (and `cs_weights`) before fitting.', stat)
   return
end if
allocate (ws(size(loading, 1)))
ws = 1.0_dp
if (allocated(cs_weights)) then
   if (size(cs_weights) /= size(loading, 1)) then
      call raise_error(skf_value_error, '`cs_weighting` produced invalid weights.', stat)
      return
   end if
   if (any(.not. is_finite(cs_weights)) .or. any(cs_weights <= 0.0_dp)) then
      call raise_error(skf_value_error, 'Cross-sectional weights must be finite and positive.', &
         stat)
      return
   end if
   ws = sqrt(cs_weights)
end if
end subroutine check_factor_inputs

subroutine orth_mu_fit(self, x, y, rd, stat)
class(orthogonal_mu_uncertainty_set), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
type(return_distribution), intent(in), optional :: rd
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: ws(:), ub(:, :), proj(:, :), ortho(:, :), w(:), v(:, :), &
   ob(:, :), keepv(:, :), pv(:, :)
real(kind=dp) :: tol
integer :: st, n, i, r
if (present(stat)) stat = 0
if (self%confidence_level <= 0.0_dp .or. self%confidence_level >= 1.0_dp) then
   call raise_error(skf_value_error, '`confidence_level` must be a float in (0, 1).', stat)
   return
end if
call check_factor_inputs(self%loading_matrix, self%cs_weights, ws, st)
if (present(stat)) stat = st
if (st /= 0) return
n = size(self%loading_matrix, 1)
ub = factor_basis(spread(ws, 2, size(self%loading_matrix, 2))*self%loading_matrix)
proj = -matmul(ub, transpose(ub))
do i = 1, n
   proj(i, i) = proj(i, i) + 1.0_dp
end do
ortho = proj/spread(ws, 2, n)
allocate (w(n), v(n, n))
call eigh(matmul(transpose(ortho), ortho), w, v)
tol = max(n*epsilon(1.0_dp), n*maxval(abs(w))*epsilon(1.0_dp))
r = count(w > tol)
self%uncertainty_set%norm = 2.0_dp
if (r == 0) then
   self%uncertainty_set%radius = 0.0_dp
   allocate (self%uncertainty_set%geometry(n, 1))
   self%uncertainty_set%geometry = 0.0_dp
   return
end if
keepv = v(:, pack([(i, i=1, n)], w > tol))
ob = gram_schmidt(matmul(ortho, keepv))
if (self%uncertainty_shape == shape_idio_variance) then
   if (.not. allocated(self%idio_variance)) then
      call raise_error(skf_value_error, '`idio_variance` is required with '// &
         'uncertainty_shape=idio_variance', stat)
      return
   end if
   pv = matmul(transpose(ob), spread(self%idio_variance, 2, r)*ob)
   self%uncertainty_set%geometry = matmul(ob, sqrtm_psd(pv))
else
   self%uncertainty_set%geometry = ob
end if
self%uncertainty_set%radius = sqrt(chi2_ppf(self%confidence_level, r))
end subroutine orth_mu_fit

subroutine orth_cov_fit(self, x, y, rd, stat)
class(orthogonal_covariance_uncertainty_set), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
type(return_distribution), intent(in), optional :: rd
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: ws(:)
integer :: st
if (present(stat)) stat = 0
if (.not. is_finite(self%radius) .or. self%radius < 0.0_dp) then
   call raise_error(skf_value_error, '`radius` must be a non-negative float.', stat)
   return
end if
call check_factor_inputs(self%loading_matrix, self%cs_weights, ws, st)
if (present(stat)) stat = st
if (st /= 0) return
self%is_compact = .true.
self%compact_set%radius = self%radius
self%compact_set%metric_sqrt = 1.0_dp/ws
self%compact_set%basis = factor_basis(spread(ws, 2, size(self%loading_matrix, 2))* &
   self%loading_matrix)
end subroutine orth_cov_fit

end module skf_uncertainty_set

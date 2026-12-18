!> Translation of skfolio/moments/covariance: _empirical_covariance.py, _gerber_covariance.py,
!> _denoise_covariance.py, _detone_covariance.py, _ledoit_wolf.py, _oas.py,
!> _shrunk_covariance.py, _geodesic_shrinkage_covariance.py and _implied_covariance.py.
!> LedoitWolf, OAS and ShrunkCovariance follow scikit-learn's sklearn/covariance/
!> _shrunk_covariance.py (BSD-3-Clause), which skfolio wraps. The scipy L-BFGS-B fit of the
!> Marchenko-Pastur variance in DenoiseCovariance and sklearn's LinearRegression in
!> ImpliedCovariance are replaced by self-contained equivalents (a 1-D projected quasi-Newton
!> method with the same first step as L-BFGS-B, and least squares with an intercept).
!> GraphicalLassoCV is in skf_covariance_glasso, EWCovariance in skf_covariance_ew and
!> RegimeAdjustedEWCovariance in skf_covariance_regime.
module skf_covariance
use skf_kinds, only: dp, nan, is_finite, raise_error, skf_ok, skf_value_error
use skf_linalg, only: eigh, eye, inverse, lstsq
use skf_linalg_extra, only: eigvalsh, eigh_desc, generalized_eigh, linspace
use skf_stats, only: cov_to_corr, corr_to_cov, cov_nearest, assert_is_symmetric, failed
use skf_moments_base, only: base_covariance_estimator, window_start
implicit none
private
public :: empirical_covariance, gerber_covariance, denoise_covariance, detone_covariance, &
   ledoit_wolf, oas, shrunk_covariance, geodesic_shrinkage_covariance, implied_covariance, &
   geodesic_scaled_identity, geodesic_diagonal, geodesic_interpolation, &
   empirical_covariance_matrix, ledoit_wolf_shrinkage, shrunk_covariance_matrix, &
   annualization_factor_default

! GeodesicShrinkageTarget
integer, parameter :: geodesic_scaled_identity = 1, geodesic_diagonal = 2
real(kind=dp), parameter :: annualization_factor_default = 252.0_dp

!> EmpiricalCovariance: sample covariance (optionally on the last window_size observations,
!> with ddof and sample weights)
type, extends(base_covariance_estimator) :: empirical_covariance
   integer :: window_size = 0          !< 0 (None) uses all observations
   integer :: ddof = 1
   logical :: assume_centered = .false.
contains
   procedure :: fit => empirical_fit
end type empirical_covariance

!> GerberCovariance: Gerber statistic based covariance
type, extends(base_covariance_estimator) :: gerber_covariance
   integer :: window_size = 0
   real(kind=dp) :: threshold = 0.5_dp
   logical :: psd_variant = .true.
contains
   procedure :: fit => gerber_fit
end type gerber_covariance

!> DenoiseCovariance: Marchenko-Pastur eigenvalue denoising of the correlation of a
!> covariance estimator (default EmpiricalCovariance)
type, extends(base_covariance_estimator) :: denoise_covariance
   class(base_covariance_estimator), allocatable :: covariance_estimator
   real(kind=dp) :: mp_variance = 0.0_dp !< fitted Marchenko-Pastur variance (diagnostic)
   integer :: n_factors = 0              !< number of eigenvalues kept (diagnostic)
contains
   procedure :: fit => denoise_fit
end type denoise_covariance

!> DetoneCovariance: removal of the n_markets largest eigen-components of the correlation
type, extends(base_covariance_estimator) :: detone_covariance
   class(base_covariance_estimator), allocatable :: covariance_estimator
   integer :: n_markets = 1
contains
   procedure :: fit => detone_fit
end type detone_covariance

!> LedoitWolf shrinkage (scikit-learn's algorithm). store_precision and block_size are kept
!> for parity: skfolio does not store a precision and the block size does not change results.
type, extends(base_covariance_estimator) :: ledoit_wolf
   logical :: store_precision = .true.
   logical :: assume_centered = .false.
   integer :: block_size = 1000
   real(kind=dp) :: shrinkage = 0.0_dp   !< fitted shrinkage
contains
   procedure :: fit => ledoit_wolf_fit
end type ledoit_wolf

!> OAS: Oracle Approximating Shrinkage (scikit-learn's algorithm)
type, extends(base_covariance_estimator) :: oas
   logical :: store_precision = .true.
   logical :: assume_centered = .false.
   real(kind=dp) :: shrinkage = 0.0_dp   !< fitted shrinkage
contains
   procedure :: fit => oas_fit
end type oas

!> ShrunkCovariance: (1 - shrinkage) S + shrinkage trace(S)/n I
type, extends(base_covariance_estimator) :: shrunk_covariance
   logical :: store_precision = .true.
   logical :: assume_centered = .false.
   real(kind=dp) :: shrinkage = 0.1_dp
contains
   procedure :: fit => shrunk_fit
end type shrunk_covariance

!> GeodesicShrinkageCovariance: affine-invariant geodesic interpolation between a covariance
!> estimate and a target (scaled identity, diagonal, or target_matrix if allocated)
type, extends(base_covariance_estimator) :: geodesic_shrinkage_covariance
   class(base_covariance_estimator), allocatable :: covariance_estimator
   real(kind=dp) :: shrinkage = 0.1_dp
   integer :: target = geodesic_scaled_identity
   real(kind=dp), allocatable :: target_matrix(:, :) !< user target (SPD), overrides target
contains
   procedure :: fit => geodesic_fit
end type geodesic_shrinkage_covariance

!> ImpliedCovariance: prior correlation with volatilities predicted from implied volatilities
!> (regression of log realised vol on log implied and lagged realised vol, by least squares
!> as sklearn's LinearRegression), or implied vol / volatility_risk_premium_adj
type, extends(base_covariance_estimator) :: implied_covariance
   class(base_covariance_estimator), allocatable :: prior_covariance_estimator
   real(kind=dp) :: annualization_factor = annualization_factor_default
   integer :: window_size = 20
   logical :: fit_intercept = .true.   !< of the linear regressor
   !> scalar (size 1) or per-asset volatility risk premium adjustment; not allocated = None
   real(kind=dp), allocatable :: volatility_risk_premium_adj(:)
   real(kind=dp), allocatable :: pred_realised_vols(:), coefs(:, :), intercepts(:), &
      r2_scores(:)
contains
   procedure :: fit => implied_fit
end type implied_covariance

contains

!> sample covariance (biased, divisor n) as sklearn's empirical_covariance
function empirical_covariance_matrix(x, assume_centered) result(cov)
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in), optional :: assume_centered
real(kind=dp), allocatable :: cov(:, :), xc(:, :)
logical :: centered
integer :: n
centered = .false.
if (present(assume_centered)) centered = assume_centered
n = size(x, 1)
xc = x
if (.not. centered) xc = x - spread(sum(x, dim=1)/n, 1, n)
cov = matmul(transpose(xc), xc)/n
end function empirical_covariance_matrix

subroutine empirical_fit(self, x, stat, y, sample_weight, active_mask, estimation_mask, &
   implied_vol)
class(empirical_covariance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: y(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
logical, intent(in), optional :: active_mask(:, :), estimation_mask(:, :)
real(kind=dp), intent(in), optional :: implied_vol(:, :)
real(kind=dp), allocatable :: xw(:, :), w(:), dev(:, :), cov(:, :)
real(kind=dp) :: total, ssw, correction
integer :: n, p, i0
if (present(stat)) stat = skf_ok
self%n_features_in = size(x, 2)
i0 = window_start(size(x, 1), self%window_size)
xw = x(i0:, :)
n = size(xw, 1)
p = size(xw, 2)
if (self%ddof < 0) then
   call raise_error(skf_value_error, 'ddof must be a non-negative integer', stat)
   return
end if
if (self%ddof >= n) then
   call raise_error(skf_value_error, 'ddof must be strictly less than the number of '// &
      'observations', stat)
   return
end if
if (present(sample_weight)) then
   if (size(sample_weight) /= size(x, 1)) then
      call raise_error(skf_value_error, 'sample_weight must have the same length as the '// &
         'number of observations', stat)
      return
   end if
   if (.not. all(is_finite(sample_weight)) .or. any(sample_weight < 0.0_dp)) then
      call raise_error(skf_value_error, 'sample_weight must be finite and non-negative', stat)
      return
   end if
   w = sample_weight(i0:)
   if (.not. any(w > 0.0_dp)) then
      call raise_error(skf_value_error, 'sample_weight must contain at least one positive '// &
         'weight.', stat)
      return
   end if
   total = sum(w)
   if (abs(total - 1.0_dp) > 4*size(w)*epsilon(1.0_dp)) w = w/total
   ssw = dot_product(w, w)
   correction = 1.0_dp - self%ddof*ssw
   if (correction <= n*epsilon(1.0_dp)) then
      call raise_error(skf_value_error, 'sample_weight gives too few effective observations '// &
         'for ddof', stat)
      return
   end if
   if (self%assume_centered) then
      self%location = [(0.0_dp, i0=1, p)]
      dev = xw
   else
      self%location = matmul(w, xw)
      dev = xw - spread(self%location, 1, n)
   end if
   dev = dev*spread(sqrt(w), 2, p)
   cov = matmul(transpose(dev), dev)/correction
else if (self%assume_centered) then
   self%location = [(0.0_dp, i0=1, p)]
   cov = matmul(transpose(xw), xw)/(n - self%ddof)
else
   self%location = sum(xw, dim=1)/n
   dev = xw - spread(self%location, 1, n)
   cov = matmul(transpose(dev), dev)/(n - self%ddof)
end if
call self%set_covariance(cov, stat)
end subroutine empirical_fit

subroutine gerber_fit(self, x, stat, y, sample_weight, active_mask, estimation_mask, &
   implied_vol)
class(gerber_covariance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: y(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
logical, intent(in), optional :: active_mask(:, :), estimation_mask(:, :)
real(kind=dp), intent(in), optional :: implied_vol(:, :)
real(kind=dp), allocatable :: xw(:, :), std(:), u(:, :), d(:, :), nn(:, :), h(:, :), &
   corr(:, :), hs(:)
integer :: n, p, i, j
if (present(stat)) stat = skf_ok
self%n_features_in = size(x, 2)
xw = x(window_start(size(x, 1), self%window_size):, :)
if (.not. (self%threshold > 0.0_dp .and. self%threshold < 1.0_dp)) then
   call raise_error(skf_value_error, 'The threshold must be between 0 and 1', stat)
   return
end if
n = size(xw, 1)
p = size(xw, 2)
allocate (std(p), u(n, p), d(n, p), nn(n, p))
do j = 1, p
   std(j) = sqrt(sum((xw(:, j) - sum(xw(:, j))/n)**2)/n)
end do
do j = 1, p
   do i = 1, n
      u(i, j) = merge(1.0_dp, 0.0_dp, xw(i, j) >= std(j)*self%threshold)
      d(i, j) = merge(1.0_dp, 0.0_dp, xw(i, j) <= -std(j)*self%threshold)
      nn(i, j) = merge(1.0_dp, 0.0_dp, u(i, j) == 0.0_dp .and. d(i, j) == 0.0_dp)
   end do
end do
h = matmul(transpose(u), u) + matmul(transpose(d), d) - matmul(transpose(u), d) &
   - matmul(transpose(d), u)
if (self%psd_variant) then
   corr = h/(n - matmul(transpose(nn), nn))
else
   allocate (hs(p))
   do i = 1, p
      hs(i) = sqrt(h(i, i))
   end do
   corr = h/(spread(hs, 2, p)*spread(hs, 1, p))
end if
call self%set_covariance(corr_to_cov(corr, std), stat)
end subroutine gerber_fit

!> Marchenko-Pastur fit objective of DenoiseCovariance: squared distance between the
!> Marchenko-Pastur pdf of variance x_var and a Gaussian KDE (bandwidth 0.01) of e_val
real(kind=dp) function marchenko_objective(x_var, q, e_val) result(f)
real(kind=dp), intent(in) :: x_var, q, e_val(:)
real(kind=dp) :: e_min, e_max, lin(1000), pdf0(1000), pdf1(1000), h, pi
integer :: i
pi = acos(-1.0_dp)
h = 0.01_dp
e_min = x_var*(1.0_dp - sqrt(1.0_dp/q))**2
e_max = x_var*(1.0_dp + sqrt(1.0_dp/q))**2
lin = linspace(e_min, e_max, 1000)
pdf0 = q/(2.0_dp*pi*x_var*lin)*sqrt((e_max - lin)*(lin - e_min))
do i = 1, 1000
   pdf1(i) = sum(exp(-0.5_dp*((lin(i) - e_val)/h)**2))/(size(e_val)*h*sqrt(2.0_dp*pi))
end do
f = sum((pdf1 - pdf0)**2)
end function marchenko_objective

!> minimize the Marchenko-Pastur objective on [1e-5, 1 - 1e-5] from 0.5 with a projected
!> 1-D quasi-Newton method mimicking scipy's L-BFGS-B (forward-difference gradient, first
!> step to the generalized Cauchy point of the identity model, secant curvature update,
!> pgtol 1e-5, factr 1e7)
real(kind=dp) function denoise_minimize(q, e_val) result(x)
real(kind=dp), intent(in) :: q, e_val(:)
real(kind=dp), parameter :: lo = 1.0e-5_dp, hi = 1.0_dp - 1.0e-5_dp, fd = 1.0e-8_dp
real(kind=dp) :: f, g, b, xn, fn, gn, d, stp, stpmax, f0
integer :: it, ls
x = 0.5_dp
f = marchenko_objective(x, q, e_val)
g = grad(x, f)
b = 1.0_dp
do it = 1, 1000
   if (abs(min(max(x - g, lo), hi) - x) <= 1.0e-5_dp) exit
   d = min(max(x - g/b, lo), hi) - x
   if (d == 0.0_dp) exit
   if (d > 0.0_dp) then
      stpmax = (hi - x)/d
   else
      stpmax = (lo - x)/d
   end if
   stp = 1.0_dp
   f0 = f
   do ls = 1, 40
      xn = min(max(x + stp*d, lo), hi)
      fn = marchenko_objective(xn, q, e_val)
      if (fn <= f + 1.0e-3_dp*stp*g*d) then
         gn = grad(xn, fn)
         ! extrapolate while the directional derivative is still strongly negative
         if (gn*d < 0.0_dp .and. abs(gn*d) > 0.9_dp*abs(g*d) .and. stp < stpmax) then
            stp = min(4.0_dp*stp, stpmax)
            cycle
         end if
         exit
      end if
      stp = 0.5_dp*stp
   end do
   gn = grad(xn, fn)
   if ((xn - x)*(gn - g) > epsilon(1.0_dp)*(gn - g)**2) b = (gn - g)/(xn - x)
   x = xn
   g = gn
   f = fn
   if ((f0 - f)/max(abs(f0), abs(f), 1.0_dp) <= 1.0e7_dp*epsilon(1.0_dp)) exit
end do
contains
real(kind=dp) function grad(xx, fx)
real(kind=dp), intent(in) :: xx, fx
real(kind=dp) :: hstep
hstep = fd*max(1.0_dp, abs(xx))
if (xx + hstep > hi) hstep = -hstep
grad = (marchenko_objective(xx + hstep, q, e_val) - fx)/hstep
end function grad
end function denoise_minimize

subroutine denoise_fit(self, x, stat, y, sample_weight, active_mask, estimation_mask, &
   implied_vol)
class(denoise_covariance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: y(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
logical, intent(in), optional :: active_mask(:, :), estimation_mask(:, :)
real(kind=dp), intent(in), optional :: implied_vol(:, :)
real(kind=dp), allocatable :: corr(:, :), std(:), w(:), v(:, :), c2(:, :), s2(:)
real(kind=dp) :: q, var, thr
integer :: n, p, nf
if (present(stat)) stat = skf_ok
if (.not. allocated(self%covariance_estimator)) &
   allocate (empirical_covariance :: self%covariance_estimator)
call self%covariance_estimator%fit(x, stat, y, sample_weight, active_mask, estimation_mask, &
   implied_vol)
if (failed(stat)) return
n = size(x, 1)
p = size(x, 2)
self%n_features_in = p
q = real(n, dp)/p
allocate (corr(p, p), std(p), w(p), v(p, p), c2(p, p), s2(p))
call cov_to_corr(self%covariance_estimator%covariance, corr, std)
call eigh_desc(corr, w, v)
var = denoise_minimize(q, w)
self%mp_variance = var
thr = var*(1.0_dp + sqrt(1.0_dp/q))**2
! n_facts = n - searchsorted(ascending eigenvalues, thr, side='left')
nf = p - count(w(p:1:-1) < thr)
self%n_factors = nf
if (nf < p) w(nf + 1:) = sum(w(nf + 1:))/real(p - nf, dp)
corr = matmul(v*spread(w, 1, p), transpose(v))
call cov_to_corr(corr, c2, s2)
call self%set_covariance(corr_to_cov(c2, std), stat)
end subroutine denoise_fit

subroutine detone_fit(self, x, stat, y, sample_weight, active_mask, estimation_mask, &
   implied_vol)
class(detone_covariance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: y(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
logical, intent(in), optional :: active_mask(:, :), estimation_mask(:, :)
real(kind=dp), intent(in), optional :: implied_vol(:, :)
real(kind=dp), allocatable :: corr(:, :), std(:), w(:), v(:, :), c2(:, :), s2(:)
integer :: p, m
if (present(stat)) stat = skf_ok
if (.not. allocated(self%covariance_estimator)) &
   allocate (empirical_covariance :: self%covariance_estimator)
call self%covariance_estimator%fit(x, stat, y, sample_weight, active_mask, estimation_mask, &
   implied_vol)
if (failed(stat)) return
p = size(x, 2)
self%n_features_in = p
allocate (corr(p, p), std(p), w(p), v(p, p), c2(p, p), s2(p))
call cov_to_corr(self%covariance_estimator%covariance, corr, std)
call eigh_desc(corr, w, v)
m = min(max(self%n_markets, 0), p)
corr = corr - matmul(v(:, 1:m)*spread(w(1:m), 1, p), transpose(v(:, 1:m)))
call cov_to_corr(corr, c2, s2)
call self%set_covariance(corr_to_cov(c2, std), stat)
end subroutine detone_fit

!> Ledoit-Wolf shrinkage coefficient (sklearn.covariance.ledoit_wolf_shrinkage)
real(kind=dp) function ledoit_wolf_shrinkage(x, assume_centered) result(shrinkage)
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in), optional :: assume_centered
real(kind=dp), allocatable :: xc(:, :), x2(:, :), tr(:)
real(kind=dp) :: mu, beta_, delta_, beta, delta
integer :: n, p
logical :: centered
centered = .false.
if (present(assume_centered)) centered = assume_centered
n = size(x, 1)
p = size(x, 2)
if (p == 1) then
   shrinkage = 0.0_dp
   return
end if
xc = x
if (.not. centered) xc = x - spread(sum(x, dim=1)/n, 1, n)
x2 = xc**2
tr = sum(x2, dim=1)/n
mu = sum(tr)/p
beta_ = sum(matmul(transpose(x2), x2))
delta_ = sum(matmul(transpose(xc), xc)**2)/real(n, dp)**2
beta = 1.0_dp/(p*real(n, dp))*(beta_/n - delta_)
delta = delta_ - 2.0_dp*mu*sum(tr) + p*mu**2
delta = delta/p
beta = min(beta, delta)
if (beta == 0.0_dp) then
   shrinkage = 0.0_dp
else
   shrinkage = beta/delta
end if
end function ledoit_wolf_shrinkage

!> (1 - shrinkage) cov + shrinkage trace(cov)/n I
function shrunk_covariance_matrix(cov, shrinkage) result(out)
real(kind=dp), intent(in) :: cov(:, :), shrinkage
real(kind=dp), allocatable :: out(:, :)
real(kind=dp) :: mu
integer :: i, p
p = size(cov, 1)
mu = 0.0_dp
do i = 1, p
   mu = mu + cov(i, i)
end do
mu = mu/p
out = (1.0_dp - shrinkage)*cov
do i = 1, p
   out(i, i) = out(i, i) + shrinkage*mu
end do
end function shrunk_covariance_matrix

subroutine set_location(location, x, assume_centered)
real(kind=dp), allocatable, intent(out) :: location(:)
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in) :: assume_centered
allocate (location(size(x, 2)))
if (assume_centered) then
   location = 0.0_dp
else
   location = sum(x, dim=1)/size(x, 1)
end if
end subroutine set_location

subroutine ledoit_wolf_fit(self, x, stat, y, sample_weight, active_mask, estimation_mask, &
   implied_vol)
class(ledoit_wolf), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: y(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
logical, intent(in), optional :: active_mask(:, :), estimation_mask(:, :)
real(kind=dp), intent(in), optional :: implied_vol(:, :)
real(kind=dp), allocatable :: xc(:, :), cov(:, :)
if (present(stat)) stat = skf_ok
self%n_features_in = size(x, 2)
call set_location(self%location, x, self%assume_centered)
xc = x - spread(self%location, 1, size(x, 1))
if (size(x, 2) == 1) then
   cov = reshape([sum(xc**2)/size(xc)], [1, 1])
   self%shrinkage = 0.0_dp
else
   self%shrinkage = ledoit_wolf_shrinkage(xc, assume_centered=.true.)
   cov = shrunk_covariance_matrix(empirical_covariance_matrix(xc, .true.), self%shrinkage)
end if
call self%set_covariance(cov, stat)
end subroutine ledoit_wolf_fit

subroutine oas_fit(self, x, stat, y, sample_weight, active_mask, estimation_mask, implied_vol)
class(oas), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: y(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
logical, intent(in), optional :: active_mask(:, :), estimation_mask(:, :)
real(kind=dp), intent(in), optional :: implied_vol(:, :)
real(kind=dp), allocatable :: xc(:, :), emp(:, :), cov(:, :)
real(kind=dp) :: alpha, mu, num, den
integer :: n, p, i
if (present(stat)) stat = skf_ok
n = size(x, 1)
p = size(x, 2)
self%n_features_in = p
call set_location(self%location, x, self%assume_centered)
xc = x - spread(self%location, 1, n)
if (p == 1) then
   cov = reshape([sum(xc**2)/size(xc)], [1, 1])
   self%shrinkage = 0.0_dp
else
   emp = empirical_covariance_matrix(xc, .true.)
   alpha = sum(emp**2)/(p*p)
   mu = 0.0_dp
   do i = 1, p
      mu = mu + emp(i, i)
   end do
   mu = mu/p
   num = alpha + mu**2
   den = (n + 1)*(alpha - mu**2/p)
   if (den == 0.0_dp) then
      self%shrinkage = 1.0_dp
   else
      self%shrinkage = min(num/den, 1.0_dp)
   end if
   cov = shrunk_covariance_matrix(emp, self%shrinkage)
end if
call self%set_covariance(cov, stat)
end subroutine oas_fit

subroutine shrunk_fit(self, x, stat, y, sample_weight, active_mask, estimation_mask, &
   implied_vol)
class(shrunk_covariance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: y(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
logical, intent(in), optional :: active_mask(:, :), estimation_mask(:, :)
real(kind=dp), intent(in), optional :: implied_vol(:, :)
if (present(stat)) stat = skf_ok
if (.not. (self%shrinkage >= 0.0_dp .and. self%shrinkage <= 1.0_dp)) then
   call raise_error(skf_value_error, 'shrinkage must be between 0 and 1', stat)
   return
end if
self%n_features_in = size(x, 2)
call set_location(self%location, x, self%assume_centered)
call self%set_covariance(shrunk_covariance_matrix(empirical_covariance_matrix(x, &
   self%assume_centered), self%shrinkage), stat)
end subroutine shrunk_fit

!> affine-invariant geodesic between SPD matrices start and end at position alpha in [0, 1]
function geodesic_interpolation(start, end, alpha, scaled_identity, stat) result(out)
real(kind=dp), intent(in) :: start(:, :), end(:, :), alpha
logical, intent(in), optional :: scaled_identity
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: out(:, :), w(:), v(:, :), basis(:, :)
logical :: si, ok
integer :: n
si = .false.
if (present(scaled_identity)) si = scaled_identity
if (present(stat)) stat = skf_ok
out = start
call assert_is_symmetric(start, stat=stat)
if (failed(stat)) return
call assert_is_symmetric(end, stat=stat)
if (failed(stat)) return
if (any(shape(start) /= shape(end))) then
   call raise_error(skf_value_error, '`start` and `end` must have the same shape', stat)
   return
end if
if (.not. (alpha >= 0.0_dp .and. alpha <= 1.0_dp)) then
   call raise_error(skf_value_error, 'alpha must be a finite number between 0 and 1', stat)
   return
end if
if (alpha == 0.0_dp) return
if (alpha == 1.0_dp) then
   out = end
   return
end if
n = size(start, 1)
allocate (w(n), v(n, n))
if (si) then
   call eigh(start, w, v)
   if (any(w <= 0.0_dp)) then
      call raise_error(skf_value_error, '`start` must be positive definite', stat)
      return
   end if
   w = w**(1.0_dp - alpha)*end(1, 1)**alpha
   out = matmul(v*spread(w, 1, n), transpose(v))
else
   call generalized_eigh(start, end, w, v, ok)
   if (.not. ok) then
      call raise_error(skf_value_error, 'Geodesic eigendecomposition failed; `end` must be '// &
         'positive definite', stat)
      return
   end if
   if (any(w <= 0.0_dp)) then
      call raise_error(skf_value_error, '`start` must be positive definite', stat)
      return
   end if
   basis = matmul(end, v)
   out = matmul(basis*spread(w**(1.0_dp - alpha), 1, n), transpose(basis))
end if
out = 0.5_dp*(out + transpose(out))
end function geodesic_interpolation

subroutine geodesic_fit(self, x, stat, y, sample_weight, active_mask, estimation_mask, &
   implied_vol)
class(geodesic_shrinkage_covariance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: y(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
logical, intent(in), optional :: active_mask(:, :), estimation_mask(:, :)
real(kind=dp), intent(in), optional :: implied_vol(:, :)
real(kind=dp), allocatable :: start(:, :), target(:, :), cov(:, :)
real(kind=dp) :: mu
logical :: si
integer :: n, i
if (present(stat)) stat = skf_ok
if (.not. (self%shrinkage >= 0.0_dp .and. self%shrinkage <= 1.0_dp)) then
   call raise_error(skf_value_error, 'shrinkage must be a finite number between 0 and 1', stat)
   return
end if
if (.not. allocated(self%covariance_estimator)) &
   allocate (empirical_covariance :: self%covariance_estimator)
call self%covariance_estimator%fit(x, stat, y, sample_weight, active_mask, estimation_mask, &
   implied_vol)
if (failed(stat)) return
if (allocated(self%location)) deallocate (self%location)
if (allocated(self%covariance_estimator%location)) &
   self%location = self%covariance_estimator%location
self%n_features_in = size(x, 2)
start = self%covariance_estimator%covariance
if (self%nearest) then
   start = cov_nearest(start, higham=self%higham, &
      higham_max_iteration=self%higham_max_iteration, warn=.true., stat=stat)
   if (failed(stat)) return
end if
n = size(start, 1)
si = .false.
if (allocated(self%target_matrix)) then
   if (any(shape(self%target_matrix) /= [n, n])) then
      call raise_error(skf_value_error, 'target must be a square matrix of shape '// &
         '(n_assets, n_assets)', stat)
      return
   end if
   call assert_is_symmetric(self%target_matrix, stat=stat)
   if (failed(stat)) return
   if (.not. all(is_finite(self%target_matrix))) then
      call raise_error(skf_value_error, 'target must contain only finite values', stat)
      return
   end if
   if (any(eigvalsh(self%target_matrix) <= 0.0_dp)) then
      call raise_error(skf_value_error, 'target must be positive definite', stat)
      return
   end if
   target = self%target_matrix
else if (self%target == geodesic_scaled_identity) then
   allocate (target(n, n))
   target = 0.0_dp
   mu = 0.0_dp
   do i = 1, n
      mu = mu + start(i, i)
   end do
   do i = 1, n
      target(i, i) = mu/n
   end do
   si = .true.
else if (self%target == geodesic_diagonal) then
   allocate (target(n, n))
   target = 0.0_dp
   do i = 1, n
      target(i, i) = start(i, i)
   end do
else
   call raise_error(skf_value_error, "target must be 'scaled_identity', 'diagonal', or an "// &
      'SPD matrix', stat)
   return
end if
cov = geodesic_interpolation(start, target, self%shrinkage, si, stat)
if (failed(stat)) return
call self%set_covariance(cov, stat)
end subroutine geodesic_fit

subroutine implied_fit(self, x, stat, y, sample_weight, active_mask, estimation_mask, &
   implied_vol)
class(implied_covariance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: y(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
logical, intent(in), optional :: active_mask(:, :), estimation_mask(:, :)
real(kind=dp), intent(in), optional :: implied_vol(:, :)
real(kind=dp), allocatable :: corr(:, :), std(:), iv(:, :), rv(:, :), ivc(:, :), &
   a(:, :), b(:), coef(:), xm(:), pred(:)
real(kind=dp) :: ym, ss_res, ss_tot, rv_pred
integer :: n, p, w, chunks, start, k, i, j, m
if (present(stat)) stat = skf_ok
if (.not. allocated(self%prior_covariance_estimator)) &
   allocate (empirical_covariance :: self%prior_covariance_estimator)
call self%prior_covariance_estimator%fit(x, stat, y, sample_weight, active_mask, &
   estimation_mask)
if (failed(stat)) return
n = size(x, 1)
p = size(x, 2)
self%n_features_in = p
allocate (corr(p, p), std(p))
call cov_to_corr(self%prior_covariance_estimator%covariance, corr, std)
if (.not. present(implied_vol)) then
   call raise_error(skf_value_error, '`implied_vol` cannot be None', stat)
   return
end if
if (any(shape(implied_vol) /= [n, p])) then
   call raise_error(skf_value_error, 'implied_vol must have shape (n_observations, n_assets)', &
      stat)
   return
end if
if (any(implied_vol < 0.0_dp)) then
   call raise_error(skf_value_error, 'Negative values in data passed to `implied_vol`', stat)
   return
end if
iv = implied_vol
if (self%annualization_factor /= 1.0_dp) iv = iv/sqrt(self%annualization_factor)
if (allocated(self%volatility_risk_premium_adj)) then
   if (size(self%volatility_risk_premium_adj) /= 1 .and. &
       size(self%volatility_risk_premium_adj) /= p) then
      call raise_error(skf_value_error, 'volatility_risk_premium_adj must contain a value '// &
         'for each assets', stat)
      return
   end if
   if (any(self%volatility_risk_premium_adj <= 0.0_dp)) then
      call raise_error(skf_value_error, 'volatility_risk_premium_adj must be strictly '// &
         'positive', stat)
      return
   end if
   if (size(self%volatility_risk_premium_adj) == 1) then
      self%pred_realised_vols = iv(n, :)/self%volatility_risk_premium_adj(1)
   else
      self%pred_realised_vols = iv(n, :)/self%volatility_risk_premium_adj
   end if
else
   w = self%window_size
   if (w < 3) then
      call raise_error(skf_value_error, 'window must be strictly greater than 2', stat)
      return
   end if
   chunks = n/w
   if (chunks < 3) then
      call raise_error(skf_value_error, 'Not enough observations to compute the volatility '// &
         'regression coefficients (the minimum number of folds is 3)', stat)
      return
   end if
   allocate (rv(chunks, p), ivc(chunks, p))
   start = n - chunks*w
   do k = 1, chunks
      do j = 1, p
         xm = x(start + (k - 1)*w + 1:start + k*w, j)
         ym = sum(xm)/w
         rv(k, j) = sqrt(sum((xm - ym)**2)/(w - 1))
      end do
      ivc(k, :) = iv(n - (chunks - 1)*w + (k - 1)*w, :)
   end do
   rv = log(rv)
   ivc = log(ivc)
   if (allocated(self%pred_realised_vols)) deallocate (self%pred_realised_vols)
   if (allocated(self%coefs)) deallocate (self%coefs)
   if (allocated(self%intercepts)) deallocate (self%intercepts)
   if (allocated(self%r2_scores)) deallocate (self%r2_scores)
   allocate (self%pred_realised_vols(p), self%coefs(p, 2), self%intercepts(p), &
      self%r2_scores(p))
   m = chunks - 1
   allocate (a(m, 2), b(m), pred(m))
   do i = 1, p
      a(:, 1) = ivc(1:m, i)
      a(:, 2) = rv(1:m, i)
      b = rv(2:chunks, i)
      if (self%fit_intercept) then
         xm = sum(a, dim=1)/m
         ym = sum(b)/m
         coef = lstsq(a - spread(xm, 1, m), b - ym)
         self%intercepts(i) = ym - dot_product(xm, coef)
      else
         coef = lstsq(a, b)
         self%intercepts(i) = 0.0_dp
      end if
      self%coefs(i, :) = coef
      pred = matmul(a, coef) + self%intercepts(i)
      ss_res = sum((b - pred)**2)
      ss_tot = sum((b - sum(b)/m)**2)
      if (ss_tot > 0.0_dp) then
         self%r2_scores(i) = 1.0_dp - ss_res/ss_tot
      else if (ss_res == 0.0_dp) then
         self%r2_scores(i) = 1.0_dp
      else
         self%r2_scores(i) = 0.0_dp
      end if
      rv_pred = self%intercepts(i) + coef(1)*ivc(chunks, i) + coef(2)*rv(chunks, i)
      self%pred_realised_vols(i) = exp(rv_pred)
   end do
end if
call self%set_covariance(corr_to_cov(corr, self%pred_realised_vols), stat)
end subroutine implied_fit

end module skf_covariance

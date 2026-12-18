!> Translation of skfolio/metrics/_covariance.py: calibration ratios and losses of covariance
!> forecasts evaluated on test returns x_test(n_observations, n_assets) (NaN allowed), and of
!> skfolio/metrics/_scorer.py: the score of a portfolio measure (sign flipped for risk
!> measures, as make_scorer does by default). Estimators are represented by their covariance.
module skf_metrics
use skf_kinds, only: dp, nan, is_finite, raise_error, skf_value_error
use skf_linalg, only: solve
use skf_brent, only: brentq
use skf_measures, only: is_risk
implicit none
private
public :: mahalanobis_calibration_ratio, diagonal_calibration_ratio, &
   portfolio_variance_calibration_ratio, mahalanobis_calibration_loss, &
   diagonal_calibration_loss, portfolio_variance_calibration_loss, &
   portfolio_variance_qlike_loss, exceedance_rate, qlike_loss, chi2_ppf, chi2_cdf, &
   measure_score

real(kind=dp), parameter :: numerical_threshold = 1.0e-12_dp

contains

!> active assets: finite variance and at least one finite test return
subroutine active_subset(cov, x, acov, ax, idx, ok)
real(kind=dp), intent(in) :: cov(:, :), x(:, :)
real(kind=dp), allocatable, intent(out) :: acov(:, :), ax(:, :)
integer, allocatable, intent(out) :: idx(:)
logical, intent(out) :: ok
logical, allocatable :: mask(:)
integer :: j
allocate (mask(size(cov, 1)))
do j = 1, size(cov, 1)
   mask(j) = is_finite(cov(j, j)) .and. any(is_finite(x(:, j)))
end do
ok = any(mask)
if (.not. ok) return
idx = pack([(j, j=1, size(mask))], mask)
acov = cov(idx, idx)
ax = x(:, idx)
end subroutine active_subset

!> aggregated return over the test window and the matching effective covariance
subroutine aggregate(ax, acov, agg, ecov)
real(kind=dp), intent(in) :: ax(:, :), acov(:, :)
real(kind=dp), allocatable, intent(out) :: agg(:), ecov(:, :)
real(kind=dp), allocatable :: mf(:, :), filled(:, :)
logical, allocatable :: m(:, :)
m = is_finite(ax)
filled = merge(ax, 0.0_dp, m)
agg = sum(filled, dim=1)
if (all(m)) then
   ecov = size(ax, 1)*acov
else
   mf = merge(1.0_dp, 0.0_dp, m)
   ecov = matmul(transpose(mf), mf)*acov
end if
end subroutine aggregate

!> inverse-volatility weights of a covariance matrix
function inverse_volatility(cov) result(w)
real(kind=dp), intent(in) :: cov(:, :)
real(kind=dp), allocatable :: w(:)
integer :: i
w = [(1.0_dp/sqrt(cov(i, i)), i=1, size(cov, 1))]
w = w/sum(w)
end function inverse_volatility

!> portfolio weights restricted to the active assets and normalized (rows are portfolios);
!> inverse-volatility weights when none are given
function resolve_weights(acov, idx, portfolio_weights) result(w)
real(kind=dp), intent(in) :: acov(:, :)
integer, intent(in) :: idx(:)
real(kind=dp), intent(in), optional :: portfolio_weights(:, :)
real(kind=dp), allocatable :: w(:, :)
integer :: k
if (present(portfolio_weights)) then
   w = portfolio_weights(:, idx)
   do k = 1, size(w, 1)
      w(k, :) = w(k, :)/max(sum(w(k, :)), numerical_threshold)
   end do
else
   allocate (w(1, size(acov, 1)))
   w(1, :) = inverse_volatility(acov)
end if
end function resolve_weights

!> squared Mahalanobis distance of the aggregated return over the number of active assets
real(kind=dp) function mahalanobis_calibration_ratio(covariance, x_test) result(r)
real(kind=dp), intent(in) :: covariance(:, :), x_test(:, :)
real(kind=dp), allocatable :: acov(:, :), ax(:, :), agg(:), ecov(:, :)
integer, allocatable :: idx(:)
logical :: ok
call active_subset(covariance, x_test, acov, ax, idx, ok)
if (.not. ok) then
   r = nan()
   return
end if
call aggregate(ax, acov, agg, ecov)
r = dot_product(agg, solve(ecov, agg))/size(idx)
end function mahalanobis_calibration_ratio

!> mean over assets of the squared aggregated return over its forecast variance
real(kind=dp) function diagonal_calibration_ratio(covariance, x_test) result(r)
real(kind=dp), intent(in) :: covariance(:, :), x_test(:, :)
real(kind=dp), allocatable :: acov(:, :), ax(:, :)
integer, allocatable :: idx(:)
logical :: ok
integer :: j
call active_subset(covariance, x_test, acov, ax, idx, ok)
if (.not. ok) then
   r = nan()
   return
end if
r = 0.0_dp
do j = 1, size(idx)
   r = r + sum(ax(:, j), mask=is_finite(ax(:, j)))**2/(count(is_finite(ax(:, j)))* &
      max(acov(j, j), numerical_threshold))
end do
r = r/size(idx)
end function diagonal_calibration_ratio

!> realized over forecast variance of test portfolios (inverse volatility by default)
subroutine portfolio_variances(covariance, x_test, realized, forecast, ok, portfolio_weights)
real(kind=dp), intent(in) :: covariance(:, :), x_test(:, :)
real(kind=dp), allocatable, intent(out) :: realized(:), forecast(:)
logical, intent(out) :: ok
real(kind=dp), intent(in), optional :: portfolio_weights(:, :)
real(kind=dp), allocatable :: acov(:, :), ax(:, :), agg(:), ecov(:, :), w(:, :), filled(:, :), &
   rp(:, :)
integer, allocatable :: idx(:)
integer :: k
call active_subset(covariance, x_test, acov, ax, idx, ok)
if (.not. ok) return
w = resolve_weights(acov, idx, portfolio_weights)
call aggregate(ax, acov, agg, ecov)
allocate (forecast(size(w, 1)))
do k = 1, size(w, 1)
   forecast(k) = max(dot_product(w(k, :), matmul(ecov, w(k, :))), numerical_threshold)
end do
filled = merge(ax, 0.0_dp, is_finite(ax))
rp = matmul(filled, transpose(w))
realized = sum(rp**2, dim=1)
end subroutine portfolio_variances

real(kind=dp) function portfolio_variance_calibration_ratio(covariance, x_test, &
   portfolio_weights) result(r)
real(kind=dp), intent(in) :: covariance(:, :), x_test(:, :)
real(kind=dp), intent(in), optional :: portfolio_weights(:, :)
real(kind=dp), allocatable :: realized(:), forecast(:)
logical :: ok
call portfolio_variances(covariance, x_test, realized, forecast, ok, portfolio_weights)
if (.not. ok) then
   r = nan()
   return
end if
r = sum(realized/forecast)/size(forecast)
end function portfolio_variance_calibration_ratio

real(kind=dp) function mahalanobis_calibration_loss(covariance, x_test) result(r)
real(kind=dp), intent(in) :: covariance(:, :), x_test(:, :)
r = abs(mahalanobis_calibration_ratio(covariance, x_test) - 1.0_dp)
end function mahalanobis_calibration_loss

real(kind=dp) function diagonal_calibration_loss(covariance, x_test) result(r)
real(kind=dp), intent(in) :: covariance(:, :), x_test(:, :)
r = abs(diagonal_calibration_ratio(covariance, x_test) - 1.0_dp)
end function diagonal_calibration_loss

real(kind=dp) function portfolio_variance_calibration_loss(covariance, x_test, &
   portfolio_weights) result(r)
real(kind=dp), intent(in) :: covariance(:, :), x_test(:, :)
real(kind=dp), intent(in), optional :: portfolio_weights(:, :)
r = abs(portfolio_variance_calibration_ratio(covariance, x_test, portfolio_weights) - 1.0_dp)
end function portfolio_variance_calibration_loss

!> QLIKE loss of the portfolio variance forecasts
real(kind=dp) function portfolio_variance_qlike_loss(covariance, x_test, portfolio_weights) &
   result(r)
real(kind=dp), intent(in) :: covariance(:, :), x_test(:, :)
real(kind=dp), intent(in), optional :: portfolio_weights(:, :)
real(kind=dp), allocatable :: realized(:), forecast(:)
logical :: ok
call portfolio_variances(covariance, x_test, realized, forecast, ok, portfolio_weights)
if (.not. ok) then
   r = nan()
   return
end if
r = sum(log(forecast) + realized/forecast)/size(forecast)
end function portfolio_variance_qlike_loss

!> share of finite squared distances above the chi-square quantile at confidence_level
real(kind=dp) function exceedance_rate(squared_distances, n_features, confidence_level) result(r)
real(kind=dp), intent(in) :: squared_distances(:), confidence_level
integer, intent(in) :: n_features
real(kind=dp) :: thr
logical, allocatable :: v(:)
if (n_features < 1) call raise_error(skf_value_error, 'n_features must be >= 1')
if (.not. (confidence_level > 0.0_dp .and. confidence_level < 1.0_dp)) &
   call raise_error(skf_value_error, 'confidence_level must be in (0, 1)')
v = is_finite(squared_distances)
if (.not. any(v)) then
   r = nan()
   return
end if
thr = chi2_ppf(confidence_level, real(n_features, dp))
r = real(count(v .and. squared_distances > thr), dp)/count(v)
end function exceedance_rate

!> QLIKE loss: mean(log(var) + r^2/var)
real(kind=dp) function qlike_loss(returns, forecast_variance) result(r)
real(kind=dp), intent(in) :: returns(:), forecast_variance(:)
real(kind=dp), allocatable :: v(:)
if (size(returns) /= size(forecast_variance)) call raise_error(skf_value_error, &
   'returns and forecast_variance must have the same shape.')
v = max(forecast_variance, numerical_threshold)
r = sum(log(v) + returns**2/v)/size(v)
end function qlike_loss

!> regularized lower incomplete gamma function P(a, x)
real(kind=dp) function gammp(a, x) result(p)
real(kind=dp), intent(in) :: a, x
real(kind=dp) :: ap, del, s, b, c, d, h, an
integer :: i
if (x <= 0.0_dp) then
   p = 0.0_dp
   return
end if
if (x < a + 1.0_dp) then
   ap = a
   s = 1.0_dp/a
   del = s
   do i = 1, 1000
      ap = ap + 1.0_dp
      del = del*x/ap
      s = s + del
      if (abs(del) < abs(s)*1.0e-16_dp) exit
   end do
   p = s*exp(-x + a*log(x) - log_gamma(a))
else
   b = x + 1.0_dp - a
   c = 1.0_dp/tiny(1.0_dp)
   d = 1.0_dp/b
   h = d
   do i = 1, 1000
      an = -i*(i - a)
      b = b + 2.0_dp
      d = an*d + b
      if (abs(d) < tiny(1.0_dp)) d = tiny(1.0_dp)
      c = b + an/c
      if (abs(c) < tiny(1.0_dp)) c = tiny(1.0_dp)
      d = 1.0_dp/d
      del = d*c
      h = h*del
      if (abs(del - 1.0_dp) < 1.0e-16_dp) exit
   end do
   p = 1.0_dp - exp(-x + a*log(x) - log_gamma(a))*h
end if
end function gammp

real(kind=dp) function chi2_cdf(x, df)
real(kind=dp), intent(in) :: x, df
chi2_cdf = gammp(0.5_dp*df, 0.5_dp*x)
end function chi2_cdf

!> chi-square quantile
real(kind=dp) function chi2_ppf(q, df) result(x)
real(kind=dp), intent(in) :: q, df
real(kind=dp) :: hi
hi = max(1.0_dp, df)
do while (chi2_cdf(hi, df) < q)
   hi = 2.0_dp*hi
end do
x = brentq(f, 0.0_dp, hi, xtol=1.0e-14_dp)
contains
real(kind=dp) function f(t)
real(kind=dp), intent(in) :: t
f = chi2_cdf(t, df) - q
end function f
end function chi2_ppf

!> score of a measure value: risk measures are negated (greater is better)
pure real(kind=dp) function measure_score(measure, value)
integer, intent(in) :: measure
real(kind=dp), intent(in) :: value
if (is_risk(measure)) then
   measure_score = -value
else
   measure_score = value
end if
end function measure_score

end module skf_metrics

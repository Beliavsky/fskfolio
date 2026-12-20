!> Translation of skfolio/model_selection/_covariance_forecast_evaluation.py and
!> skfolio/model_selection/_online/_covariance_forecast_evaluation.py: out-of-sample
!> calibration diagnostics of covariance forecasts (CovarianceForecastEvaluation,
!> CovarianceForecastComparison, covariance_forecast_evaluation and
!> online_covariance_forecast_evaluation).
!>
!> At each walk-forward step the forecast covariance Sigma is compared with the returns of
!> the next h observations: squared Mahalanobis distance d2 = R' (H o Sigma)^-1 R of the
!> aggregated return R (H: pairwise counts of finite returns), its ratio d2/n, the diagonal
!> ratio, the standardized portfolio returns and the portfolio QLIKE losses (inverse
!> volatility portfolio by default). Estimators are covariance estimators (covariance) or
!> prior estimators (return_distribution%covariance).
!>
!> The plotly figures are not translated; the rolling_* procedures return their data.
!> Pipelines and metadata routing (params) are not translated. Online updates use
!> partial_fit for the EW covariance estimators and EmpiricalPrior, otherwise a refit on all
!> the observations seen so far (see skf_online_validation).
module skf_covariance_forecast_evaluation
use skf_kinds, only: dp, nan, is_nan, is_finite, raise_error, skf_value_error
use skf_io, only: label_len
use skf_linalg_extra, only: percentile
use skf_stats, only: squared_mahalanobis_dist, inverse_volatility_weights
use skf_metrics, only: chi2_ppf
use skf_moments_base, only: base_covariance_estimator
use skf_prior_base, only: base_prior
use skf_empirical_prior, only: empirical_prior
use skf_walk_forward, only: walk_forward, cv_split
use skf_online_validation, only: online_windows, update_covariance
use skf_validation, only: observation_labels
implicit none
private
public :: covariance_evaluation, covariance_comparison, covariance_forecast_evaluation, &
   online_covariance_forecast_evaluation, step_diagnostics, summary_row_labels, &
   summary_column_labels, summary_targets, bias_summary_labels, rolling_mean, rolling_std

real(kind=dp), parameter :: numerical_threshold = 1.0e-12_dp

!> rows and columns of covariance_evaluation%summary
character(len=30), parameter :: summary_row_labels(4) = [character(len=30) :: &
   'Mahalanobis ratio', 'Diagonal ratio', 'Portfolio standardized returns', 'Portfolio QLIKE']
character(len=15), parameter :: summary_column_labels(6) = [character(len=15) :: 'mean', &
   'median', 'std', 'p5', 'p95', 'mad_from_target']
character(len=15), parameter :: summary_targets(4) = [character(len=15) :: '1.0', '1.0', &
   'mean=0, std=1', 'lower is better']
!> entries of covariance_evaluation%bias_statistic_summary
character(len=12), parameter :: bias_summary_labels(7) = [character(len=12) :: 'p5', 'p25', &
   'median', 'p75', 'p95', 'mean', 'n_portfolios']

!> per-step calibration diagnostics (skfolio CovarianceForecastEvaluation)
type :: covariance_evaluation
   character(len=label_len), allocatable :: observations(:) !< first observation of each step
   integer :: horizon = 1
   real(kind=dp), allocatable :: squared_mahalanobis_distance(:)
   real(kind=dp), allocatable :: mahalanobis_calibration_ratio(:)
   real(kind=dp), allocatable :: diagonal_calibration_ratio(:)
   real(kind=dp), allocatable :: portfolio_standardized_return(:, :) !< (n_steps, n_portfolios)
   real(kind=dp), allocatable :: portfolio_variance_qlike_loss(:, :) !< (n_steps, n_portfolios)
   integer, allocatable :: n_valid_assets(:)
   integer :: n_portfolios = 1
   character(len=:), allocatable :: name
contains
   procedure :: n_steps => ce_n_steps
   procedure :: bias_statistic => ce_bias_statistic
   procedure :: bias_statistic_summary => ce_bias_statistic_summary
   procedure :: summary => ce_summary
   procedure :: exceedance_summary => ce_exceedance_summary
   procedure :: exceedance_indicators => ce_exceedance_indicators
   procedure :: rolling_calibration => ce_rolling_calibration
   procedure :: rolling_qlike_loss => ce_rolling_qlike_loss
   procedure :: rolling_exceedance => ce_rolling_exceedance
end type covariance_evaluation

!> side-by-side comparison of evaluations (skfolio CovarianceForecastComparison)
type :: covariance_comparison
   type(covariance_evaluation), allocatable :: evaluations(:)
   character(len=:), allocatable :: names(:) !< unallocated: the evaluations' names
contains
   procedure :: display_names => cc_display_names
   procedure :: summary => cc_summary
   procedure :: bias_statistic_summary => cc_bias_statistic_summary
   procedure :: exceedance_summary => cc_exceedance_summary
end type covariance_comparison

interface covariance_forecast_evaluation
   module procedure cfe_covariance, cfe_prior
end interface covariance_forecast_evaluation

interface online_covariance_forecast_evaluation
   module procedure ocfe_covariance, ocfe_prior
end interface online_covariance_forecast_evaluation

contains

! ================================================================ statistics

real(kind=dp) function mean_of(v)
real(kind=dp), intent(in) :: v(:)
mean_of = sum(v)/size(v)
end function mean_of

real(kind=dp) function std1(v)
real(kind=dp), intent(in) :: v(:)
if (size(v) < 2) then
   std1 = nan()
else
   std1 = sqrt(sum((v - mean_of(v))**2)/(size(v) - 1))
end if
end function std1

!> mean, median, std (ddof=1), p5, p95 and mad (kind 1: from 1, 2: from 0, 3: NaN)
function stats6(v, kind) result(s)
real(kind=dp), intent(in) :: v(:)
integer, intent(in) :: kind
real(kind=dp) :: s(6)
s(1) = mean_of(v)
s(2) = percentile(v, 50.0_dp)
s(3) = std1(v)
s(4) = percentile(v, 5.0_dp)
s(5) = percentile(v, 95.0_dp)
select case (kind)
case (1)
   s(6) = mean_of(abs(v - 1.0_dp))
case (2)
   s(6) = mean_of(abs(v))
case default
   s(6) = nan()
end select
end function stats6

!> per-portfolio statistics aggregated by their median (NaN entries kept)
function median_stats6(a, kind) result(s)
real(kind=dp), intent(in) :: a(:, :)
integer, intent(in) :: kind
real(kind=dp) :: s(6)
real(kind=dp), allocatable :: per(:, :)
integer :: k, j
allocate (per(6, size(a, 2)))
do k = 1, size(a, 2)
   per(:, k) = stats6(a(:, k), kind)
end do
do j = 1, 6
   if (is_nan(per(j, 1))) then
      s(j) = per(j, 1)
   else
      s(j) = percentile(per(j, :), 50.0_dp)
   end if
end do
end function median_stats6

!> pandas Series.rolling(window).mean() from the first full window
function rolling_mean(v, window) result(r)
real(kind=dp), intent(in) :: v(:)
integer, intent(in) :: window
real(kind=dp), allocatable :: r(:)
integer :: i
allocate (r(max(0, size(v) - window + 1)))
do i = 1, size(r)
   r(i) = mean_of(v(i:i + window - 1))
end do
end function rolling_mean

!> pandas Series.rolling(window).std(ddof=1) from the first full window
function rolling_std(v, window) result(r)
real(kind=dp), intent(in) :: v(:)
integer, intent(in) :: window
real(kind=dp), allocatable :: r(:)
integer :: i
allocate (r(max(0, size(v) - window + 1)))
do i = 1, size(r)
   r(i) = std1(v(i:i + window - 1))
end do
end function rolling_std

! ================================================================ step diagnostics

!> skfolio _compute_step_diagnostics: diagnostics of one evaluation window; ok is false
!> when no asset is jointly active (finite forecast variance and a finite test return).
!> portfolio_weights (n_portfolios, n_assets) are normalized rows; inverse-volatility
!> weights of the forecast when absent.
subroutine step_diagnostics(covariance, x_test, d2, mahalanobis_ratio, diagonal_ratio, &
   standardized_return, qlike, n_active, ok, portfolio_weights)
real(kind=dp), intent(in) :: covariance(:, :), x_test(:, :)
real(kind=dp), intent(out) :: d2, mahalanobis_ratio, diagonal_ratio
real(kind=dp), allocatable, intent(out) :: standardized_return(:), qlike(:)
integer, intent(out) :: n_active
logical, intent(out) :: ok
real(kind=dp), intent(in), optional :: portfolio_weights(:, :)
logical, allocatable :: mask(:), m(:, :)
integer, allocatable :: idx(:)
real(kind=dp), allocatable :: acov(:, :), ax(:, :), filled(:, :), agg(:), ecov(:, :), &
   mf(:, :), w(:, :), fvar(:), rp(:, :), counts(:)
integer :: j, k
allocate (mask(size(covariance, 1)))
do j = 1, size(mask)
   mask(j) = is_finite(covariance(j, j)) .and. any(is_finite(x_test(:, j)))
end do
n_active = count(mask)
ok = n_active > 0
if (.not. ok) return
idx = pack([(j, j=1, size(mask))], mask)
acov = covariance(idx, idx)
ax = x_test(:, idx)
m = is_finite(ax)
filled = merge(ax, 0.0_dp, m)
agg = sum(filled, dim=1)
if (all(m)) then
   ecov = size(ax, 1)*acov
else
   mf = merge(1.0_dp, 0.0_dp, m)
   ecov = matmul(transpose(mf), mf)*acov
end if
d2 = squared_mahalanobis_dist(agg, ecov)
mahalanobis_ratio = d2/n_active
counts = real(count(m, dim=1), dp)
diagonal_ratio = 0.0_dp
do j = 1, n_active
   diagonal_ratio = diagonal_ratio + agg(j)**2/(counts(j)*max(acov(j, j), &
      numerical_threshold))
end do
diagonal_ratio = diagonal_ratio/n_active
if (present(portfolio_weights)) then
   w = portfolio_weights(:, idx)
   do k = 1, size(w, 1)
      w(k, :) = w(k, :)/max(sum(w(k, :)), numerical_threshold)
   end do
else
   allocate (w(1, n_active))
   w(1, :) = inverse_volatility_weights(acov)
end if
allocate (fvar(size(w, 1)))
do k = 1, size(w, 1)
   fvar(k) = max(dot_product(w(k, :), matmul(ecov, w(k, :))), numerical_threshold)
end do
standardized_return = matmul(w, agg)/sqrt(fvar)
rp = matmul(filled, transpose(w))
qlike = log(fvar) + sum(rp**2, dim=1)/fvar
end subroutine step_diagnostics

!> rows normalized to sum to one
function normalized_weights(w) result(nw)
real(kind=dp), intent(in) :: w(:, :)
real(kind=dp), allocatable :: nw(:, :)
integer :: k
nw = w
do k = 1, size(w, 1)
   nw(k, :) = w(k, :)/sum(w(k, :))
end do
end function normalized_weights

!> append the diagnostics of one step
subroutine add_step(ev, covariance, x_test, label, pw)
type(covariance_evaluation), intent(inout) :: ev
real(kind=dp), intent(in) :: covariance(:, :), x_test(:, :)
character(len=*), intent(in) :: label
real(kind=dp), intent(in), optional :: pw(:, :)
real(kind=dp) :: d2, mr, dr
real(kind=dp), allocatable :: sr(:), ql(:)
integer :: na
logical :: ok
call step_diagnostics(covariance, x_test, d2, mr, dr, sr, ql, na, ok, pw)
if (.not. ok) return
ev%observations = [ev%observations, [character(len=label_len) :: label]]
ev%squared_mahalanobis_distance = [ev%squared_mahalanobis_distance, d2]
ev%mahalanobis_calibration_ratio = [ev%mahalanobis_calibration_ratio, mr]
ev%diagonal_calibration_ratio = [ev%diagonal_calibration_ratio, dr]
ev%portfolio_standardized_return = append_row(ev%portfolio_standardized_return, sr)
ev%portfolio_variance_qlike_loss = append_row(ev%portfolio_variance_qlike_loss, ql)
ev%n_valid_assets = [ev%n_valid_assets, na]
end subroutine add_step

function append_row(a, row) result(b)
real(kind=dp), intent(in) :: a(:, :), row(:)
real(kind=dp), allocatable :: b(:, :)
allocate (b(size(a, 1) + 1, size(row)))
if (size(a, 1) > 0) b(1:size(a, 1), :) = a
b(size(b, 1), :) = row
end function append_row

subroutine init_evaluation(ev, horizon, n_portfolios, name)
type(covariance_evaluation), intent(out) :: ev
integer, intent(in) :: horizon, n_portfolios
character(len=*), intent(in), optional :: name
ev%horizon = horizon
ev%n_portfolios = n_portfolios
allocate (ev%observations(0), ev%squared_mahalanobis_distance(0), &
   ev%mahalanobis_calibration_ratio(0), ev%diagonal_calibration_ratio(0), &
   ev%portfolio_standardized_return(0, n_portfolios), &
   ev%portfolio_variance_qlike_loss(0, n_portfolios), ev%n_valid_assets(0))
if (present(name)) ev%name = name
end subroutine init_evaluation

! ================================================================ batch evaluation

!> walk-forward splits of the batch evaluation
subroutine batch_splits(n, train_size, test_size, expand_train, purged_size, splits, st, msg)
integer, intent(in) :: n
integer, intent(in), optional :: train_size, test_size, purged_size
logical, intent(in), optional :: expand_train
type(cv_split), allocatable, intent(out) :: splits(:)
integer, intent(out) :: st
character(len=:), allocatable, intent(out) :: msg
type(walk_forward) :: wf
wf%train_size = 252
wf%test_size = 1
if (present(train_size)) wf%train_size = train_size
if (present(test_size)) wf%test_size = test_size
if (present(purged_size)) wf%purged_size = purged_size
if (present(expand_train)) wf%expand_train = expand_train
call wf%split(n, splits, stat=st, errmsg=msg)
end subroutine batch_splits

!> covariance_forecast_evaluation of a covariance estimator: refitted (a copy) on each
!> WalkForward(train_size, test_size, expand_train, purged_size) training window and
!> evaluated on the test window. portfolio_weights (n_portfolios, n_assets): test
!> portfolios (a single portfolio: reshape(w, [1, n_assets])).
function cfe_covariance(estimator, x, train_size, test_size, expand_train, &
   portfolio_weights, purged_size, observations, name, stat, errmsg) result(ev)
class(base_covariance_estimator), intent(in) :: estimator
real(kind=dp), intent(in) :: x(:, :)
integer, intent(in), optional :: train_size, test_size, purged_size
logical, intent(in), optional :: expand_train
real(kind=dp), intent(in), optional :: portfolio_weights(:, :)
character(len=*), intent(in), optional :: observations(:)
character(len=*), intent(in), optional :: name
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(covariance_evaluation) :: ev
class(base_covariance_estimator), allocatable :: est
type(cv_split), allocatable :: splits(:)
character(len=label_len), allocatable :: obs(:)
real(kind=dp), allocatable :: pw(:, :)
character(len=:), allocatable :: msg
integer :: st, k, h, np
h = 1
if (present(test_size)) h = test_size
np = 1
if (present(portfolio_weights)) then
   pw = normalized_weights(portfolio_weights)
   np = size(pw, 1)
end if
call init_evaluation(ev, h, np, name)
obs = observation_labels(size(x, 1), observations)
call batch_splits(size(x, 1), train_size, test_size, expand_train, purged_size, splits, st, &
   msg)
if (st /= 0) go to 900
do k = 1, size(splits)
   if (allocated(est)) deallocate (est)
   allocate (est, source=estimator)
   if (allocated(est%covariance)) deallocate (est%covariance)
   call est%fit(x(splits(k)%train, :), st)
   if (st /= 0) then
      msg = 'The covariance estimator failed to fit.'
      go to 900
   end if
   if (allocated(pw)) then
      call add_step(ev, est%covariance, x(splits(k)%test, :), obs(splits(k)%test(1)), pw)
   else
      call add_step(ev, est%covariance, x(splits(k)%test, :), obs(splits(k)%test(1)))
   end if
end do
if (present(stat)) stat = 0
return
900 call raise_error(st, msg, stat, errmsg)
end function cfe_covariance

!> covariance_forecast_evaluation of a prior estimator (its return distribution covariance)
function cfe_prior(estimator, x, train_size, test_size, expand_train, portfolio_weights, &
   purged_size, observations, name, stat, errmsg) result(ev)
class(base_prior), intent(in) :: estimator
real(kind=dp), intent(in) :: x(:, :)
integer, intent(in), optional :: train_size, test_size, purged_size
logical, intent(in), optional :: expand_train
real(kind=dp), intent(in), optional :: portfolio_weights(:, :)
character(len=*), intent(in), optional :: observations(:)
character(len=*), intent(in), optional :: name
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(covariance_evaluation) :: ev
class(base_prior), allocatable :: est
type(cv_split), allocatable :: splits(:)
character(len=label_len), allocatable :: obs(:)
real(kind=dp), allocatable :: pw(:, :)
character(len=:), allocatable :: msg
integer :: st, k, h, np
h = 1
if (present(test_size)) h = test_size
np = 1
if (present(portfolio_weights)) then
   pw = normalized_weights(portfolio_weights)
   np = size(pw, 1)
end if
call init_evaluation(ev, h, np, name)
obs = observation_labels(size(x, 1), observations)
call batch_splits(size(x, 1), train_size, test_size, expand_train, purged_size, splits, st, &
   msg)
if (st /= 0) go to 900
do k = 1, size(splits)
   if (allocated(est)) deallocate (est)
   allocate (est, source=estimator)
   call est%fit(x(splits(k)%train, :), stat=st)
   if (st /= 0) then
      msg = 'The prior estimator failed to fit.'
      go to 900
   end if
   if (allocated(pw)) then
      call add_step(ev, est%return_distribution%covariance, x(splits(k)%test, :), &
         obs(splits(k)%test(1)), pw)
   else
      call add_step(ev, est%return_distribution%covariance, x(splits(k)%test, :), &
         obs(splits(k)%test(1)))
   end if
end do
if (present(stat)) stat = 0
return
900 call raise_error(st, msg, stat, errmsg)
end function cfe_prior

! ================================================================ online evaluation

!> online_covariance_forecast_evaluation of a covariance estimator: a copy is fitted on the
!> first warmup_size observations, then evaluated on each window of test_size observations
!> and updated with it (partial windows are dropped)
function ocfe_covariance(estimator, x, warmup_size, test_size, portfolio_weights, &
   purged_size, observations, name, stat, errmsg) result(ev)
class(base_covariance_estimator), intent(in) :: estimator
real(kind=dp), intent(in) :: x(:, :)
integer, intent(in), optional :: warmup_size, test_size, purged_size
real(kind=dp), intent(in), optional :: portfolio_weights(:, :)
character(len=*), intent(in), optional :: observations(:)
character(len=*), intent(in), optional :: name
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(covariance_evaluation) :: ev
class(base_covariance_estimator), allocatable :: est
integer, allocatable :: te(:), t0(:), t1(:)
character(len=label_len), allocatable :: obs(:)
real(kind=dp), allocatable :: pw(:, :)
character(len=:), allocatable :: msg
integer :: st, k, h, np, last
h = 1
if (present(test_size)) h = test_size
np = 1
if (present(portfolio_weights)) then
   pw = normalized_weights(portfolio_weights)
   np = size(pw, 1)
end if
call init_evaluation(ev, h, np, name)
obs = observation_labels(size(x, 1), observations)
call online_windows(size(x, 1), te, t0, t1, warmup_size, test_size, purged_size, &
   stat=st, errmsg=msg)
if (st /= 0) go to 900
allocate (est, source=estimator)
last = 0
do k = 1, size(te)
   if (te(k) > last) then
      call update_covariance(est, x, last + 1, te(k), k == 1, st)
      if (st /= 0) then
         msg = 'The covariance estimator failed to fit.'
         go to 900
      end if
      last = te(k)
   end if
   if (allocated(pw)) then
      call add_step(ev, est%covariance, x(t0(k):t1(k), :), obs(t0(k)), pw)
   else
      call add_step(ev, est%covariance, x(t0(k):t1(k), :), obs(t0(k)))
   end if
end do
if (present(stat)) stat = 0
return
900 call raise_error(st, msg, stat, errmsg)
end function ocfe_covariance

!> online_covariance_forecast_evaluation of a prior estimator (EmpiricalPrior is updated
!> with partial_fit, other priors are refitted on the history)
function ocfe_prior(estimator, x, warmup_size, test_size, portfolio_weights, purged_size, &
   observations, name, stat, errmsg) result(ev)
class(base_prior), intent(in) :: estimator
real(kind=dp), intent(in) :: x(:, :)
integer, intent(in), optional :: warmup_size, test_size, purged_size
real(kind=dp), intent(in), optional :: portfolio_weights(:, :)
character(len=*), intent(in), optional :: observations(:)
character(len=*), intent(in), optional :: name
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(covariance_evaluation) :: ev
class(base_prior), allocatable :: est
integer, allocatable :: te(:), t0(:), t1(:)
character(len=label_len), allocatable :: obs(:)
real(kind=dp), allocatable :: pw(:, :)
character(len=:), allocatable :: msg
integer :: st, k, h, np, last
h = 1
if (present(test_size)) h = test_size
np = 1
if (present(portfolio_weights)) then
   pw = normalized_weights(portfolio_weights)
   np = size(pw, 1)
end if
call init_evaluation(ev, h, np, name)
obs = observation_labels(size(x, 1), observations)
call online_windows(size(x, 1), te, t0, t1, warmup_size, test_size, purged_size, &
   stat=st, errmsg=msg)
if (st /= 0) go to 900
allocate (est, source=estimator)
last = 0
do k = 1, size(te)
   if (te(k) > last) then
      if (k == 1) then
         call est%fit(x(1:te(k), :), stat=st)
      else
         select type (est)
         type is (empirical_prior)
            call est%partial_fit(x(last + 1:te(k), :), stat=st)
         class default
            call est%fit(x(1:te(k), :), stat=st)
         end select
      end if
      if (st /= 0) then
         msg = 'The prior estimator failed to fit.'
         go to 900
      end if
      last = te(k)
   end if
   if (allocated(pw)) then
      call add_step(ev, est%return_distribution%covariance, x(t0(k):t1(k), :), obs(t0(k)), pw)
   else
      call add_step(ev, est%return_distribution%covariance, x(t0(k):t1(k), :), obs(t0(k)))
   end if
end do
if (present(stat)) stat = 0
return
900 call raise_error(st, msg, stat, errmsg)
end function ocfe_prior

! ================================================================ evaluation methods

integer function ce_n_steps(self)
class(covariance_evaluation), intent(in) :: self
ce_n_steps = 0
if (allocated(self%squared_mahalanobis_distance)) &
   ce_n_steps = size(self%squared_mahalanobis_distance)
end function ce_n_steps

!> per-portfolio bias statistic: std (ddof=1) of the standardized portfolio returns
function ce_bias_statistic(self) result(b)
class(covariance_evaluation), intent(in) :: self
real(kind=dp), allocatable :: b(:)
integer :: k
allocate (b(size(self%portfolio_standardized_return, 2)))
do k = 1, size(b)
   b(k) = std1(self%portfolio_standardized_return(:, k))
end do
end function ce_bias_statistic

!> cross-portfolio distribution of the bias statistics (see bias_summary_labels)
function ce_bias_statistic_summary(self) result(s)
class(covariance_evaluation), intent(in) :: self
real(kind=dp) :: s(7)
real(kind=dp), allocatable :: b(:)
b = self%bias_statistic()
s = [percentile(b, 5.0_dp), percentile(b, 25.0_dp), percentile(b, 50.0_dp), &
   percentile(b, 75.0_dp), percentile(b, 95.0_dp), mean_of(b), real(self%n_portfolios, dp)]
end function ce_bias_statistic_summary

!> summary statistics (rows summary_row_labels, columns summary_column_labels); several
!> portfolios: per-portfolio statistics aggregated by their median
function ce_summary(self) result(s)
class(covariance_evaluation), intent(in) :: self
real(kind=dp) :: s(4, 6)
s(1, :) = stats6(self%mahalanobis_calibration_ratio, 1)
s(2, :) = stats6(self%diagonal_calibration_ratio, 1)
if (self%n_portfolios > 1) then
   s(3, :) = median_stats6(self%portfolio_standardized_return, 2)
   s(4, :) = median_stats6(self%portfolio_variance_qlike_loss, 3)
else
   s(3, :) = stats6(self%portfolio_standardized_return(:, 1), 2)
   s(4, :) = stats6(self%portfolio_variance_qlike_loss(:, 1), 3)
end if
end function ce_summary

!> 1 when the squared Mahalanobis distance exceeds the chi2(n_valid_assets) quantile of
!> the confidence level, 0 otherwise, NaN for a non-finite distance
function ce_exceedance_indicators(self, confidence_level) result(ind)
class(covariance_evaluation), intent(in) :: self
real(kind=dp), intent(in) :: confidence_level
real(kind=dp), allocatable :: ind(:)
integer :: i
allocate (ind(self%n_steps()))
do i = 1, size(ind)
   if (is_finite(self%squared_mahalanobis_distance(i))) then
      ind(i) = merge(1.0_dp, 0.0_dp, self%squared_mahalanobis_distance(i) > &
         chi2_ppf(confidence_level, real(self%n_valid_assets(i), dp)))
   else
      ind(i) = nan()
   end if
end do
end function ce_exceedance_indicators

!> exceedance rates (n_levels, 2): observed rate and its deviation from 1 - level
!> (default levels 0.95 and 0.99)
function ce_exceedance_summary(self, confidence_levels) result(s)
class(covariance_evaluation), intent(in) :: self
real(kind=dp), intent(in), optional :: confidence_levels(:)
real(kind=dp), allocatable :: s(:, :)
real(kind=dp), allocatable :: levels(:), ind(:)
integer :: k
if (present(confidence_levels)) then
   levels = confidence_levels
else
   levels = [0.95_dp, 0.99_dp]
end if
allocate (s(size(levels), 2))
do k = 1, size(levels)
   ind = self%exceedance_indicators(levels(k))
   if (any(.not. is_nan(ind))) then
      s(k, 1) = sum(ind, mask=.not. is_nan(ind))/count(.not. is_nan(ind))
   else
      s(k, 1) = nan()
   end if
   s(k, 2) = s(k, 1) - (1.0_dp - levels(k))
end do
end function ce_exceedance_summary

!> rolling median and P5-P95 band across portfolio columns of a rolling statistic
subroutine rolling_band(a, window, use_std, median, p5, p95)
real(kind=dp), intent(in) :: a(:, :)
integer, intent(in) :: window
logical, intent(in) :: use_std
real(kind=dp), allocatable, intent(out) :: median(:), p5(:), p95(:)
real(kind=dp), allocatable :: rolled(:, :)
integer :: k, i, n
n = max(0, size(a, 1) - window + 1)
allocate (rolled(n, size(a, 2)), median(n), p5(n), p95(n))
do k = 1, size(a, 2)
   if (use_std) then
      rolled(:, k) = rolling_std(a(:, k), window)
   else
      rolled(:, k) = rolling_mean(a(:, k), window)
   end if
end do
do i = 1, n
   median(i) = percentile(rolled(i, :), 50.0_dp)
   p5(i) = percentile(rolled(i, :), 5.0_dp)
   p95(i) = percentile(rolled(i, :), 95.0_dp)
end do
end subroutine rolling_band

subroutine check_window(self, window, stat, errmsg)
class(covariance_evaluation), intent(in) :: self
integer, intent(in) :: window
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
if (present(stat)) stat = 0
if (window > self%n_steps()) call raise_error(skf_value_error, '`window` must be less '// &
   'than or equal to the number of evaluation observations.', stat, errmsg)
end subroutine check_window

!> data of plot_calibration for one diagnostic ('mahalanobis', 'diagonal' or 'bias'): the
!> rolling mean of the ratio (rolling std of the standardized returns for 'bias'); for
!> several portfolios, 'bias' is the median across portfolios with the P5-P95 band
!> (lower, upper). observations: label of each value (the last of its window).
subroutine ce_rolling_calibration(self, diagnostic, window, series, observations, lower, &
   upper, stat, errmsg)
class(covariance_evaluation), intent(in) :: self
character(len=*), intent(in) :: diagnostic
integer, intent(in) :: window
real(kind=dp), allocatable, intent(out) :: series(:)
character(len=label_len), allocatable, intent(out), optional :: observations(:)
real(kind=dp), allocatable, intent(out), optional :: lower(:), upper(:)
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
real(kind=dp), allocatable :: lo(:), hi(:)
integer :: st
allocate (series(0))
call check_window(self, window, st, errmsg)
if (st /= 0) then
   if (present(stat)) then
      stat = st
      return
   end if
   call raise_error(st, '`window` must be less than or equal to the number of evaluation '// &
      'observations.')
end if
select case (diagnostic)
case ('mahalanobis')
   series = rolling_mean(self%mahalanobis_calibration_ratio, window)
case ('diagonal')
   series = rolling_mean(self%diagonal_calibration_ratio, window)
case ('bias')
   if (self%n_portfolios > 1) then
      call rolling_band(self%portfolio_standardized_return, window, .true., series, lo, hi)
      if (present(lower)) lower = lo
      if (present(upper)) upper = hi
   else
      series = rolling_std(self%portfolio_standardized_return(:, 1), window)
   end if
case default
   call raise_error(skf_value_error, 'Unknown diagnostics {'''//trim(diagnostic)// &
      '''}. Valid values are {''mahalanobis'', ''diagonal'', ''bias''}.', stat, errmsg)
   return
end select
if (present(observations)) observations = self%observations(window:)
if (present(stat)) stat = 0
end subroutine ce_rolling_calibration

!> data of plot_qlike_loss: rolling mean of the QLIKE loss (median and P5-P95 band for
!> several portfolios)
subroutine ce_rolling_qlike_loss(self, window, series, lower, upper)
class(covariance_evaluation), intent(in) :: self
integer, intent(in) :: window
real(kind=dp), allocatable, intent(out) :: series(:)
real(kind=dp), allocatable, intent(out), optional :: lower(:), upper(:)
real(kind=dp), allocatable :: lo(:), hi(:)
call check_window(self, window)
if (self%n_portfolios > 1) then
   call rolling_band(self%portfolio_variance_qlike_loss, window, .false., series, lo, hi)
   if (present(lower)) lower = lo
   if (present(upper)) upper = hi
else
   series = rolling_mean(self%portfolio_variance_qlike_loss(:, 1), window)
end if
end subroutine ce_rolling_qlike_loss

!> data of plot_exceedance: rolling exceedance rate at a confidence level
function ce_rolling_exceedance(self, confidence_level, window) result(series)
class(covariance_evaluation), intent(in) :: self
real(kind=dp), intent(in) :: confidence_level
integer, intent(in) :: window
real(kind=dp), allocatable :: series(:)
call check_window(self, window)
series = rolling_mean(self%exceedance_indicators(confidence_level), window)
end function ce_rolling_exceedance

! ================================================================ comparison

!> display names: names, else the evaluations' names, else 'Estimator <i>'
function cc_display_names(self) result(names)
class(covariance_comparison), intent(in) :: self
character(len=64), allocatable :: names(:)
integer :: i
allocate (names(size(self%evaluations)))
do i = 1, size(names)
   if (allocated(self%names)) then
      names(i) = self%names(i)
   else if (allocated(self%evaluations(i)%name)) then
      names(i) = self%evaluations(i)%name
   else
      write (names(i), '(a,i0)') 'Estimator ', i - 1
   end if
end do
end function cc_display_names

!> summary of each evaluation (n_evaluations, 4, 6)
function cc_summary(self) result(s)
class(covariance_comparison), intent(in) :: self
real(kind=dp), allocatable :: s(:, :, :)
integer :: i
allocate (s(size(self%evaluations), 4, 6))
do i = 1, size(self%evaluations)
   s(i, :, :) = self%evaluations(i)%summary()
end do
end function cc_summary

!> bias statistic summary of each evaluation (n_evaluations, 7)
function cc_bias_statistic_summary(self) result(s)
class(covariance_comparison), intent(in) :: self
real(kind=dp), allocatable :: s(:, :)
integer :: i
allocate (s(size(self%evaluations), 7))
do i = 1, size(self%evaluations)
   s(i, :) = self%evaluations(i)%bias_statistic_summary()
end do
end function cc_bias_statistic_summary

!> exceedance summary of each evaluation (n_evaluations, n_levels, 2)
function cc_exceedance_summary(self, confidence_levels) result(s)
class(covariance_comparison), intent(in) :: self
real(kind=dp), intent(in), optional :: confidence_levels(:)
real(kind=dp), allocatable :: s(:, :, :)
real(kind=dp), allocatable :: e(:, :)
integer :: i
do i = 1, size(self%evaluations)
   e = self%evaluations(i)%exceedance_summary(confidence_levels)
   if (i == 1) allocate (s(size(self%evaluations), size(e, 1), 2))
   s(i, :, :) = e
end do
end function cc_exceedance_summary

end module skf_covariance_forecast_evaluation

!> Translation of skfolio/alpha/_evaluation.py without the plots: alpha_forecast_evaluation
!> (here evaluate_alpha_forecast), AlphaForecastEvaluation (here the alpha_forecast_evaluation
!> type) with its summaries, and AlphaForecastComparison.
!>
!> The alpha forecasts are compared with the forward mean of a target field (default
!> idio_returns) over the holding period, starting signal_lag observations later, on
!> evaluation dates every evaluation_step observations: Spearman and Pearson information
!> coefficients, 200% gross rank- and z-score-weighted long-short portfolio returns and
!> turnover, quantile spreads, coverage, calibration (pooled slope and decile curve),
!> correlations with factor exposures, diagnostics by holding period and the decay of the
!> signal. Mean inference uses a quadratic-spectral HAC standard error and wild-bootstrap
!> p-values and confidence intervals.
!>
!> Differences from skfolio: the bootstrap draws come from skf_random (seed 0), not numpy, so
!> p-values and confidence intervals agree with skfolio only up to Monte-Carlo error (t-stats
!> agree exactly); the tables (pandas DataFrames) are real matrices whose columns are listed
!> in the documentation of each procedure; evaluate_alpha_forecast takes either the alpha
!> matrix (n_observations, n_assets) or an alpha estimator (copied, then fit_transform);
!> observations are positions-labels of the panel; factor_correlation_method = 0 and
!> factor_exposures = '' stand for None; cs_weighting is a CSWeighting code of skf_stats, or a
!> field name given by cs_weighting_field.
module skf_alpha_evaluation
use skf_kinds, only: dp, nan, is_nan, is_finite, raise_error, skf_value_error, skf_type_error
use skf_io, only: label_len
use skf_linalg, only: eigh
use skf_random, only: random_generator
use skf_stats, only: safe_divide, forward_mean_return, cs_rank, cs_pearson_correlation, &
   cs_spearman_correlation, correlation_pearson, correlation_spearman, &
   cs_weighting_benchmark, cs_weighting_regression, cs_weighting_inverse_idio_variance, &
   cs_weighting_identity
use skf_asset_panel, only: asset_panel, field_kind_3d
use skf_alpha, only: base_alpha
use skf_factor_tools, only: resolve_factor_subset
implicit none
private
public :: alpha_forecast_evaluation, alpha_forecast_comparison, evaluate_alpha_forecast, &
   n_forward_window_columns, correlation_stats, mean_inference

integer, parameter :: calibration_bins = 10
real(kind=dp), parameter :: long_short_gross = 2.0_dp
real(kind=dp), parameter :: hac_bandwidth_ratio = 0.1_dp
integer, parameter :: n_bootstrap_samples = 9999
integer, parameter :: bootstrap_seed = 0
integer, parameter :: n_quadrature_nodes = 64
integer, parameter :: min_inference_observations = 20
integer, parameter :: min_inference_horizons = 10
real(kind=dp), parameter :: constant_series_rtol = 1.0e-12_dp
real(kind=dp), parameter :: eigenvalue_rtol = 1.0e-12_dp
real(kind=dp), parameter :: pi = 3.14159265358979323846_dp
!> columns of the holding-period and decay tables: spearman_mean_ic, spearman_icir,
!> spearman_ic_t_stat, spearman_ic_p_value, spearman_mean_ic_ci_lower,
!> spearman_mean_ic_ci_upper, the same six for pearson, rank_weighted_portfolio_mean,
!> rank_weighted_portfolio_ir, zscore_weighted_portfolio_mean, zscore_weighted_portfolio_ir,
!> mean_coverage
integer, parameter :: n_forward_window_columns = 17

!> forward target of one window
type :: fwd_target
   real(kind=dp), allocatable :: v(:, :)
end type fwd_target

!> diagnostics of one target (skfolio _compute_diagnostics)
type :: diagnostics
   real(kind=dp), allocatable :: spearman_ic(:), pearson_ic(:)
   real(kind=dp), allocatable :: rank_weighted_portfolio_return(:), &
      zscore_weighted_portfolio_return(:), rank_weighted_turnover(:), &
      zscore_weighted_turnover(:), quantile_spread(:, :), coverage(:)
   integer, allocatable :: n_valid_assets(:)
   real(kind=dp) :: calibration_slope, mean_forecast, std_forecast, mean_target, std_target
   real(kind=dp), allocatable :: calibration_curve(:, :)
end type diagnostics

!> result of evaluate_alpha_forecast (skfolio AlphaForecastEvaluation)
type :: alpha_forecast_evaluation
   character(len=label_len), allocatable :: observations(:)  !< evaluation dates
   integer, allocatable :: evaluation_index(:)                !< their positions in the panel
   integer :: holding_period = 1
   integer :: n_forward_periods = 10
   integer :: signal_lag = 1
   integer :: evaluation_step = 1
   real(kind=dp) :: annualization_factor = 252.0_dp
   character(len=:), allocatable :: target
   integer :: cs_weighting = cs_weighting_identity
   real(kind=dp), allocatable :: spearman_ic(:), pearson_ic(:)
   real(kind=dp), allocatable :: rank_weighted_portfolio_return(:)
   real(kind=dp), allocatable :: zscore_weighted_portfolio_return(:)
   real(kind=dp), allocatable :: rank_weighted_turnover(:), zscore_weighted_turnover(:)
   real(kind=dp), allocatable :: quantile_spread(:, :)   !< (n_dates, n_quantiles)
   real(kind=dp), allocatable :: quantiles(:)
   integer, allocatable :: n_valid_assets(:)
   real(kind=dp), allocatable :: coverage(:)
   real(kind=dp) :: calibration_slope, mean_forecast, std_forecast, mean_target, std_target
   !> columns bucket, mean_forecast, mean_target, n_observations
   real(kind=dp), allocatable :: calibration_curve(:, :)
   real(kind=dp), allocatable :: factor_correlation(:, :)  !< (n_observations, n_factors)
   integer :: factor_correlation_method = 0                !< 0: None
   character(len=label_len), allocatable :: factor_names(:), factor_families(:)
   !> rows: holding periods 1..n_forward_periods (times holding_period); see
   !> n_forward_window_columns for the columns
   real(kind=dp), allocatable :: holding_period_diagnostics(:, :)
   real(kind=dp), allocatable :: decay(:, :)               !< rows: periods 1..n_forward_periods
   character(len=:), allocatable :: name
   integer, allocatable :: evaluation_positions(:)
contains
   procedure :: ic_summary => ev_ic_summary
   procedure :: portfolio_summary => ev_portfolio_summary
   procedure :: quantile_summary => ev_quantile_summary
   procedure :: calibration_summary => ev_calibration_summary
   procedure :: coverage_summary => ev_coverage_summary
   procedure :: factor_correlation_summary => ev_factor_correlation_summary
   procedure :: holding_period_summary => ev_holding_period_summary
   procedure :: decay_summary => ev_decay_summary
end type alpha_forecast_evaluation

!> several evaluations side by side (skfolio AlphaForecastComparison)
type :: alpha_forecast_comparison
   type(alpha_forecast_evaluation), allocatable :: evaluations(:)
   character(len=label_len), allocatable :: names(:)
contains
   procedure :: ic_summary => cmp_ic_summary
   procedure :: portfolio_summary => cmp_portfolio_summary
   procedure :: evaluation_names => cmp_names
end type alpha_forecast_comparison

!> evaluate alpha forecasts (skfolio alpha_forecast_evaluation)
interface evaluate_alpha_forecast
   module procedure evaluate_matrix, evaluate_estimator
end interface evaluate_alpha_forecast

contains

! ------------------------------------------------------------------------------------------
! entry points
! ------------------------------------------------------------------------------------------

!> evaluate an alpha estimator: a copy is fitted with fit_transform on x
function evaluate_estimator(estimator, x, target, holding_period, signal_lag, &
   evaluation_step, n_forward_periods, cs_weighting, cs_weighting_field, factor_exposures, &
   factor_correlation_method, quantiles, annualization_factor, min_count, name, stat) &
   result(ev)
class(base_alpha), intent(in) :: estimator
type(asset_panel), intent(in) :: x
character(len=*), intent(in), optional :: target, cs_weighting_field, factor_exposures, name
integer, intent(in), optional :: holding_period, signal_lag, evaluation_step, &
   n_forward_periods, cs_weighting, factor_correlation_method, min_count
real(kind=dp), intent(in), optional :: quantiles(:), annualization_factor
integer, intent(out), optional :: stat
type(alpha_forecast_evaluation) :: ev
class(base_alpha), allocatable :: est
real(kind=dp), allocatable :: alpha(:, :)
integer :: ierr
if (present(stat)) stat = 0
allocate (est, source=estimator)
alpha = est%fit_transform(x, ierr)
if (ierr /= 0) then
   call raise_error(ierr, '`estimator.fit_transform` failed', stat)
   return
end if
ev = evaluate_matrix(alpha, x, target, holding_period, signal_lag, evaluation_step, &
   n_forward_periods, cs_weighting, cs_weighting_field, factor_exposures, &
   factor_correlation_method, quantiles, annualization_factor, min_count, name, stat)
end function evaluate_estimator

!> evaluate the alpha forecasts alpha(n_observations, n_assets) against the panel x
function evaluate_matrix(alpha, x, target, holding_period, signal_lag, evaluation_step, &
   n_forward_periods, cs_weighting, cs_weighting_field, factor_exposures, &
   factor_correlation_method, quantiles, annualization_factor, min_count, name, stat) &
   result(ev)
real(kind=dp), intent(in) :: alpha(:, :)
type(asset_panel), intent(in) :: x
character(len=*), intent(in), optional :: target, cs_weighting_field, factor_exposures, name
integer, intent(in), optional :: holding_period, signal_lag, evaluation_step, &
   n_forward_periods, cs_weighting, factor_correlation_method, min_count
real(kind=dp), intent(in), optional :: quantiles(:), annualization_factor
integer, intent(out), optional :: stat
type(alpha_forecast_evaluation) :: ev
character(len=:), allocatable :: tgt, wfield, fexp
real(kind=dp), allocatable :: tv(:, :), target_forward(:, :), cs_weights(:, :), q(:)
integer, allocatable :: eval_idx(:)
type(diagnostics) :: dg
logical :: has_weights
integer :: hp, sl, es, nfp, csw, fcm, mc, k, j
if (present(stat)) stat = 0
tgt = 'idio_returns'
if (present(target)) tgt = target
hp = 1
if (present(holding_period)) hp = holding_period
sl = 1
if (present(signal_lag)) sl = signal_lag
nfp = 10
if (present(n_forward_periods)) nfp = n_forward_periods
csw = cs_weighting_identity
if (present(cs_weighting)) csw = cs_weighting
fcm = correlation_pearson
if (present(factor_correlation_method)) fcm = factor_correlation_method
mc = 3
if (present(min_count)) mc = min_count
fexp = 'exposures'
if (present(factor_exposures)) fexp = factor_exposures
q = [0.1_dp]
if (present(quantiles)) q = quantiles
ev%annualization_factor = 252.0_dp
if (present(annualization_factor)) ev%annualization_factor = annualization_factor
if (mc < 1 .or. hp < 1 .or. nfp < 1 .or. sl < 0) then
   call raise_error(skf_value_error, 'min_count, holding_period and n_forward_periods '// &
      'must be positive and signal_lag non-negative', stat)
   return
end if
if (.not. (is_finite(ev%annualization_factor) .and. ev%annualization_factor > 0.0_dp)) then
   call raise_error(skf_value_error, 'annualization_factor must be a positive number', stat)
   return
end if
es = hp
if (present(evaluation_step)) then
   if (evaluation_step > 0) es = evaluation_step
end if
if (size(q) == 0 .or. any(.not. is_finite(q) .or. q <= 0.0_dp .or. q > 0.5_dp)) then
   call raise_error(skf_value_error, 'quantiles must contain finite values in (0, 0.5].', stat)
   return
end if
! weighting field
wfield = ''
if (present(cs_weighting_field)) then
   wfield = cs_weighting_field
   csw = 0
else
   select case (csw)
   case (cs_weighting_benchmark)
      wfield = 'benchmark_weights'
   case (cs_weighting_regression)
      wfield = 'regression_weights'
   case (cs_weighting_inverse_idio_variance)
      wfield = 'idio_variances'
   end select
end if
if (.not. x%has_field(tgt)) then
   call raise_error(skf_value_error, 'Required fields are missing: '//tgt, stat)
   return
end if
if (len(wfield) > 0) then
   if (.not. x%has_field(wfield)) then
      call raise_error(skf_value_error, 'Required fields are missing: '//wfield, stat)
      return
   end if
end if
if (size(alpha, 1) /= x%n_observations() .or. size(alpha, 2) /= x%n_assets()) then
   call raise_error(skf_value_error, 'alpha must have shape (n_observations, n_assets)', stat)
   return
end if
tv = x%get_values(tgt)
target_forward = forward_mean_return(tv, horizon=hp, lag=sl)
has_weights = len(wfield) > 0
if (has_weights) then
   if (csw == cs_weighting_inverse_idio_variance) then
      if (any(.not. is_nan(x%get_values(wfield)) .and. x%get_values(wfield) <= 0.0_dp)) then
         call raise_error(skf_value_error, 'Field "idio_variances" must contain strictly '// &
            'positive finite values or NaN.', stat)
         return
      end if
      cs_weights = safe_divide(1.0_dp, x%get_values(wfield), fill_value=nan())
   else
      cs_weights = x%get_values(wfield)
   end if
   if (any(is_finite(cs_weights) .and. cs_weights < 0.0_dp)) then
      call raise_error(skf_value_error, 'Cross-sectional weights must be non-negative.', stat)
      return
   end if
end if
eval_idx = evaluation_indices(alpha, target_forward, x%estimation_mask, es)
if (size(eval_idx) == 0) then
   call raise_error(skf_value_error, 'No valid evaluation date is available.', stat)
   return
end if
if (has_weights) then
   dg = compute_diagnostics(alpha(eval_idx, :), target_forward(eval_idx, :), &
      x%estimation_mask(eval_idx, :), q, mc, cs_weights(eval_idx, :))
else
   dg = compute_diagnostics(alpha(eval_idx, :), target_forward(eval_idx, :), &
      x%estimation_mask(eval_idx, :), q, mc)
end if
ev%observations = x%observations(eval_idx)
ev%evaluation_index = eval_idx
ev%holding_period = hp
ev%n_forward_periods = nfp
ev%signal_lag = sl
ev%evaluation_step = es
ev%target = tgt
ev%cs_weighting = csw
ev%quantiles = q
ev%spearman_ic = dg%spearman_ic
ev%pearson_ic = dg%pearson_ic
ev%rank_weighted_portfolio_return = dg%rank_weighted_portfolio_return
ev%zscore_weighted_portfolio_return = dg%zscore_weighted_portfolio_return
ev%rank_weighted_turnover = dg%rank_weighted_turnover
ev%zscore_weighted_turnover = dg%zscore_weighted_turnover
ev%quantile_spread = dg%quantile_spread
ev%n_valid_assets = dg%n_valid_assets
ev%coverage = dg%coverage
ev%calibration_slope = dg%calibration_slope
ev%mean_forecast = dg%mean_forecast
ev%std_forecast = dg%std_forecast
ev%mean_target = dg%mean_target
ev%std_target = dg%std_target
ev%calibration_curve = dg%calibration_curve
ev%evaluation_positions = (eval_idx - eval_idx(1))/es
ev%name = 'alpha'
if (present(name)) ev%name = name
! factor correlation
allocate (ev%factor_names(0))
if (fcm /= 0 .and. len(fexp) > 0) then
   j = x%field_index(fexp)
   if (j == 0 .and. fexp /= 'exposures') then
      call raise_error(skf_value_error, '`factor_exposures` '''//fexp//''' is not in the '// &
         'AssetPanel.', stat)
      return
   end if
   if (j > 0) then
      if (x%fields(j)%kind /= field_kind_3d) then
         call raise_error(skf_type_error, 'Field '''//fexp//''' is not a Field3D.', stat)
         return
      end if
      ev%factor_correlation_method = fcm
      ev%factor_names = x%fields(j)%third_axis_labels
      if (allocated(x%fields(j)%third_axis_groups)) &
         ev%factor_families = x%fields(j)%third_axis_groups
      if (has_weights) then
         ev%factor_correlation = factor_correlation(alpha, x%fields(j)%values_3d, &
            x%estimation_mask, fcm, mc, cs_weights)
      else
         ev%factor_correlation = factor_correlation(alpha, x%fields(j)%values_3d, &
            x%estimation_mask, fcm, mc)
      end if
   end if
end if
! holding period and decay
allocate (ev%holding_period_diagnostics(nfp, n_forward_window_columns), &
   ev%decay(nfp, n_forward_window_columns))
block
   integer :: horizons(nfp), lags(nfp)
   do k = 1, nfp
      horizons(k) = k*hp
      lags(k) = sl
   end do
   ev%holding_period_diagnostics = forward_window_diagnostics(es, alpha, tv, &
      x%estimation_mask, eval_idx, horizons, lags, q, mc, has_weights, cs_weights)
   do k = 1, nfp
      horizons(k) = hp
      lags(k) = sl + (k - 1)*hp
   end do
   ev%decay = forward_window_diagnostics(es, alpha, tv, x%estimation_mask, eval_idx, &
      horizons, lags, q, mc, has_weights, cs_weights)
end block
end function evaluate_matrix

! ------------------------------------------------------------------------------------------
! diagnostics
! ------------------------------------------------------------------------------------------

!> evaluation rows: every evaluation_step rows from the first row with a valid pair, keeping
!> rows with at least one valid pair
function evaluation_indices(alpha, target, eligible, step) result(idx)
real(kind=dp), intent(in) :: alpha(:, :), target(:, :)
logical, intent(in) :: eligible(:, :)
integer, intent(in) :: step
integer, allocatable :: idx(:)
logical, allocatable :: has_valid(:)
integer :: t, start
has_valid = any(is_finite(alpha) .and. is_finite(target) .and. eligible, dim=2)
allocate (idx(0))
start = findloc(has_valid, .true., dim=1)
if (start == 0) return
do t = start, size(alpha, 1), step
   if (has_valid(t)) idx = [idx, t]
end do
end function evaluation_indices

function compute_diagnostics(alpha, target, eligible, quantiles, min_count, cs_weights) &
   result(d)
real(kind=dp), intent(in) :: alpha(:, :), target(:, :)
logical, intent(in) :: eligible(:, :)
real(kind=dp), intent(in) :: quantiles(:)
integer, intent(in) :: min_count
real(kind=dp), intent(in), optional :: cs_weights(:, :)
type(diagnostics) :: d
logical, allocatable :: valid(:, :), vw(:, :)
real(kind=dp), allocatable :: ae(:, :), te(:, :), w(:, :), wa(:, :), wt(:, :), rw(:, :), &
   zw(:, :), t0(:, :)
integer :: t
valid = is_finite(alpha) .and. is_finite(target) .and. eligible
d%n_valid_assets = count(valid, dim=2)
d%coverage = safe_divide(real(d%n_valid_assets, dp), real(count(eligible, dim=2), dp), &
   fill_value=nan())
ae = merge(alpha, nan(), valid)
te = merge(target, nan(), valid)
d%spearman_ic = cs_spearman_correlation(ae, te, dim=2, min_count=min_count)
if (present(cs_weights)) then
   w = merge(cs_weights, 0.0_dp, is_finite(cs_weights) .and. cs_weights > 0.0_dp)
   vw = valid .and. w > 0.0_dp
   wa = merge(alpha, nan(), vw)
   wt = merge(target, nan(), vw)
   d%pearson_ic = cs_pearson_correlation(wa, wt, dim=2, min_count=min_count, weight_matrix=w)
   d%calibration_slope = calibration_slope(wa, wt, w)
else
   d%pearson_ic = cs_pearson_correlation(ae, te, dim=2, min_count=min_count)
   d%calibration_slope = calibration_slope(ae, te)
end if
rw = long_short_weights(cs_rank(ae, dim=2))
zw = long_short_weights(ae)
t0 = merge(te, 0.0_dp, is_finite(te))
d%rank_weighted_portfolio_return = sum(rw*t0, dim=2)
d%zscore_weighted_portfolio_return = sum(zw*t0, dim=2)
d%rank_weighted_turnover = turnover(rw)
d%zscore_weighted_turnover = turnover(zw)
d%quantile_spread = quantile_spread(ae, te, quantiles)
d%mean_forecast = nanmean(pack(ae, .true.))
d%std_forecast = nanstd(pack(ae, .true.))
d%mean_target = nanmean(pack(te, .true.))
d%std_target = nanstd(pack(te, .true.))
d%calibration_curve = calibration_curve(ae, te)
do t = 1, size(alpha, 1)
   if (d%n_valid_assets(t) < min_count) then
      d%rank_weighted_portfolio_return(t) = nan()
      d%zscore_weighted_portfolio_return(t) = nan()
      d%rank_weighted_turnover(t) = nan()
      d%zscore_weighted_turnover(t) = nan()
      d%quantile_spread(t, :) = nan()
   end if
end do
end function compute_diagnostics

!> 200% gross long-short weights proportional to the row-demeaned scores
function long_short_weights(scores) result(w)
real(kind=dp), intent(in) :: scores(:, :)
real(kind=dp), allocatable :: w(:, :)
real(kind=dp) :: m, gross
integer :: t
w = scores
do t = 1, size(scores, 1)
   m = nanmean(scores(t, :))
   w(t, :) = scores(t, :) - m
   where (.not. is_finite(w(t, :))) w(t, :) = 0.0_dp
   gross = sum(abs(w(t, :)))
   w(t, :) = long_short_gross*safe_divide(w(t, :), gross, fill_value=0.0_dp)
end do
end function long_short_weights

function turnover(w) result(out)
real(kind=dp), intent(in) :: w(:, :)
real(kind=dp) :: out(size(w, 1))
integer :: t
out = nan()
do t = 2, size(w, 1)
   out(t) = sum(abs(w(t, :) - w(t - 1, :)))
end do
end function turnover

function quantile_spread(alpha, target, quantiles) result(out)
real(kind=dp), intent(in) :: alpha(:, :), target(:, :), quantiles(:)
real(kind=dp) :: out(size(alpha, 1), size(quantiles))
real(kind=dp) :: lo, hi
integer :: t, i
do t = 1, size(alpha, 1)
   do i = 1, size(quantiles)
      lo = nanquantile(alpha(t, :), quantiles(i))
      hi = nanquantile(alpha(t, :), 1.0_dp - quantiles(i))
      out(t, i) = masked_mean(target(t, :), alpha(t, :) >= hi) - &
         masked_mean(target(t, :), alpha(t, :) <= lo)
   end do
end do
end function quantile_spread

real(kind=dp) function masked_mean(values, mask) result(m)
real(kind=dp), intent(in) :: values(:)
logical, intent(in) :: mask(:)
logical :: valid(size(values))
valid = mask .and. is_finite(values)
m = safe_divide(sum(values, mask=valid), real(count(valid), dp), fill_value=nan())
end function masked_mean

real(kind=dp) function calibration_slope(alpha, target, weights) result(s)
real(kind=dp), intent(in) :: alpha(:, :), target(:, :)
real(kind=dp), intent(in), optional :: weights(:, :)
logical, allocatable :: valid(:, :)
real(kind=dp), allocatable :: w(:, :)
valid = is_finite(alpha) .and. is_finite(target)
if (present(weights)) then
   w = merge(weights, 0.0_dp, valid .and. is_finite(weights))
else
   w = merge(1.0_dp, 0.0_dp, valid)
end if
s = safe_divide(sum(w*merge(alpha*target, 0.0_dp, valid)), &
   sum(w*merge(alpha**2, 0.0_dp, valid)), fill_value=nan())
end function calibration_slope

!> decile buckets of the pooled valid forecasts: rows (bucket, mean_forecast, mean_target,
!> n_observations) for the nonempty buckets
function calibration_curve(alpha, target) result(c)
real(kind=dp), intent(in) :: alpha(:, :), target(:, :)
real(kind=dp), allocatable :: c(:, :)
real(kind=dp), allocatable :: a(:), y(:), edges(:), e(:)
integer, allocatable :: bucket(:)
logical, allocatable :: valid(:)
integer :: k, n
a = pack(transpose(alpha), .true.)
y = pack(transpose(target), .true.)
valid = is_finite(a) .and. is_finite(y)
a = pack(a, valid)
y = pack(y, valid)
if (size(a) == 0) then
   allocate (c(0, 4))
   return
end if
allocate (e(calibration_bins + 1))
do k = 0, calibration_bins
   e(k + 1) = nanquantile(a, real(k, dp)/calibration_bins)
end do
allocate (edges(0))
call sort(e)
do k = 1, size(e)
   if (k == 1) then
      edges = [edges, e(k)]
   else if (e(k) /= e(k - 1)) then
      edges = [edges, e(k)]
   end if
end do
if (size(edges) < 2) then
   c = reshape([0.0_dp, sum(a)/size(a), sum(y)/size(y), real(size(a), dp)], [1, 4])
   return
end if
allocate (bucket(size(a)))
do k = 1, size(a)
   bucket(k) = count(edges(2:size(edges) - 1) <= a(k))
end do
allocate (c(0, 4))
do k = 0, size(edges) - 2
   n = count(bucket == k)
   if (n == 0) cycle
   c = reshape([reshape(transpose(c), [size(c)]), real(k, dp), &
      sum(a, mask=bucket == k)/n, sum(y, mask=bucket == k)/n, real(n, dp)], &
      [4, size(c, 1) + 1])
   c = transpose(c)
end do
end function calibration_curve

!> correlations (n_observations, n_factors) of the alphas with the factor exposures
function factor_correlation(alpha, exposures, estimation, method, min_count, cs_weights) &
   result(fc)
real(kind=dp), intent(in) :: alpha(:, :), exposures(:, :, :)
logical, intent(in) :: estimation(:, :)
integer, intent(in) :: method, min_count
real(kind=dp), intent(in), optional :: cs_weights(:, :)
real(kind=dp), allocatable :: fc(:, :), ae(:, :), w(:, :)
integer :: k
ae = merge(alpha, nan(), estimation .and. is_finite(alpha))
allocate (fc(size(alpha, 1), size(exposures, 3)))
if (size(exposures, 3) == 0) return
if (method == correlation_spearman) then
   do k = 1, size(exposures, 3)
      fc(:, k) = cs_spearman_correlation(ae, exposures(:, :, k), dim=2, min_count=min_count)
   end do
else if (present(cs_weights)) then
   w = merge(cs_weights, 0.0_dp, estimation .and. is_finite(cs_weights) .and. &
      cs_weights > 0.0_dp)
   fc = cs_pearson_correlation(ae, exposures, min_count=min_count, weight_matrix=w)
else
   fc = cs_pearson_correlation(ae, exposures, min_count=min_count)
end if
end function factor_correlation

!> diagnostics over forward windows (horizon(k), lag(k)) on the common evaluation dates
!> (skfolio _compute_forward_window_diagnostics); see n_forward_window_columns
function forward_window_diagnostics(step, alpha, target_values, estimation, eval_idx, &
   horizons, lags, quantiles, min_count, has_weights, cs_weights) result(table)
integer, intent(in) :: step
real(kind=dp), intent(in) :: alpha(:, :), target_values(:, :)
logical, intent(in) :: estimation(:, :)
integer, intent(in) :: eval_idx(:), horizons(:), lags(:)
real(kind=dp), intent(in) :: quantiles(:)
integer, intent(in) :: min_count
logical, intent(in) :: has_weights
real(kind=dp), allocatable, intent(in) :: cs_weights(:, :)
real(kind=dp), allocatable :: table(:, :)
type(fwd_target), allocatable :: targets(:)
integer, allocatable :: common(:), positions(:)
logical, allocatable :: keep(:)
type(diagnostics) :: d
real(kind=dp) :: s(8)
integer :: k, i, nw
nw = size(horizons)
allocate (table(nw, n_forward_window_columns), targets(nw))
table = nan()
common = eval_idx
do k = 1, nw
   targets(k)%v = forward_mean_return(target_values, horizon=horizons(k), lag=lags(k))
   allocate (keep(size(common)))
   do i = 1, size(common)
      keep(i) = count(is_finite(alpha(common(i), :)) .and. &
         is_finite(targets(k)%v(common(i), :)) .and. estimation(common(i), :)) >= min_count
   end do
   common = pack(common, keep)
   deallocate (keep)
end do
if (size(common) == 0) return
positions = (common - common(1))/step
do k = 1, nw
   if (has_weights) then
      d = compute_diagnostics(alpha(common, :), targets(k)%v(common, :), &
         estimation(common, :), quantiles, min_count, cs_weights(common, :))
   else
      d = compute_diagnostics(alpha(common, :), targets(k)%v(common, :), &
         estimation(common, :), quantiles, min_count)
   end if
   s = correlation_stats(d%spearman_ic, positions, horizons(k), step)
   table(k, 1:6) = [s(1), s(3), s(4), s(5), s(6), s(7)]
   s = correlation_stats(d%pearson_ic, positions, horizons(k), step)
   table(k, 7:12) = [s(1), s(3), s(4), s(5), s(6), s(7)]
   table(k, 13) = nanmean(d%rank_weighted_portfolio_return)
   table(k, 14) = safe_divide(table(k, 13), nanstd(d%rank_weighted_portfolio_return), &
      fill_value=nan())
   table(k, 15) = nanmean(d%zscore_weighted_portfolio_return)
   table(k, 16) = safe_divide(table(k, 15), nanstd(d%zscore_weighted_portfolio_return), &
      fill_value=nan())
   table(k, 17) = nanmean(d%coverage)
end do
end function forward_window_diagnostics

! ------------------------------------------------------------------------------------------
! statistics and inference
! ------------------------------------------------------------------------------------------

!> (mean, std, mean/std, t_stat, p_value, mean_ci_lower, mean_ci_upper, hit_rate) of a series
!> with NaN gaps (skfolio _correlation_stats); positions, horizon and evaluation_step as in
!> mean_inference
function correlation_stats(arr, positions, horizon, evaluation_step) result(s)
real(kind=dp), intent(in) :: arr(:)
integer, intent(in), optional :: positions(:), horizon, evaluation_step
real(kind=dp) :: s(8)
s(1) = nanmean(arr)
s(2) = nanstd(arr)
s(3) = safe_divide(s(1), s(2), fill_value=nan())
s(4:7) = mean_inference(arr, positions, horizon, evaluation_step)
s(8) = hit_rate(arr)
end function correlation_stats

!> (t_stat, p_value, mean_ci_lower, mean_ci_upper) of the mean of a series with NaN gaps:
!> quadratic-spectral HAC standard error and wild-bootstrap p-value and 95% interval (skfolio
!> _mean_inference); NaN with fewer than 20 observations or, when horizon is given, a span
!> shorter than 10 horizons
function mean_inference(arr, positions, horizon, evaluation_step) result(res)
real(kind=dp), intent(in) :: arr(:)
integer, intent(in), optional :: positions(:), horizon, evaluation_step
real(kind=dp) :: res(4)
logical, allocatable :: valid(:)
integer, allocatable :: pos(:)
real(kind=dp), allocatable :: values(:), centered(:), basis(:, :), tb(:)
real(kind=dp) :: mean, scale, se, t_stat, critical
integer :: n, span, es, i
res = nan()
es = 1
if (present(evaluation_step)) es = evaluation_step
valid = is_finite(arr)
n = count(valid)
if (n < min_inference_observations) return
if (present(positions)) then
   pos = pack(positions, valid)
else
   pos = pack([(i - 1, i=1, size(arr))], valid)
end if
pos = pos - pos(1)
span = pos(n) + 1
if (present(horizon)) then
   if ((span - 1)*es + 1 < min_inference_horizons*horizon) return
end if
values = pack(arr, valid)
mean = sum(values)/n
centered = values - mean
scale = maxval(abs(centered))
if (scale <= constant_series_rtol*maxval(abs(values))) return
centered = centered/scale
basis = quadratic_spectral_basis(pos, span)
se = scale*norm2(matmul(centered, basis))/n
if (se == 0.0_dp) return
t_stat = mean/se
tb = abs(wild_bootstrap_t_stats(centered, basis))
call sort(tb)
critical = tb(n_bootstrap_samples - n_bootstrap_samples/20 + 1)
res(1) = t_stat
res(2) = (1.0_dp + count(tb >= abs(t_stat)))/(n_bootstrap_samples + 1.0_dp)
res(3) = mean - critical*se
res(4) = mean + critical*se
end function mean_inference

!> cosine and sine features whose Gram matrix approximates the quadratic-spectral kernel
function quadratic_spectral_basis(positions, span) result(b)
integer, intent(in) :: positions(:), span
real(kind=dp), allocatable :: b(:, :)
real(kind=dp) :: nodes(n_quadrature_nodes), weights(n_quadrature_nodes), amp, phase
integer :: h, k, i
call gauss_legendre(nodes, weights)
h = n_quadrature_nodes/2
allocate (b(size(positions), 2*h))
do k = 1, h
   amp = sqrt(1.5_dp*weights(h + k)*(1.0_dp - nodes(h + k)**2))
   do i = 1, size(positions)
      phase = 6.0_dp*pi/(5.0_dp*hac_bandwidth_ratio)*(real(positions(i), dp)/span)*nodes(h + k)
      b(i, k) = cos(phase)*amp
      b(i, h + k) = sin(phase)*amp
   end do
end do
end function quadratic_spectral_basis

!> bootstrap t statistics of the centered values (skfolio _wild_bootstrap_t_stats)
function wild_bootstrap_t_stats(centered, basis) result(t)
real(kind=dp), intent(in) :: centered(:), basis(:, :)
real(kind=dp) :: t(n_bootstrap_samples)
real(kind=dp), allocatable :: wb(:, :), g(:, :), ev(:), v(:, :), factor(:, :), z(:), sums(:)
logical, allocatable :: keep(:)
type(random_generator) :: rng
integer :: n, p, k, r, j
n = size(centered)
p = size(basis, 2) + 1
allocate (wb(n, p))
wb(:, 1) = centered
do k = 1, p - 1
   wb(:, k + 1) = centered*(basis(:, k) - sum(basis(:, k))/n)
end do
g = matmul(transpose(wb), wb)
allocate (ev(p), v(p, p))
call eigh(g, ev, v)
keep = ev > eigenvalue_rtol*maxval(ev)
r = count(keep)
allocate (factor(p, r))
j = 0
do k = 1, p
   if (keep(k)) then
      j = j + 1
      factor(:, j) = v(:, k)*sqrt(ev(k))
   end if
end do
call rng%seed(bootstrap_seed)
do k = 1, n_bootstrap_samples
   z = rng%normal_vector(r)
   sums = matmul(factor, z)
   t(k) = sums(1)/norm2(sums(2:))
end do
end function wild_bootstrap_t_stats

!> Gauss-Legendre nodes (ascending) and weights on [-1, 1]
subroutine gauss_legendre(x, w)
real(kind=dp), intent(out) :: x(:), w(:)
real(kind=dp) :: z, z1, p1, p2, p3, pp
integer :: n, i, j, it
n = size(x)
do i = 1, (n + 1)/2
   z = cos(pi*(i - 0.25_dp)/(n + 0.5_dp))
   do it = 1, 100
      p1 = 1.0_dp
      p2 = 0.0_dp
      do j = 1, n
         p3 = p2
         p2 = p1
         p1 = ((2*j - 1)*z*p2 - (j - 1)*p3)/j
      end do
      pp = n*(z*p1 - p2)/(z*z - 1.0_dp)
      z1 = z
      z = z1 - p1/pp
      if (abs(z - z1) < 1.0e-15_dp) exit
   end do
   x(i) = -z
   x(n + 1 - i) = z
   w(i) = 2.0_dp/((1.0_dp - z*z)*pp*pp)
   w(n + 1 - i) = w(i)
end do
end subroutine gauss_legendre

real(kind=dp) function hit_rate(values) result(h)
real(kind=dp), intent(in) :: values(:)
logical :: valid(size(values))
valid = is_finite(values)
h = safe_divide(real(count(valid .and. values > 0.0_dp), dp), real(count(valid), dp), &
   fill_value=nan())
end function hit_rate

!> (annualized_mean, annualized_vol, annualized_ir, hit_rate)
function annualized_return_stats(returns, annualization_factor) result(s)
real(kind=dp), intent(in) :: returns(:), annualization_factor
real(kind=dp) :: s(4)
s(1) = nanmean(returns)*annualization_factor
s(2) = nanstd(returns)*sqrt(annualization_factor)
s(3) = safe_divide(s(1), s(2), fill_value=nan())
s(4) = hit_rate(returns)
end function annualized_return_stats

real(kind=dp) function nanmean(x) result(m)
real(kind=dp), intent(in) :: x(:)
integer :: n
n = count(.not. is_nan(x))
if (n == 0) then
   m = nan()
else
   m = sum(x, mask=.not. is_nan(x))/n
end if
end function nanmean

!> standard deviation (ddof = 1) ignoring NaN
real(kind=dp) function nanstd(x) result(s)
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: m
integer :: n
n = count(.not. is_nan(x))
if (n < 2) then
   s = nan()
else
   m = nanmean(x)
   s = sqrt(sum((x - m)**2, mask=.not. is_nan(x))/(n - 1))
end if
end function nanstd

!> numpy.nanquantile (linear interpolation) of x at probability q
real(kind=dp) function nanquantile(x, q) result(v)
real(kind=dp), intent(in) :: x(:), q
real(kind=dp), allocatable :: s(:)
real(kind=dp) :: pos, frac, a, b
integer :: lo, n
s = pack(x, .not. is_nan(x))
n = size(s)
if (n == 0) then
   v = nan()
   return
end if
call sort(s)
pos = q*(n - 1)
lo = floor(pos)
frac = pos - lo
lo = min(lo, n - 1)
a = s(lo + 1)
b = s(min(lo + 2, n))
if (frac >= 0.5_dp) then
   v = b - (b - a)*(1.0_dp - frac)
else
   v = a + (b - a)*frac
end if
end function nanquantile

!> ascending sort (insertion sort for short arrays, otherwise heap sort)
subroutine sort(a)
real(kind=dp), intent(inout) :: a(:)
real(kind=dp) :: tmp
integer :: n, i, j, root, child, last
n = size(a)
if (n < 2) return
do i = n/2, 1, -1
   root = i
   do
      child = 2*root
      if (child > n) exit
      if (child < n) then
         if (a(child + 1) > a(child)) child = child + 1
      end if
      if (a(root) >= a(child)) exit
      tmp = a(root)
      a(root) = a(child)
      a(child) = tmp
      root = child
   end do
end do
do last = n, 2, -1
   tmp = a(1)
   a(1) = a(last)
   a(last) = tmp
   root = 1
   do
      child = 2*root
      if (child > last - 1) exit
      if (child < last - 1) then
         if (a(child + 1) > a(child)) child = child + 1
      end if
      if (a(root) >= a(child)) exit
      tmp = a(root)
      a(root) = a(child)
      a(child) = tmp
      root = child
   end do
end do
j = 0
end subroutine sort

! ------------------------------------------------------------------------------------------
! summaries
! ------------------------------------------------------------------------------------------

!> rows spearman_ic, pearson_ic; columns mean, std, icir, t_stat, p_value, mean_ci_lower,
!> mean_ci_upper, hit_rate
function ev_ic_summary(self) result(s)
class(alpha_forecast_evaluation), intent(in) :: self
real(kind=dp) :: s(2, 8)
s(1, :) = correlation_stats(self%spearman_ic, self%evaluation_positions, self%holding_period, &
   self%evaluation_step)
s(2, :) = correlation_stats(self%pearson_ic, self%evaluation_positions, self%holding_period, &
   self%evaluation_step)
end function ev_ic_summary

!> rows rank_weighted_portfolio, zscore_weighted_portfolio; columns annualized_mean,
!> annualized_vol, annualized_ir, hit_rate, mean_turnover
function ev_portfolio_summary(self) result(s)
class(alpha_forecast_evaluation), intent(in) :: self
real(kind=dp) :: s(2, 5)
s(1, 1:4) = annualized_return_stats(self%rank_weighted_portfolio_return, &
   self%annualization_factor)
s(1, 5) = nanmean(self%rank_weighted_turnover)
s(2, 1:4) = annualized_return_stats(self%zscore_weighted_portfolio_return, &
   self%annualization_factor)
s(2, 5) = nanmean(self%zscore_weighted_turnover)
end function ev_portfolio_summary

!> one row per quantile; columns annualized_mean, annualized_vol, annualized_ir, hit_rate
function ev_quantile_summary(self) result(s)
class(alpha_forecast_evaluation), intent(in) :: self
real(kind=dp), allocatable :: s(:, :)
integer :: i
allocate (s(size(self%quantiles), 4))
do i = 1, size(self%quantiles)
   s(i, :) = annualized_return_stats(self%quantile_spread(:, i), self%annualization_factor)
end do
end function ev_quantile_summary

!> calibration_slope, mean_forecast, std_forecast, mean_target, std_target, n_bins
function ev_calibration_summary(self) result(s)
class(alpha_forecast_evaluation), intent(in) :: self
real(kind=dp) :: s(6)
s = [self%calibration_slope, self%mean_forecast, self%std_forecast, self%mean_target, &
   self%std_target, real(size(self%calibration_curve, 1), dp)]
end function ev_calibration_summary

!> mean_coverage, min_coverage, mean_n_valid_assets, min_n_valid_assets
function ev_coverage_summary(self) result(s)
class(alpha_forecast_evaluation), intent(in) :: self
real(kind=dp) :: s(4)
s(1) = nanmean(self%coverage)
s(2) = minval(self%coverage, mask=.not. is_nan(self%coverage))
s(3) = real(sum(self%n_valid_assets), dp)/size(self%n_valid_assets)
s(4) = real(minval(self%n_valid_assets), dp)
end function ev_coverage_summary

!> one row per selected factor; columns mean, std, ir, t_stat, p_value, mean_ci_lower,
!> mean_ci_upper, hit_rate (empty without factor correlations)
function ev_factor_correlation_summary(self, factors, families, names) result(s)
class(alpha_forecast_evaluation), intent(in) :: self
character(len=*), intent(in), optional :: factors(:), families(:)
character(len=label_len), allocatable, intent(out), optional :: names(:)
real(kind=dp), allocatable :: s(:, :)
integer, allocatable :: idx(:)
character(len=label_len), allocatable :: nm(:)
integer :: i
if (.not. allocated(self%factor_correlation) .or. size(self%factor_names) == 0) then
   allocate (s(0, 8))
   if (present(names)) allocate (names(0))
   return
end if
if (allocated(self%factor_families)) then
   call resolve_factor_subset(self%factor_names, idx, nm, self%factor_families, factors, &
      families)
else
   call resolve_factor_subset(self%factor_names, idx, nm, factor_names_to_keep=factors, &
      family_names_to_keep=families)
end if
allocate (s(size(idx), 8))
do i = 1, size(idx)
   s(i, :) = correlation_stats(self%factor_correlation(:, idx(i)))
end do
if (present(names)) names = nm
end function ev_factor_correlation_summary

function ev_holding_period_summary(self) result(s)
class(alpha_forecast_evaluation), intent(in) :: self
real(kind=dp), allocatable :: s(:, :)
s = self%holding_period_diagnostics
end function ev_holding_period_summary

function ev_decay_summary(self) result(s)
class(alpha_forecast_evaluation), intent(in) :: self
real(kind=dp), allocatable :: s(:, :)
s = self%decay
end function ev_decay_summary

!> names of the evaluations (names, else their names, else "Estimator i")
function cmp_names(self) result(names)
class(alpha_forecast_comparison), intent(in) :: self
character(len=label_len), allocatable :: names(:)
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
end function cmp_names

!> the IC summaries side by side: (2, 8*n_evaluations)
function cmp_ic_summary(self) result(s)
class(alpha_forecast_comparison), intent(in) :: self
real(kind=dp), allocatable :: s(:, :)
integer :: i
allocate (s(2, 8*size(self%evaluations)))
do i = 1, size(self%evaluations)
   s(:, 8*(i - 1) + 1:8*i) = self%evaluations(i)%ic_summary()
end do
end function cmp_ic_summary

!> the portfolio summaries side by side: (2, 5*n_evaluations)
function cmp_portfolio_summary(self) result(s)
class(alpha_forecast_comparison), intent(in) :: self
real(kind=dp), allocatable :: s(:, :)
integer :: i
allocate (s(2, 5*size(self%evaluations)))
do i = 1, size(self%evaluations)
   s(:, 5*(i - 1) + 1:5*i) = self%evaluations(i)%portfolio_summary()
end do
end function cmp_portfolio_summary

end module skf_alpha_evaluation

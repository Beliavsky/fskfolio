!> Tests of skf_alpha (FixedWeightedAlpha, EWSharpeOptimalAlpha, PredictorAlpha) and
!> skf_alpha_evaluation (alpha_forecast_evaluation) against skfolio (reference values from
!> tools/ref_alpha.py). Bootstrap p-values and confidence intervals use a different random
!> generator than numpy and are compared loosely.
program test_alpha
use skf_kinds, only: dp, nan, is_nan, set_warnings
use skf_io, only: label_len
use skf_asset_panel, only: asset_panel
use skf_stats, only: cs_weighting_inverse_idio_variance
use skf_cs_linear_model, only: ridge_regressor
use skf_descriptors
use skf_alpha
use skf_alpha_evaluation
use skf_test_utils, only: load_reference, ref, ref_matrix, check, check_true, finish_tests
use skf_test_panel, only: reference_panel
implicit none
type(asset_panel) :: x, xa, xb
type(fixed_weighted_alpha) :: fwa
type(ew_sharpe_optimal_alpha) :: ewsa
type(predictor_alpha) :: pa
type(alpha_forecast_evaluation) :: ev, ev2
type(alpha_forecast_comparison) :: cmp
real(kind=dp), allocatable :: y(:, :), a(:, :), b(:, :)
integer :: n, na, i

call load_reference('test/reference_alpha.txt')
call set_warnings(.false.)
x = reference_panel()
n = x%n_observations()
na = x%n_assets()

! FixedWeightedAlpha
fwa = fixed_weighted_alpha(descriptors=descs(2), forecast_scale=0.01_dp)
call check('fwa', flat(fwa%fit_transform(x)))
call check('fwa_alpha', fwa%alpha)
fwa = fixed_weighted_alpha(descriptors=descs(3), forecast_scale=0.02_dp, &
   weights=[0.6_dp, -0.3_dp, 0.1_dp], min_coverage=0.6_dp, &
   forecast_unit=forecast_unit_idio_sharpe, &
   neutralize_against=[character(len=64) :: 'style'])
call check('fwa_sharpe', flat(fwa%fit_transform(x)))

! EWSharpeOptimalAlpha
ewsa = ew_sharpe_optimal_alpha(descriptors=descs(3), half_life=20.0_dp)
call check('ewsa', flat(ewsa%fit_transform(x)), atol=1.0e-12_dp, rtol=1.0e-7_dp)
call check('ewsa_alpha', ewsa%alpha, atol=1.0e-12_dp, rtol=1.0e-7_dp)
call check('ewsa_coef', ewsa%coef, rtol=1.0e-7_dp)
ewsa = ew_sharpe_optimal_alpha(descriptors=descs(2), half_life=15.0_dp, horizon=2, &
   signal_lag=2, forecast_unit=forecast_unit_idio_sharpe, &
   neutralize_against=[character(len=64) :: 'mkt', 'val'], transform_by_group='industry', &
   forecast_scale=0.5_dp)
call check('ewsa_sharpe', flat(ewsa%fit_transform(x)), atol=1.0e-12_dp, rtol=1.0e-7_dp)
ewsa = ew_sharpe_optimal_alpha(descriptors=descs(3), half_life=20.0_dp)
xa = x%isel(observations=[(i, i=1, 70)])
xb = x%isel(observations=[(i, i=71, n)])
a = ewsa%partial_fit_transform(xa)
b = ewsa%partial_fit_transform(xb)
y = ref_matrix('ewsa_online', na)
y(1:70, :) = a
y(71:, :) = b
call check('ewsa_online', flat(y), atol=1.0e-12_dp, rtol=1.0e-7_dp)
call check('ewsa_online_alpha', ewsa%alpha, atol=1.0e-12_dp, rtol=1.0e-7_dp)

! PredictorAlpha
pa = predictor_alpha(descriptors=descs(3))
allocate (pa%predictor, source=ridge_regressor(alpha=1.0_dp))
call pa%fit(x)
call check('pa_alpha', pa%alpha, atol=1.0e-12_dp, rtol=1.0e-7_dp)
call check('pa_calibration', [pa%calibration_coef], rtol=1.0e-7_dp)
pa = predictor_alpha(descriptors=descs(2), calibrate_to_return_units=.false., horizon=3, &
   forecast_scale=2.0_dp)
allocate (pa%predictor, source=ridge_regressor(alpha=0.5_dp))
call pa%fit(x)
call check('pa_nocal_alpha', pa%alpha, atol=1.0e-12_dp, rtol=1.0e-7_dp)
pa = predictor_alpha(descriptors=descs(3), cv=3, forecast_unit=forecast_unit_idio_sharpe, &
   half_life=10.0_dp)
allocate (pa%predictor, source=ridge_regressor(alpha=1.0_dp))
call pa%fit(x)
call check('pa_sharpe_alpha', pa%alpha, atol=1.0e-12_dp, rtol=1.0e-7_dp)
call check('pa_sharpe_calibration', [pa%calibration_coef], rtol=1.0e-7_dp)

! alpha_forecast_evaluation
ewsa = ew_sharpe_optimal_alpha(descriptors=descs(3), half_life=20.0_dp)
ev = evaluate_alpha_forecast(ewsa, x, holding_period=1, n_forward_periods=4, &
   quantiles=[0.2_dp, 0.4_dp])
call check('ev_index', real(ev%evaluation_index - 1, dp))
call check('ev_spearman_ic', ev%spearman_ic, rtol=1.0e-7_dp, atol=1.0e-12_dp)
call check('ev_pearson_ic', ev%pearson_ic, rtol=1.0e-7_dp, atol=1.0e-12_dp)
call check('ev_rank_weighted_portfolio_return', ev%rank_weighted_portfolio_return, &
   rtol=1.0e-7_dp, atol=1.0e-12_dp)
call check('ev_zscore_weighted_portfolio_return', ev%zscore_weighted_portfolio_return, &
   rtol=1.0e-7_dp, atol=1.0e-12_dp)
call check('ev_rank_weighted_turnover', ev%rank_weighted_turnover, rtol=1.0e-7_dp, &
   atol=1.0e-12_dp)
call check('ev_zscore_weighted_turnover', ev%zscore_weighted_turnover, rtol=1.0e-7_dp, &
   atol=1.0e-12_dp)
call check('ev_quantile_spread', flat(ev%quantile_spread), rtol=1.0e-7_dp, atol=1.0e-12_dp)
call check('ev_n_valid_assets', real(ev%n_valid_assets, dp))
call check('ev_coverage', ev%coverage)
call check('ev_factor_correlation', flat(ev%factor_correlation), rtol=1.0e-7_dp, &
   atol=1.0e-12_dp)
call check('ev_scalars', [ev%calibration_slope, ev%mean_forecast, ev%std_forecast, &
   ev%mean_target, ev%std_target], rtol=1.0e-7_dp, atol=1.0e-14_dp)
call check('ev_calibration_curve', flat(ev%calibration_curve), rtol=1.0e-7_dp, &
   atol=1.0e-14_dp)
call check_summary('ev_ic_summary', ev%ic_summary())
call check('ev_portfolio_summary', flat(ev%portfolio_summary()), rtol=1.0e-7_dp, &
   atol=1.0e-12_dp)
call check('ev_quantile_summary', flat(ev%quantile_summary()), rtol=1.0e-7_dp, &
   atol=1.0e-12_dp)
call check('ev_coverage_summary', ev%coverage_summary())
call check_summary('ev_factor_summary', ev%factor_correlation_summary())
call check_window('ev_holding', ev%holding_period_summary())
call check_window('ev_decay', ev%decay_summary())

fwa = fixed_weighted_alpha(descriptors=descs(2), forecast_scale=0.01_dp)
ev2 = evaluate_alpha_forecast(fwa, x, holding_period=2, signal_lag=0, evaluation_step=1, &
   n_forward_periods=3, cs_weighting=cs_weighting_inverse_idio_variance, &
   factor_correlation_method=0, min_count=4)
call check('ev2_spearman_ic', ev2%spearman_ic, rtol=1.0e-7_dp, atol=1.0e-12_dp)
call check('ev2_pearson_ic', ev2%pearson_ic, rtol=1.0e-7_dp, atol=1.0e-12_dp)
call check('ev2_quantile_spread', flat(ev2%quantile_spread), rtol=1.0e-7_dp, atol=1.0e-12_dp)
call check('ev2_scalars', [ev2%calibration_slope, ev2%mean_forecast, ev2%std_forecast, &
   ev2%mean_target, ev2%std_target], rtol=1.0e-7_dp, atol=1.0e-14_dp)
call check_summary('ev2_ic_summary', ev2%ic_summary())
call check_window('ev2_holding', ev2%holding_period_summary())
call check_window('ev2_decay', ev2%decay_summary())
call check_true('ev2_no_factor_correlation', .not. allocated(ev2%factor_correlation))

cmp%evaluations = [ev, ev2]
y = cmp%ic_summary()
a = ev2%ic_summary()
call check_true('comparison', size(y, 2) == 16 .and. y(1, 9) == a(1, 1))

call finish_tests('test_alpha')

contains

function descs(k) result(d)
integer, intent(in) :: k
type(named_descriptor), allocatable :: d(:)
d = [named_descriptor('mom', ew_momentum(half_life=10.0_dp, skip=5)), &
   named_descriptor('btp', book_to_price()), named_descriptor('size', log_market_cap())]
d = d(1:k)
end function descs

!> summary tables with columns mean, std, ratio, t_stat, p_value, ci_lower, ci_upper,
!> hit_rate: exact for the deterministic columns, loose for the bootstrap ones
subroutine check_summary(name, s)
character(len=*), intent(in) :: name
real(kind=dp), intent(in) :: s(:, :)
real(kind=dp), allocatable :: r(:, :)
r = ref_matrix(name, 8)
call check(name//'_exact', flat(s(:, [1, 2, 3, 4, 8])), expected=flat(r(:, [1, 2, 3, 4, 8])), &
   rtol=1.0e-6_dp, atol=1.0e-10_dp)
call check(name//'_p_value', flat(s(:, 5:5)), expected=flat(r(:, 5:5)), atol=0.02_dp, &
   rtol=0.0_dp)
call check(name//'_ci', flat(s(:, 6:7)), expected=flat(r(:, 6:7)), &
   atol=0.05_dp*maxval(abs(r(:, 6:7)), mask=.not. is_nan(r(:, 6:7))), rtol=0.0_dp)
end subroutine check_summary

!> forward-window tables (17 columns): p-values and intervals (columns 4-6 and 10-12) loose
subroutine check_window(name, s)
character(len=*), intent(in) :: name
real(kind=dp), intent(in) :: s(:, :)
real(kind=dp), allocatable :: r(:, :)
integer, parameter :: exact(9) = [1, 2, 3, 7, 8, 9, 13, 14, 15]
r = ref_matrix(name, 17)
call check(name//'_exact', flat(s(:, exact)), expected=flat(r(:, exact)), rtol=1.0e-6_dp, &
   atol=1.0e-10_dp)
call check(name//'_coverage', s(:, 17), expected=r(:, 17))
call check(name//'_p_value', flat(s(:, [4, 10])), expected=flat(r(:, [4, 10])), &
   atol=0.02_dp, rtol=0.0_dp)
call check(name//'_ci', flat(s(:, [5, 6, 11, 12])), expected=flat(r(:, [5, 6, 11, 12])), &
   atol=0.05_dp*max(maxval(abs(r(:, [5, 6, 11, 12])), &
   mask=.not. is_nan(r(:, [5, 6, 11, 12]))), 1.0e-12_dp), rtol=0.0_dp)
end subroutine check_window

function flat(m) result(v)
real(kind=dp), intent(in) :: m(:, :)
real(kind=dp), allocatable :: v(:)
v = reshape(transpose(m), [size(m)])
end function flat

end program test_alpha

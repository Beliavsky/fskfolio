!> Tests of skf_measures against skfolio.measures.
program test_measures
use skf_kinds, only: dp, nan
use skf_io, only: frame
use skf_datasets, only: load_sp500_dataset
use skf_preprocessing, only: prices_to_returns
use skf_measures
use skf_test_utils, only: load_reference, ref, ref_matrix, check, check_true, finish_tests
implicit none
type(frame) :: prices, ret
real(kind=dp), allocatable :: x(:, :), xn(:, :), w(:), d(:, :), dc(:, :), sr(:)
real(kind=dp) :: betas(6)
character(len=3) :: bnames(6)
integer :: i0, n, m, k, t
character(len=:), allocatable :: tag
call load_reference('test/reference_measures.txt')
call load_sp500_dataset(prices)
i0 = findloc(prices%index >= '2018-01-01', .true., dim=1)
prices%index = prices%index(i0:)
prices%values = prices%values(i0:, :)
call prices_to_returns(prices, ret)
x = ret%values
n = size(x, 1)
m = size(x, 2)
call check('shape', [real(n, dp), real(m, dp)])
w = ref('sample_weight')
betas = [0.95_dp, 0.9_dp, 0.5_dp, 0.99_dp, 0.0_dp, 1.0_dp]
bnames = ['095', '09 ', '05 ', '099', '00 ', '10 ']
d = get_drawdowns(x)
dc = get_drawdowns(x, compounded=.true.)
do t = 1, 2
   if (t == 1) then
      tag = ''
      call check(tag//'mean', mean(x))
      call check(tag//'mad', mean_absolute_deviation(x))
      call check(tag//'mad_mar', mean_absolute_deviation(x, min_acceptable_return=0.001_dp))
      call check(tag//'flpm', first_lower_partial_moment(x))
      call check(tag//'flpm_mar', first_lower_partial_moment(x, min_acceptable_return=0.0005_dp))
      call check(tag//'variance', variance(x))
      call check(tag//'variance_biased', variance(x, biased=.true.))
      call check(tag//'semi_variance', semi_variance(x))
      call check(tag//'semi_variance_mar', semi_variance(x, min_acceptable_return=0.0_dp))
      call check(tag//'semi_variance_biased', semi_variance(x, biased=.true.))
      call check(tag//'std', standard_deviation(x))
      call check(tag//'semi_deviation', semi_deviation(x))
      call check(tag//'third_cm', third_central_moment(x))
      call check(tag//'fourth_cm', fourth_central_moment(x))
      call check(tag//'fourth_lpm', fourth_lower_partial_moment(x))
      call check(tag//'skew', skew(x))
      call check(tag//'kurtosis', kurtosis(x))
      do k = 1, 6
         call check(tag//'var_'//trim(bnames(k)), value_at_risk(x, beta=betas(k)))
         call check(tag//'cvar_'//trim(bnames(k)), cvar(x, beta=betas(k)))
         call check(tag//'evar_'//trim(bnames(k)), evar(x, beta=betas(k)), rtol=1.0e-7_dp)
      end do
      call check(tag//'erm', entropic_risk_measure(x))
      call check(tag//'erm_theta', entropic_risk_measure(x, theta=0.5_dp, beta=0.9_dp))
      call check(tag//'dar', drawdown_at_risk(d))
      call check(tag//'cdar', cdar(d))
      call check(tag//'cdar_c', cdar(dc, beta=0.9_dp))
      call check(tag//'edar', edar(d), rtol=1.0e-7_dp)
      call check(tag//'add', average_drawdown(d))
      call check(tag//'ulcer', ulcer_index(d))
      call check(tag//'gmd', gini_mean_difference(x))
      call check(tag//'corr', reshape(transpose(correlation(x(:, 1:5))), [25]))
   else
      tag = 'w_'
      call check(tag//'mean', mean(x, w))
      call check(tag//'mad', mean_absolute_deviation(x, sample_weight=w))
      call check(tag//'mad_mar', mean_absolute_deviation(x, 0.001_dp, w))
      call check(tag//'flpm', first_lower_partial_moment(x, sample_weight=w))
      call check(tag//'flpm_mar', first_lower_partial_moment(x, 0.0005_dp, w))
      call check(tag//'variance', variance(x, sample_weight=w))
      call check(tag//'variance_biased', variance(x, biased=.true., sample_weight=w))
      call check(tag//'semi_variance', semi_variance(x, sample_weight=w))
      call check(tag//'semi_variance_mar', semi_variance(x, 0.0_dp, w))
      call check(tag//'semi_variance_biased', semi_variance(x, sample_weight=w, biased=.true.))
      call check(tag//'std', standard_deviation(x, w))
      call check(tag//'semi_deviation', semi_deviation(x, sample_weight=w))
      call check(tag//'third_cm', third_central_moment(x, w))
      call check(tag//'fourth_cm', fourth_central_moment(x, w))
      call check(tag//'fourth_lpm', fourth_lower_partial_moment(x, sample_weight=w))
      call check(tag//'skew', skew(x, w))
      call check(tag//'kurtosis', kurtosis(x, w))
      do k = 1, 6
         call check(tag//'var_'//trim(bnames(k)), value_at_risk(x, betas(k), w))
         call check(tag//'cvar_'//trim(bnames(k)), cvar(x, betas(k), w))
         call check(tag//'evar_'//trim(bnames(k)), evar(x, betas(k), w), rtol=1.0e-7_dp)
      end do
      call check(tag//'erm', entropic_risk_measure(x, sample_weight=w))
      call check(tag//'erm_theta', entropic_risk_measure(x, 0.5_dp, 0.9_dp, w))
      call check(tag//'dar', drawdown_at_risk(d, sample_weight=w))
      call check(tag//'cdar', cdar(d, sample_weight=w))
      call check(tag//'cdar_c', cdar(dc, 0.9_dp, w))
      call check(tag//'edar', edar(d, sample_weight=w), rtol=1.0e-7_dp)
      call check(tag//'add', average_drawdown(d, w))
      call check(tag//'ulcer', ulcer_index(d, w))
      call check(tag//'gmd', gini_mean_difference(x, w))
      call check(tag//'corr', reshape(transpose(correlation(x(:, 1:5), w)), [25]))
   end if
end do
call check('worst', worst_realization(x))
call check('mdd', max_drawdown(d))
block
   real(kind=dp), allocatable :: c(:, :)
   c = get_cumulative_returns(x)
   call check('cumret_last', c(n, :))
   c = get_cumulative_returns(x, compounded=.true.)
   call check('cumret_c_last', c(n, :))
   call check('dd_c_min', minval(dc, dim=1))
end block
call check('owa5', owa_gmd_weights(5))
call check('ena', [effective_number_assets([0.5_dp, 0.3_dp, 0.2_dp])])
call check('emsr', [expected_max_sharpe_ratio(100.0_dp, 0.5_dp, 0.1_dp)], rtol=1.0e-12_dp)
call check('psr', probabilistic_sharpe_ratio(x, benchmark_sharpe_ratio=0.01_dp))
sr = mean(x)/standard_deviation(x, biased=.true.)
call check('dsr', deflated_sharpe_ratio(x, sr))
! missing values
xn = x
xn(4:10, 3) = nan()
xn(101:150, 6) = nan()
xn(1, 1) = nan()
call check('nan_mean', mean(xn))
call check('nan_variance', variance(xn))
call check('nan_semi_variance', semi_variance(xn))
call check('nan_cvar', cvar(xn))
call check('nan_evar', evar(xn), rtol=1.0e-7_dp)
call check('nan_gmd', gini_mean_difference(xn))
call check('nan_skew', skew(xn))
call check('nan_w_variance', variance(xn, sample_weight=w))
call check('nan_w_cvar', cvar(xn, sample_weight=w))
block
   real(kind=dp), allocatable :: dd(:)
   dd = get_drawdowns(xn(:, 3), compounded=.true.)
   call check('nan_dd_c', dd(1:20))
end block
! enums
call check_true('label sharpe', measure_label(ratio_annualized_sharpe_ratio) == 'Annualized Sharpe Ratio')
call check_true('label cvar', measure_label(risk_cvar) == 'CVaR')
call check_true('label evar', measure_label(risk_evar) == 'EVaR')
call check_true('label semi', measure_label(risk_semi_variance) == 'Semi-Variance')
call check_true('label cdar ratio', measure_label(ratio_cdar_ratio) == 'CDaR Ratio')
call check_true('label var', measure_label(extra_value_at_risk) == 'Value at Risk')
call check_true('label mad', measure_label(risk_mean_absolute_deviation) == 'Mean Absolute Deviation')
call check_true('linked', linked_risk_measure(ratio_cdar_ratio) == risk_cdar)
call check_true('linked calmar', linked_risk_measure(ratio_calmar_ratio) == risk_max_drawdown)
call check_true('annualized', annualized_measure(risk_variance) == risk_annualized_variance)
call check_true('non annualized', non_annualized_measure(ratio_annualized_sortino_ratio) == &
   ratio_sortino_ratio)
call finish_tests('test_measures')
end program test_measures

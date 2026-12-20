!> Tests of skf_validation, skf_online_validation, skf_online_search,
!> skf_covariance_forecast_evaluation and skf_grid_search against skfolio's cross_val_predict,
!> online_predict, online_score, OnlineGridSearch, covariance_forecast_evaluation,
!> online_covariance_forecast_evaluation and scikit-learn's GridSearchCV.
module test_model_selection_helpers
use skf_kinds, only: dp
use skf_measures, only: risk_variance, risk_cvar, risk_cdar, risk_mean_absolute_deviation
use skf_optimization_base, only: base_optimization
use skf_moments_base, only: base_covariance_estimator
use skf_covariance_ew, only: ew_covariance
use skf_empirical_prior, only: empirical_prior
use skf_hrp, only: hierarchical_risk_parity
implicit none
real(kind=dp), parameter :: cov_half_lives(4) = [10.0_dp, 30.0_dp, 60.0_dp, 120.0_dp]
real(kind=dp), parameter :: hrp_half_lives(3) = [20.0_dp, 60.0_dp, 120.0_dp]
integer, parameter :: grid_rms(4) = [risk_variance, risk_cvar, risk_cdar, &
   risk_mean_absolute_deviation]
contains
subroutine configure_cov(estimator, i)
class(base_covariance_estimator), intent(inout) :: estimator
integer, intent(in) :: i
select type (estimator)
type is (ew_covariance)
   estimator%half_life = cov_half_lives(i)
end select
end subroutine configure_cov

subroutine configure_hrp_half_life(estimator, i)
class(base_optimization), intent(inout) :: estimator
integer, intent(in) :: i
select type (estimator)
type is (hierarchical_risk_parity)
   select type (pr => estimator%prior_estimator)
   type is (empirical_prior)
      select type (c => pr%covariance_estimator)
      type is (ew_covariance)
         c%half_life = hrp_half_lives(i)
      end select
   end select
end select
end subroutine configure_hrp_half_life

subroutine configure_hrp_risk(estimator, i)
class(base_optimization), intent(inout) :: estimator
integer, intent(in) :: i
select type (estimator)
type is (hierarchical_risk_parity)
   estimator%risk_measure = grid_rms(i)
end select
end subroutine configure_hrp_risk
end module test_model_selection_helpers

program test_model_selection
use skf_kinds, only: dp
use skf_io, only: frame
use skf_datasets, only: load_sp500_dataset
use skf_preprocessing, only: prices_to_returns
use skf_measures
use skf_portfolio, only: multi_period_portfolio
use skf_population, only: population
use skf_optimization_base, only: portfolio_params
use skf_naive, only: equal_weighted, inverse_volatility
use skf_hrp, only: hierarchical_risk_parity
use skf_empirical_prior, only: empirical_prior
use skf_expected_returns, only: ew_mu
use skf_covariance, only: empirical_covariance
use skf_covariance_ew, only: ew_covariance
use skf_walk_forward, only: walk_forward, cv_split
use skf_combinatorial, only: combinatorial_purged_cv
use skf_randomized_cv, only: multiple_randomized_cv
use skf_validation, only: kfold, named_estimator, cross_val_predict, make_named_estimator
use skf_online_validation, only: online_predict, online_score, online_score_per_step
use skf_covariance_forecast_evaluation, only: covariance_evaluation, &
   covariance_comparison, covariance_forecast_evaluation, &
   online_covariance_forecast_evaluation
use skf_online_search, only: online_grid_search
use skf_grid_search, only: grid_search_cv
use skf_test_utils, only: load_reference, ref, ref_matrix, check, check_true, finish_tests
use test_model_selection_helpers
implicit none
type(frame) :: prices, ret
real(kind=dp), allocatable :: x(:, :), w3(:, :), ones(:, :)
type(walk_forward) :: wf, wfe
type(kfold) :: kf
type(combinatorial_purged_cv) :: cp
type(multiple_randomized_cv) :: mr
type(multi_period_portfolio) :: mpp
type(population) :: pop
type(portfolio_params) :: pp
type(inverse_volatility) :: iv
type(equal_weighted) :: ew
type(hierarchical_risk_parity) :: hrp, hrp_ew
type(empirical_prior) :: prior
type(named_estimator) :: col(2)
type(covariance_evaluation) :: ev
type(covariance_comparison) :: cmp
type(online_grid_search) :: ogs
type(grid_search_cv) :: gs
type(cv_split), allocatable :: splits(:)
integer :: i0, k, st
real(kind=dp), parameter :: rt = 1.0e-8_dp, rto = 1.0e-6_dp

call load_reference('test/reference_model_selection.txt')
call load_sp500_dataset(prices)
i0 = findloc(prices%index >= '2018-01-01', .true., dim=1)
prices%index = prices%index(i0:)
prices%values = prices%values(i0:, :)
call prices_to_returns(prices, ret)
x = ret%values
call check('shape', [real(size(x, 1), dp), real(size(x, 2), dp)])

! ------------------------------------------------------------ cross_val_predict
wf%train_size = 252
wf%test_size = 63
call cross_val_predict(iv, x, wf, mpp)
call check_mpp('wf_iv', mpp, rt)
call check('wf_iv_turnover', [(mpp%portfolios(k)%turnover(), k=1, mpp%n_portfolios())])
call check('wf_iv_w0', mpp%portfolios(1)%weights)
call check('wf_iv_w3', mpp%portfolios(4)%weights)
call wf%split(size(x, 1), splits)
call cross_val_predict(iv, x, splits(size(splits):1:-1), mpp, sequential=.true.)
call check('splits_iv_returns', mpp%returns, expected=ref('wf_iv_returns'))
call check('splits_iv_turnover', [(mpp%portfolios(k)%turnover(), k=1, mpp%n_portfolios())], &
   expected=ref('wf_iv_turnover'))

wfe = wf
wfe%expand_train = .true.
call cross_val_predict(hrp, x, wfe, mpp)
call check_mpp('wf_hrp', mpp, rto)

kf%n_splits = 5
call cross_val_predict(hrp, x, kf, mpp)
call check_mpp('kf_hrp', mpp, rto)

kf%n_splits = 4
pp%annualization_factor = 52.0_dp
pp%has_risk_free_rate = .true.
pp%risk_free_rate = 1.0e-4_dp
call cross_val_predict(iv, x, kf, mpp, column_indices=[(k, k=4, 15)], portfolio_params=pp)
call check_mpp('kf_iv_cols', mpp, rt)
call check('kf_iv_cols_child_asharpe', [(mpp%portfolios(k)%measure( &
   ratio_annualized_sharpe_ratio), k=1, mpp%n_portfolios())])

! sequential path (weight drift)
pp = portfolio_params()
pp%weight_drift = .true.
call cross_val_predict(iv, x, wf, mpp, portfolio_params=pp)
call check_mpp('wf_iv_seq', mpp, rt)
call check('wf_iv_seq_turnover', [(mpp%portfolios(k)%turnover(), k=1, mpp%n_portfolios())])
call check('wf_iv_seq_ending', mpp%portfolios(3)%ending_weights)

cp%n_folds = 6
cp%n_test_folds = 2
cp%purged_size = 5
cp%embargo_size = 3
call cross_val_predict(ew, x, cp, pop)
call check_pop('cp_ew', pop, rt)
call cross_val_predict(hrp, x, cp, pop)
call check_pop('cp_hrp', pop, rto)
call check('cp_hrp_returns0', pop%items(1)%p%returns, rtol=rto)
call check_true('cp names', pop%items(2)%p%name == 'path_1')

col(1) = make_named_estimator('ew', ew)
col(2) = make_named_estimator('iv', iv)
call cross_val_predict(col, x, wf, pop)
call check_pop('col_wf', pop, rt)
call check_true('col names', pop%items(2)%p%name == 'iv' .and. pop%items(2)%p%tag == 'iv')

mr%walk_forward%train_size = 252
mr%walk_forward%test_size = 63
mr%n_subsamples = 4
mr%asset_subset_size = 6
mr%window_size = 700
mr%has_random_state = .true.
mr%random_state = 3
call cross_val_predict(iv, x, mr, pop)
call check_pop('mr_iv', pop, rt)

! ------------------------------------------------------------ online validation
allocate (prior%mu_estimator, source=ew_mu(half_life=30.0_dp))
allocate (prior%covariance_estimator, source=ew_covariance(half_life=30.0_dp))
allocate (hrp_ew%prior_estimator, source=prior)
call online_predict(hrp_ew, x, mpp, warmup_size=252, test_size=21)
call check_mpp('on_hrp', mpp, rto)
col(1) = make_named_estimator('fast', hrp_ew)
col(2) = make_named_estimator('ew', ew)
call online_predict(col, x, pop, warmup_size=252, test_size=21)
call check('on_col_returns', pop%items(1)%p%returns, rtol=rto, expected=ref('on_hrp_returns'))
call check_true('on_col names', pop%size() == 2 .and. pop%items(1)%p%name == 'fast')
call check('on_hrp_score', [online_score(hrp_ew, x, warmup_size=252, test_size=21)], &
   rtol=rto)
call check('on_hrp_score_cvar', [online_score(hrp_ew, x, warmup_size=252, test_size=21, &
   scoring=risk_cvar)], rtol=rto)
call online_predict(hrp_ew, x, mpp, warmup_size=300, test_size=50, purged_size=2, &
   reduce_test=.true.)
call check_mpp('on_hrp_red', mpp, rto)
call check('on_cov_score', [online_score(ew_covariance(half_life=30.0_dp), x, &
   warmup_size=252, test_size=5)])
call check('on_cov_steps', online_score_per_step(ew_covariance(half_life=30.0_dp), x, &
   warmup_size=252, test_size=5))

! ------------------------------------------------------------ covariance evaluation
ev = online_covariance_forecast_evaluation(ew_covariance(half_life=60.0_dp), x, &
   warmup_size=252, test_size=5)
call check_eval('ocfe', ev)
w3 = ref_matrix('weights3', size(x, 2))
ev = online_covariance_forecast_evaluation(ew_covariance(half_life=30.0_dp), x, &
   warmup_size=252, test_size=10, portfolio_weights=w3, purged_size=1)
call check_eval('ocfe3', ev)
ev = covariance_forecast_evaluation(empirical_covariance(), x, train_size=252, test_size=21, &
   name='empirical')
call check_eval('cfe_emp', ev)
allocate (ones(1, size(x, 2)))
ones = 1.0_dp
allocate (cmp%evaluations(2))
cmp%evaluations(1) = ev
ev = covariance_forecast_evaluation(ew_covariance(half_life=40.0_dp), x, train_size=252, &
   test_size=21, expand_train=.true., portfolio_weights=ones)
call check_eval('cfe_ew', ev)
cmp%evaluations(2) = ev
block
   real(kind=dp), allocatable :: s3(:, :, :)
   character(len=64), allocatable :: names(:)
   s3 = cmp%summary()
   call check('cmp_summary', [transpose(s3(2, :, :))], expected=ref('cfe_ew_summary'))
   names = cmp%display_names()
   call check_true('cmp names', names(1) == 'empirical' .and. names(2) == 'Estimator 1')
end block

! ------------------------------------------------------------ online search
ogs%warmup_size = 252
ogs%test_size = 5
call ogs%fit(ew_covariance(), configure_cov, 4, x)
call check('ogs_cov_score', ogs%mean_score(:, 1))
call check('ogs_cov_rank', real(ogs%rank(:, 1), dp))
call check('ogs_cov_best', [real(ogs%best_index - 1, dp)])
call check('ogs_cov_best_cov', [ogs%best_covariance_estimator%covariance])

ogs = online_grid_search()
ogs%warmup_size = 252
ogs%test_size = 21
ogs%scoring = [ratio_sharpe_ratio, risk_cvar]
ogs%refit_metric = 2
ogs%return_predictions = .true.
call ogs%fit(hrp_ew, configure_hrp_half_life, 3, x)
call check('ogs_hrp_sharpe', ogs%mean_score(:, 1), rtol=rto)
call check('ogs_hrp_cvar', ogs%mean_score(:, 2), rtol=rto)
call check('ogs_hrp_rank_sharpe', real(ogs%rank(:, 1), dp))
call check('ogs_hrp_rank_cvar', real(ogs%rank(:, 2), dp))
call check('ogs_hrp_best', [real(ogs%best_index - 1, dp)])
call check('ogs_hrp_best_score', [ogs%best_score], rtol=rto)
call check('ogs_hrp_best_w', ogs%best_estimator%weights, rtol=rto)
call check('ogs_hrp_pred1', ogs%predictions(2)%returns, rtol=rto)

! ------------------------------------------------------------ GridSearchCV
call wf%split(size(x, 1), splits)
call gs%fit(hierarchical_risk_parity(), configure_hrp_risk, 4, x, splits)
call check('gs_mean', gs%mean_test_score, rtol=rto)
call check('gs_std', gs%std_test_score, rtol=rto)
call check('gs_rank', real(gs%rank_test_score, dp))
call check('gs_split0', gs%split_test_score(:, 1), rtol=rto)
call check('gs_split5', gs%split_test_score(:, 6), rtol=rto)
call check('gs_best', [real(gs%best_index - 1, dp)])
call check('gs_best_w', gs%best_estimator%weights, rtol=rto)
gs = grid_search_cv()
gs%scoring = ratio_sortino_ratio
call kf%split(size(x, 1), splits, st)
call gs%fit(hierarchical_risk_parity(), configure_hrp_risk, 4, x, splits)
call check('gs_kf_mean', gs%mean_test_score, rtol=rto)
call check('gs_kf_std', gs%std_test_score, rtol=rto)
call check('gs_kf_rank', real(gs%rank_test_score, dp))
call check('gs_kf_best', [real(gs%best_index - 1, dp)])

call finish_tests('test_model_selection')

contains

subroutine check_mpp(prefix, mpp, tol)
character(len=*), intent(in) :: prefix
type(multi_period_portfolio), intent(in) :: mpp
real(kind=dp), intent(in) :: tol
call check(prefix//'_returns', mpp%returns, rtol=tol)
call check(prefix//'_n', [real(mpp%n_portfolios(), dp)])
call check(prefix//'_mean', [mpp%measure(perf_mean)], rtol=tol)
call check(prefix//'_std', [mpp%measure(risk_standard_deviation)], rtol=tol)
call check(prefix//'_sharpe', [mpp%measure(ratio_sharpe_ratio)], rtol=tol)
call check(prefix//'_asharpe', [mpp%measure(ratio_annualized_sharpe_ratio)], rtol=tol)
call check(prefix//'_cvar', [mpp%measure(risk_cvar)], rtol=tol)
call check(prefix//'_mdd', [mpp%measure(risk_max_drawdown)], rtol=tol)
call check(prefix//'_sortino', [mpp%measure(ratio_sortino_ratio)], rtol=tol)
end subroutine check_mpp

subroutine check_pop(prefix, pop, tol)
character(len=*), intent(in) :: prefix
type(population), intent(in) :: pop
real(kind=dp), intent(in) :: tol
integer :: k
call check(prefix//'_size', [real(pop%size(), dp)])
call check(prefix//'_mean', pop%measures(perf_mean), rtol=tol)
call check(prefix//'_std', pop%measures(risk_standard_deviation), rtol=tol)
call check(prefix//'_sharpe', pop%measures(ratio_sharpe_ratio), rtol=tol)
call check(prefix//'_asharpe', pop%measures(ratio_annualized_sharpe_ratio), rtol=tol)
call check(prefix//'_cvar', pop%measures(risk_cvar), rtol=tol)
call check(prefix//'_mdd', pop%measures(risk_max_drawdown), rtol=tol)
call check(prefix//'_sortino', pop%measures(ratio_sortino_ratio), rtol=tol)
call check(prefix//'_nobs', [(real(pop%items(k)%p%n_observations(), dp), k=1, pop%size())])
end subroutine check_pop

subroutine check_eval(prefix, ev)
character(len=*), intent(in) :: prefix
type(covariance_evaluation), intent(in) :: ev
call check(prefix//'_d2', ev%squared_mahalanobis_distance)
call check(prefix//'_mr', ev%mahalanobis_calibration_ratio)
call check(prefix//'_dr', ev%diagonal_calibration_ratio)
call check(prefix//'_psr', [transpose(ev%portfolio_standardized_return)])
call check(prefix//'_ql', [transpose(ev%portfolio_variance_qlike_loss)])
call check(prefix//'_nv', real(ev%n_valid_assets, dp))
call check(prefix//'_bias', ev%bias_statistic())
call check(prefix//'_summary', [transpose(ev%summary())])
call check(prefix//'_bss', ev%bias_statistic_summary())
call check(prefix//'_exc', [transpose(ev%exceedance_summary([0.95_dp, 0.99_dp]))])
end subroutine check_eval

end program test_model_selection

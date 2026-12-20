!> Tests of the convex optimizations (MeanRisk, RiskBudgeting, MaximumDiversification,
!> DistributionallyRobustCVaR, BenchmarkTracker) and of the uncertainty sets against skfolio
!> (reference values written by tools/ref_convex.py with CVXPY + Clarabel).
program test_convex
use skf_kinds, only: dp, set_warnings
use skf_io, only: frame, label_len
use skf_datasets, only: load_sp500_dataset, load_sp500_index
use skf_preprocessing, only: prices_to_returns
use skf_measures
use skf_prior_base, only: return_distribution, make_return_distribution
use skf_optimization_base, only: base_optimization
use skf_convex_base
use skf_mean_risk, only: mean_risk
use skf_risk_budgeting, only: risk_budgeting
use skf_maximum_diversification, only: maximum_diversification
use skf_distributionally_robust, only: distributionally_robust_cvar
use skf_benchmark_tracker, only: benchmark_tracker
use skf_uncertainty_set
use skf_test_utils, only: load_reference, ref, ref_matrix, check, check_true, finish_tests
implicit none
type(frame) :: prices, ret, iprices, iret
real(kind=dp), allocatable :: x(:, :), x5(:, :), y(:, :), minw(:), maxw(:), prev(:), tc(:), &
   fees(:), sw(:), budget(:), g(:, :), xf(:, :)
type(mean_risk) :: mr
type(risk_budgeting) :: rb
type(maximum_diversification) :: md
type(distributionally_robust_cvar) :: dro
type(benchmark_tracker) :: bt
type(return_distribution) :: rd, rdf
type(empirical_mu_uncertainty_set) :: emu
type(empirical_covariance_uncertainty_set) :: ecov
type(bootstrap_mu_uncertainty_set) :: bmu
type(bootstrap_covariance_uncertainty_set) :: bcov
type(orthogonal_mu_uncertainty_set) :: omu
type(orthogonal_covariance_uncertainty_set) :: ocov
integer, parameter :: measures_list(15) = [risk_variance, risk_semi_variance, &
   risk_standard_deviation, risk_semi_deviation, risk_mean_absolute_deviation, risk_cvar, &
   risk_evar, risk_worst_realization, risk_cdar, risk_max_drawdown, risk_average_drawdown, &
   risk_edar, risk_first_lower_partial_moment, risk_ulcer_index, risk_gini_mean_difference]
integer, parameter :: ratio_list(8) = [risk_variance, risk_standard_deviation, &
   risk_semi_deviation, risk_cvar, risk_cdar, risk_evar, risk_mean_absolute_deviation, &
   risk_ulcer_index]
integer, parameter :: sw_list(6) = [risk_cvar, risk_semi_variance, &
   risk_mean_absolute_deviation, risk_cdar, risk_evar, risk_semi_deviation]
real(kind=dp), parameter :: atol = 1.0e-5_dp
character(len=label_len), allocatable :: names(:)
integer :: i0, n, m, k
character(len=32) :: nm
logical :: verbose

verbose = command_argument_count() > 0

call set_warnings(.false.)
call load_reference('test/reference_convex.txt')
call load_sp500_dataset(prices)
i0 = findloc(prices%index >= '2020-01-01', .true., dim=1)
prices%index = prices%index(i0:)
prices%values = prices%values(i0:, :)
call prices_to_returns(prices, ret)
x = ret%values
names = ret%columns
n = size(x, 1)
m = size(x, 2)
call check('shape', [real(n, dp), real(m, dp)])
call load_sp500_index(iprices)
i0 = findloc(iprices%index >= '2020-01-01', .true., dim=1)
iprices%index = iprices%index(i0:)
iprices%values = iprices%values(i0:, :)
call prices_to_returns(iprices, iret)
y = iret%values

! ------------------------------------------------ min risk for every measure
do k = 1, size(measures_list)
   mr = mean_risk(risk_measure=measures_list(k))
   write (nm, '(a,i0)') 'minrisk_', k
   if (measures_list(k) == risk_gini_mean_difference) then
      ! the sorting network of the Gini mean difference is large: last 250 observations
      call run(trim(nm), mr, xin=x(n - 249:, :))
   else
      call run(trim(nm), mr)
   end if
end do
! ------------------------------------------------ max ratio
do k = 1, size(ratio_list)
   mr = mean_risk(objective_function=objective_maximize_ratio, risk_measure=ratio_list(k))
   write (nm, '(a,i0)') 'ratio_', k
   call run(trim(nm), mr)
end do
mr = mean_risk(objective_function=objective_maximize_ratio, &
   risk_measure=risk_gini_mean_difference)
call run('ratio_gmd', mr, xin=x(n - 249:, :))
mr = mean_risk(objective_function=objective_maximize_ratio, risk_free_rate=0.0002_dp)
call run('ratio_rf', mr)
! ------------------------------------------------ utility
mr = mean_risk(objective_function=objective_maximize_utility, risk_aversion=10.0_dp)
call run('util_var', mr)
mr = mean_risk(objective_function=objective_maximize_utility, risk_measure=risk_cvar, &
   risk_aversion=0.5_dp)
call run('util_cvar', mr)
mr = mean_risk(objective_function=objective_maximize_utility, &
   risk_measure=risk_semi_variance, risk_aversion=20.0_dp)
call run('util_semivar', mr)
! ------------------------------------------------ max return with risk limits
! a linear objective over a variance ellipsoid is flat near the optimum: weights move by
! ~1e-4 within the solver tolerances (skfolio's own weights move by 6e-5 when the Clarabel
! tolerances are tightened from 1e-9 to 1e-12), hence atol = 1e-4 for these cases
mr = mean_risk(objective_function=objective_maximize_return, max_variance=[0.0003_dp])
call run('maxret_var', mr, atol=1.0e-4_dp)
mr = mean_risk(objective_function=objective_maximize_return, max_cvar=[0.03_dp])
call run('maxret_cvar', mr)
mr = mean_risk(objective_function=objective_maximize_return, max_cdar=[0.15_dp])
call run('maxret_cdar', mr)
mr = mean_risk(objective_function=objective_maximize_return, &
   max_standard_deviation=[0.018_dp], max_worst_realization=[0.08_dp], &
   max_semi_variance=[0.0002_dp])
call run('maxret_multi', mr, atol=1.0e-4_dp)
mr = mean_risk(objective_function=objective_maximize_ratio, max_variance=[0.0003_dp])
call run('ratio_maxvar', mr)
mr = mean_risk(risk_measure=risk_cvar, min_return=[0.001_dp])
call run('minrisk_minret', mr)
mr = mean_risk(min_return=[0.0008_dp, 0.001_dp, 0.0012_dp])
call run('minret_array', mr)
! ------------------------------------------------ efficient frontiers
mr = mean_risk(efficient_frontier_size=5)
call run('ef_var', mr)
mr = mean_risk(risk_measure=risk_cvar, efficient_frontier_size=5)
call run('ef_cvar', mr)
! ------------------------------------------------ bounds, budgets, long-short
minw = ref('minw')
maxw = ref('maxw')
mr = mean_risk(min_weights=minw, max_weights=maxw)
call run('bounds', mr)
mr = mean_risk(objective_function=objective_maximize_utility, budget=0.5_dp)
call run('budget_half', mr)
mr = mean_risk(objective_function=objective_maximize_return, budget=none, min_budget=0.3_dp, &
   max_budget=0.8_dp, max_variance=[0.0002_dp])
call run('budget_range', mr, atol=1.0e-4_dp)
mr = mean_risk(objective_function=objective_maximize_utility, risk_aversion=5.0_dp, &
   min_weight=-0.2_dp, max_weight=0.5_dp, max_short=0.3_dp, max_long=1.3_dp)
call run('longshort', mr)
mr = mean_risk(objective_function=objective_maximize_ratio, min_weight=-0.3_dp, &
   max_weight=0.6_dp, max_short=0.5_dp)
call run('longshort_ratio', mr)
! ------------------------------------------------ groups and linear constraints
call linear_case(mr, objective_minimize_risk, risk_variance)
call run('linear', mr, atol=2.0e-5_dp)
call linear_case(mr, objective_maximize_ratio, risk_cvar)
call run('linear_ratio', mr, atol=2.0e-5_dp)
mr = mean_risk(objective_function=objective_maximize_utility, risk_aversion=3.0_dp)
mr%left_inequality = ref_matrix('left_ineq', m)
mr%right_inequality = ref('right_ineq')
call run('ineq_matrix', mr)
! ------------------------------------------------ costs, fees, turnover, regularization
prev = ref('prev')
tc = ref('tc')
fees = ref('fees')
mr = mean_risk(objective_function=objective_maximize_utility, risk_aversion=5.0_dp)
call set_costs(mr)
call run('costs_util', mr)
mr = mean_risk(risk_measure=risk_cvar)
call set_costs(mr)
call run('costs_cvar', mr)
mr = mean_risk(objective_function=objective_maximize_ratio)
call set_costs(mr)
call run('costs_ratio', mr)
mr = mean_risk(max_turnover=0.05_dp)
mr%previous_weights = prev
call run('turnover', mr)
mr = mean_risk(objective_function=objective_maximize_utility, l1_coef=0.0005_dp, &
   min_weight=-1.0_dp, risk_aversion=5.0_dp)
call run('l1', mr)
mr = mean_risk(objective_function=objective_maximize_return, l2_coef=0.001_dp, &
   max_cvar=[0.04_dp])
call run('l2', mr)
mr = mean_risk(objective_function=objective_maximize_ratio, l2_coef=0.0001_dp)
call run('l2_ratio', mr)
mr = mean_risk(max_weight=0.2_dp)
mr%target_weights = [(1.0_dp/m, k=1, m)]
call run('target', mr)
mr = mean_risk(risk_measure=risk_semi_deviation, min_acceptable_return=0.0005_dp)
call run('mar', mr)
mr = mean_risk(objective_function=objective_maximize_return, max_tracking_error=0.006_dp)
call run('tracking', mr, y)
! ------------------------------------------------ sample weights (fit on a distribution)
sw = ref('sw')
rd = make_return_distribution(ref('sw_mu'), ref_matrix('sw_cov', m), x, sw)
do k = 1, 6
   mr = mean_risk(risk_measure=sw_list(k))
   call mr%fit_distribution(rd)
   write (nm, '(a,i0)') 'sw_', k
   call check(trim(nm)//'_w', mr%weights, atol=atol, rtol=0.0_dp)
end do
! ------------------------------------------------ risk budgeting
call run('rb_var', rb)
budget = ref('risk_budget')
rb = risk_budgeting(risk_budget=budget)
call run('rb_var_budget', rb)
rb = risk_budgeting(risk_measure=risk_cvar)
call run('rb_cvar', rb)
rb = risk_budgeting(risk_measure=risk_cdar, risk_budget=budget, max_weight=0.1_dp)
call run('rb_cdar_budget', rb)
! ------------------------------------------------ max diversification, DRO, tracker
call run('maxdiv', md)
md = maximum_diversification(max_weight=0.1_dp)
call run('maxdiv_bounds', md)
call run('dro', dro)
dro = distributionally_robust_cvar(risk_aversion=2.0_dp, wasserstein_ball_radius=0.005_dp, &
   cvar_beta=0.9_dp)
call run('dro_2', dro)
call run('bt', bt, y)
bt = benchmark_tracker(risk_measure=risk_cvar)
call run('bt_cvar', bt, y)
! ------------------------------------------------ uncertainty sets
x5 = x(:, 1:5)
call emu%fit(x)
call check('emp_mu_radius', [emu%uncertainty_set%radius], rtol=1.0e-10_dp)
call check('emp_mu_geometry', flat(emu%uncertainty_set%geometry))
emu = empirical_mu_uncertainty_set(diagonal=.false., confidence_level=0.9_dp)
call emu%fit(x)
call check('emp_mu_nd_radius', [emu%uncertainty_set%radius], rtol=1.0e-10_dp)
call check('emp_mu_nd_geometry', flat(emu%uncertainty_set%geometry), atol=1.0e-12_dp, &
   rtol=1.0e-7_dp)
call ecov%fit(x5)
call check('emp_cov_radius', [ecov%uncertainty_set%radius], rtol=1.0e-10_dp)
call check('emp_cov_geometry', flat(ecov%uncertainty_set%geometry))
ecov = empirical_covariance_uncertainty_set(diagonal=.false.)
call ecov%fit(x5)
call check('emp_cov_nd_geometry', flat(ecov%uncertainty_set%geometry), atol=1.0e-12_dp, &
   rtol=1.0e-6_dp)
bmu = bootstrap_mu_uncertainty_set(n_bootstrap_samples=200, seed=42)
call bmu%fit(x)
call check('boot_mu_radius', [bmu%uncertainty_set%radius], rtol=1.0e-10_dp)
call check('boot_mu_geometry', flat(bmu%uncertainty_set%geometry), rtol=1.0e-8_dp)
bcov = bootstrap_covariance_uncertainty_set(n_bootstrap_samples=100, seed=7, block_size=5.0_dp)
call bcov%fit(x5)
call check('boot_cov_geometry', flat(bcov%uncertainty_set%geometry), rtol=1.0e-8_dp)
mr = mean_risk(objective_function=objective_maximize_utility, risk_aversion=5.0_dp)
allocate (mr%mu_uncertainty_set_estimator, source=empirical_mu_uncertainty_set())
call run('robust_mu', mr)
mr = mean_risk(objective_function=objective_maximize_ratio)
allocate (mr%mu_uncertainty_set_estimator, &
   source=empirical_mu_uncertainty_set(confidence_level=0.5_dp))
call run('robust_mu_ratio', mr)
mr = mean_risk()
allocate (mr%covariance_uncertainty_set_estimator, &
   source=empirical_covariance_uncertainty_set(confidence_level=0.5_dp))
call run('robust_cov', mr, xin=x5)
mr = mean_risk(objective_function=objective_maximize_utility, risk_aversion=20.0_dp)
allocate (mr%covariance_uncertainty_set_estimator, &
   source=empirical_covariance_uncertainty_set(confidence_level=0.5_dp))
call run('robust_cov_util', mr, xin=x5)
mr = mean_risk(objective_function=objective_maximize_ratio)
allocate (mr%covariance_uncertainty_set_estimator, &
   source=empirical_covariance_uncertainty_set(confidence_level=0.5_dp))
call run('robust_cov_ratio', mr, xin=x5)
mr = mean_risk(objective_function=objective_maximize_utility, risk_aversion=5.0_dp)
allocate (mr%mu_uncertainty_set_estimator, &
   source=bootstrap_mu_uncertainty_set(n_bootstrap_samples=200, seed=42))
call run('robust_boot_mu', mr)
! orthogonal sets with the factor model of skfolio (distribution and loadings from Python)
xf = ref_matrix('fm_returns', m)
rdf = make_return_distribution(ref('fm_mu'), ref_matrix('fm_cov', m), xf)
g = ref_matrix('fm_loading', size(ref('fm_loading'))/m)
ocov = orthogonal_covariance_uncertainty_set(radius=2.0_dp, loading_matrix=g, &
   cs_weights=ref('fm_csw'))
call ocov%fit(xf)
call check('orth_cov_metric', ocov%compact_set%metric_sqrt)
call check('orth_cov_rank', [real(size(ocov%compact_set%basis, 2), dp)])
omu = orthogonal_mu_uncertainty_set(loading_matrix=g, cs_weights=ref('fm_csw'))
call omu%fit(xf)
call check('orth_mu_radius', [omu%uncertainty_set%radius], rtol=1.0e-10_dp)
call check('orth_mu_ggt', flat(matmul(omu%uncertainty_set%geometry, &
   transpose(omu%uncertainty_set%geometry))), atol=1.0e-9_dp)
omu = orthogonal_mu_uncertainty_set(loading_matrix=g, cs_weights=ref('fm_csw'), &
   uncertainty_shape=shape_idio_variance, idio_variance=ref('fm_idio'))
call omu%fit(xf)
call check('orth_mu2_ggt', flat(matmul(omu%uncertainty_set%geometry, &
   transpose(omu%uncertainty_set%geometry))), atol=1.0e-12_dp)
mr = mean_risk()
allocate (mr%covariance_uncertainty_set_estimator, source=ocov)
call mr%fit_distribution(rdf)
call check('orth_cov_w', mr%weights, atol=atol, rtol=0.0_dp)
mr = mean_risk(objective_function=objective_maximize_ratio)
allocate (mr%covariance_uncertainty_set_estimator, source=ocov)
call mr%fit_distribution(rdf)
call check('orth_cov_ratio_w', mr%weights, atol=5.0e-5_dp, rtol=0.0_dp)
mr = mean_risk(objective_function=objective_maximize_utility, risk_aversion=5.0_dp)
allocate (mr%mu_uncertainty_set_estimator, source=orthogonal_mu_uncertainty_set( &
   loading_matrix=g, cs_weights=ref('fm_csw')))
call mr%fit_distribution(rdf)
call check('orth_mu_w', mr%weights, atol=atol, rtol=0.0_dp)

! ------------------------------------------------ failures
! infeasible problem (min_return above every asset's mean): error without stopping
mr = mean_risk(min_return=[1.0_dp], raise_on_failure=.false.)
call mr%fit(x, stat=k)
call check_true('infeasible_stat', k /= 0)
call check_true('infeasible_weights', .not. allocated(mr%weights))
call check_true('infeasible_error', index(mr%error, 'infeasible') > 0)
! frontier with an infeasible point: NaN row, other rows solved
mr = mean_risk(min_return=[0.001_dp, 1.0_dp], raise_on_failure=.false.)
call mr%fit(x, stat=k)
call check_true('partial_stat', k == 0)
call check_true('partial_nan', allocated(mr%weights_2d))
if (allocated(mr%weights_2d)) then
   call check_true('partial_rows', all(mr%weights_2d(2, :) /= mr%weights_2d(2, :)) .and. &
      abs(sum(mr%weights_2d(1, :)) - 1.0_dp) < 1.0e-8_dp)
end if
! mixed-integer constraints are rejected
mr = mean_risk(cardinality=5, raise_on_failure=.false.)
call mr%fit(x, stat=k)
call check_true('mip_rejected', k /= 0 .and. index(mr%error, 'mixed-integer') > 0)
! maximum ratio without a positive excess return
mr = mean_risk(objective_function=objective_maximize_ratio, risk_free_rate=1.0_dp, &
   raise_on_failure=.false.)
call mr%fit(x, stat=k)
call check_true('ratio_excess', k /= 0 .and. index(mr%error, 'positive excess') > 0)
! fallback to previous weights
mr = mean_risk(min_return=[1.0_dp], fallback_previous_weights=.true.)
mr%previous_weights = [(1.0_dp/m, k=1, m)]
call mr%fit(x, stat=k)
call check_true('fallback_previous', k == 0 .and. allocated(mr%weights))
! the fitted distribution and expected return
mr = mean_risk(objective_function=objective_maximize_return)
call mr%fit(x)
call check_true('expected_return', abs(mr%problem_expected_return(1) - &
   dot_product(mr%distribution%mu, mr%weights)) < 1.0e-12_dp)

call finish_tests('test_convex')

contains

   subroutine run(name, model, yin, xin, atol)
   character(len=*), intent(in) :: name
   class(base_optimization), intent(inout) :: model
   real(kind=dp), intent(in), optional :: yin(:, :), xin(:, :)
   real(kind=dp), intent(in), optional :: atol
   real(kind=dp) :: tol
   integer :: st
   integer(8) :: c0, c1, rate
   call system_clock(c0, rate)
   tol = 1.0e-5_dp
   if (present(atol)) tol = atol
   if (present(xin)) then
      call model%fit(xin, yin, stat=st)
   else
      call model%fit(x, yin, stat=st)
   end if
   if (st /= 0) then
      call check_true(name//' fit failed: '//model%error, .false.)
      return
   end if
   call system_clock(c1)
   if (verbose) write (*, '(a,f8.2,a)') name, real(c1 - c0)/rate, 's'
   if (verbose) flush (6)
   if (allocated(model%weights_2d)) then
      call check(name//'_w', flat(model%weights_2d), atol=tol, rtol=0.0_dp)
   else
      call check(name//'_w', model%weights, atol=tol, rtol=0.0_dp)
   end if
   end subroutine run

   !> matrix entries row by row (numpy order)
   function flat(a) result(v)
   real(kind=dp), intent(in) :: a(:, :)
   real(kind=dp), allocatable :: v(:)
   v = reshape(transpose(a), [size(a)])
   end function flat

   subroutine set_costs(model)
   type(mean_risk), intent(inout) :: model
   model%transaction_costs = tc
   model%management_fees = fees
   model%previous_weights = prev
   end subroutine set_costs

   subroutine linear_case(model, objective, measure)
   type(mean_risk), intent(out) :: model
   integer, intent(in) :: objective, measure
   integer :: j
   model = mean_risk(objective_function=objective, risk_measure=measure)
   allocate (model%groups(2, m))
   do j = 1, m
      if (j <= 3) then
         model%groups(1, j) = 'Equity'
      else if (j <= 7) then
         model%groups(1, j) = 'Fund'
      else
         model%groups(1, j) = 'Bond'
      end if
      if (j <= 2) then
         model%groups(2, j) = 'US'
      else if (j <= 10) then
         model%groups(2, j) = 'Europe'
      else
         model%groups(2, j) = 'Japan'
      end if
   end do
   model%linear_constraints = [character(len=256) :: 'Equity <= 0.5 * Bond', 'US >= 0.1', &
      'Europe >= 0.5 * Fund', 'Japan <= 0.3', trim(names(1))//' >= 0.05']
   model%feature_names_in = names
   end subroutine linear_case

end program test_convex

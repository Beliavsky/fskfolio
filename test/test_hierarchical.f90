!> Tests of skf_naive, skf_hrp, skf_herc, skf_schur, skf_nco and skf_stacking against
!> skfolio's EqualWeighted, InverseVolatility, Random, HierarchicalRiskParity,
!> HierarchicalEqualRiskContribution, SchurComplementary, NestedClustersOptimization and
!> StackingOptimization.
program test_hierarchical
use skf_kinds, only: dp
use skf_io, only: frame
use skf_datasets, only: load_sp500_dataset
use skf_preprocessing, only: prices_to_returns
use skf_measures
use skf_empirical_prior, only: empirical_prior
use skf_covariance, only: ledoit_wolf
use skf_distance, only: kendall_distance, spearman_distance
use skf_cluster, only: linkage_single, linkage_complete, linkage_average, linkage_weighted, &
   linkage_centroid, linkage_median, linkage_ward, linkage_method_name
use skf_seriation, only: hierarchical_seriation, spectral_seriation
use skf_naive, only: equal_weighted, inverse_volatility, random
use skf_hrp, only: hierarchical_risk_parity
use skf_herc, only: hierarchical_equal_risk_contribution
use skf_schur, only: schur_complementary
use skf_nco, only: nested_clusters_optimization
use skf_stacking, only: stacking_optimization
use skf_cross_validation, only: kfold_split
use skf_test_utils, only: load_reference, ref, check, check_true, finish_tests
implicit none
type(frame) :: prices, ret
real(kind=dp), allocatable :: x(:, :), w(:)
type(equal_weighted) :: ew
type(inverse_volatility) :: iv
type(random) :: rnd
type(hierarchical_risk_parity) :: hrp
type(hierarchical_equal_risk_contribution) :: herc
type(schur_complementary) :: schur
type(nested_clusters_optimization) :: nco
type(stacking_optimization) :: st
type(empirical_prior) :: prior
integer, allocatable :: first(:), last(:)
integer :: i0, n, m, k
integer, parameter :: nm = 18
integer, parameter :: rms(nm) = [risk_variance, risk_standard_deviation, risk_semi_deviation, &
   risk_mean_absolute_deviation, risk_cvar, risk_evar, risk_worst_realization, risk_cdar, &
   risk_max_drawdown, risk_average_drawdown, risk_edar, risk_ulcer_index, &
   risk_gini_mean_difference, risk_first_lower_partial_moment, extra_value_at_risk, &
   extra_drawdown_at_risk, extra_entropic_risk_measure, extra_fourth_central_moment]
character(len=8), parameter :: names(nm) = [character(len=8) :: 'variance', 'std', 'semidev', &
   'mad', 'cvar', 'evar', 'worst', 'cdar', 'mdd', 'add', 'edar', 'ulcer', 'gini', 'flpm', &
   'var', 'dar', 'erm', 'fcm']
integer, parameter :: links(7) = [linkage_single, linkage_complete, linkage_average, &
   linkage_weighted, linkage_centroid, linkage_median, linkage_ward]
real(kind=dp), parameter :: wtol = 1.0e-6_dp
integer, parameter :: herc_rms(4) = [risk_variance, risk_cvar, risk_cdar, &
   risk_mean_absolute_deviation]
character(len=8), parameter :: herc_names(4) = [character(len=8) :: 'variance', 'cvar', &
   'cdar', 'mad']
integer, parameter :: herc_links(3) = [linkage_single, linkage_average, linkage_complete]
character(len=8) :: buf
call load_reference('test/reference_hierarchical.txt')
call load_sp500_dataset(prices)
i0 = findloc(prices%index >= '2018-01-01', .true., dim=1)
prices%index = prices%index(i0:)
prices%values = prices%values(i0:, :)
call prices_to_returns(prices, ret)
x = ret%values
n = size(x, 1)
m = size(x, 2)
call check('shape', [real(n, dp), real(m, dp)])

! KFold splits (sklearn: 10 observations, 3 folds -> 4, 3, 3)
call kfold_split(10, 3, first, last)
call check('kfold', real([first, last], dp), expected=[1.0_dp, 5.0_dp, 8.0_dp, 4.0_dp, &
   7.0_dp, 10.0_dp])

! naive
call ew%fit(x)
call check('ew', ew%weights)
call iv%fit(x)
call check('iv', iv%weights)
iv = inverse_volatility()
prior = empirical_prior()
allocate (prior%covariance_estimator, source=ledoit_wolf())
allocate (iv%prior_estimator, source=prior)
call iv%fit(x)
call check('iv_lw', iv%weights)
rnd%random_state = 42
call rnd%fit(x)
w = rnd%weights
call check_true('random sums to one', abs(sum(w) - 1.0_dp) < 1.0e-12_dp)
call check_true('random positive', all(w > 0.0_dp) .and. size(w) == m)
call rnd%fit(x)
call check_true('random new draw', any(rnd%weights /= w))
rnd = random(random_state=42)
call rnd%fit(x)
call check('random reproducible', rnd%weights, expected=w)

! HRP
do k = 1, nm
   hrp = hierarchical_risk_parity()
   hrp%risk_measure = rms(k)
   call hrp%fit(x)
   call check('hrp_'//trim(names(k)), hrp%weights, rtol=wtol)
   call check_true('hrp_'//trim(names(k))//' sum', abs(sum(hrp%weights) - 1) < 1.0e-12_dp)
end do
do k = 1, size(links)
   hrp = hierarchical_risk_parity()
   hrp%risk_measure = risk_cvar
   allocate (hrp%hierarchical_clustering_estimator)
   hrp%hierarchical_clustering_estimator%linkage_method = links(k)
   call hrp%fit(x)
   call check('hrp_link_'//linkage_method_name(links(k)), hrp%weights, rtol=wtol)
end do
hrp = hierarchical_risk_parity()
hrp%min_weight = 0.02_dp
hrp%max_weight = 0.1_dp
call hrp%fit(x)
call check('hrp_bounds', hrp%weights, rtol=wtol)
hrp = hierarchical_risk_parity()
allocate (hrp%distance_estimator, source=kendall_distance(absolute=.true.))
call hrp%fit(x)
call check('hrp_kendall', hrp%weights, rtol=wtol)
hrp = hierarchical_risk_parity()
allocate (hrp%seriation_estimator, source=spectral_seriation())
call hrp%fit(x)
call check('hrp_spectral', hrp%weights, rtol=wtol)
hrp = hierarchical_risk_parity()
allocate (hrp%seriation_estimator, source=hierarchical_seriation(optimal_ordering=.false.))
call hrp%fit(x)
call check('hrp_noopt', hrp%weights, rtol=wtol)
hrp = hierarchical_risk_parity()
allocate (hrp%distance_estimator, source=spearman_distance())
hrp%distance_from_prior = .false.
allocate (hrp%prior_estimator, source=prior)
call hrp%fit(x)
call check('hrp_xprior', hrp%weights, rtol=wtol)
hrp = hierarchical_risk_parity()
hrp%risk_measure = risk_cvar
allocate (hrp%previous_weights(m), hrp%transaction_costs(m), hrp%management_fees(m))
hrp%previous_weights = 1.0_dp/m
hrp%transaction_costs = [(0.001_dp + (k - 1)*(0.002_dp/(m - 1)), k=1, m)]
hrp%management_fees = 0.0001_dp
call hrp%fit(x)
call check('hrp_costs', hrp%weights, rtol=wtol)

! HERC
do k = 1, 4
   herc = hierarchical_equal_risk_contribution()
   herc%risk_measure = herc_rms(k)
   call herc%fit(x)
   buf = herc_names(k)
   call check('herc_'//trim(buf), herc%weights, rtol=wtol)
end do
call check('herc_nclusters', [real(herc%hierarchical_clustering_estimator%n_clusters, dp)])
do k = 1, 3
   herc = hierarchical_equal_risk_contribution()
   allocate (herc%hierarchical_clustering_estimator)
   herc%hierarchical_clustering_estimator%linkage_method = herc_links(k)
   call herc%fit(x)
   call check('herc_link_'//linkage_method_name( &
      herc%hierarchical_clustering_estimator%linkage_method), herc%weights, rtol=wtol)
end do
herc = hierarchical_equal_risk_contribution()
allocate (herc%hierarchical_clustering_estimator)
herc%hierarchical_clustering_estimator%max_clusters = 4
call herc%fit(x)
call check('herc_max4', herc%weights, rtol=wtol)
herc = hierarchical_equal_risk_contribution()
herc%max_weight = 0.08_dp
call herc%fit(x)
call check('herc_bounds', herc%weights, atol=1.0e-5_dp, rtol=0.0_dp)

! Schur
call check_schur(0.0_dp, '0.0')
call check_schur(0.25_dp, '0.25')
call check_schur(0.5_dp, '0.5')
call check_schur(1.0_dp, '1.0')
schur = schur_complementary(gamma=0.1_dp, keep_monotonic=.false.)
call schur%fit(x)
call check('schur_nm_0.1', schur%weights, rtol=wtol)
schur = schur_complementary(gamma=0.3_dp, keep_monotonic=.false.)
call schur%fit(x)
call check('schur_nm_0.3', schur%weights, rtol=wtol)
schur = schur_complementary()
schur%min_weight = 0.01_dp
schur%max_weight = 0.15_dp
call schur%fit(x)
call check('schur_bounds', schur%weights, rtol=wtol)

! NCO
nco = nested_clusters_optimization()
allocate (nco%inner_estimator, source=hierarchical_risk_parity())
allocate (nco%outer_estimator, source=inverse_volatility())
call nco%fit(x)
call check('nco_hrp_iv', nco%weights, rtol=wtol)
nco = nested_clusters_optimization(cv_ignore=.true.)
allocate (nco%inner_estimator, source=inverse_volatility())
allocate (nco%outer_estimator, source=hierarchical_risk_parity())
call nco%fit(x)
call check('nco_iv_hrp_ignore', nco%weights, rtol=wtol)
nco = nested_clusters_optimization(cv_folds=3)
allocate (nco%inner_estimator, source=equal_weighted())
allocate (nco%outer_estimator, source=inverse_volatility())
allocate (nco%clustering_estimator)
nco%clustering_estimator%max_clusters = 4
call nco%fit(x)
call check('nco_ew_iv_cv3', nco%weights, rtol=wtol)

! stacking
call set_stack(st)
allocate (st%final_estimator, source=inverse_volatility())
call st%fit(x)
call check('stack_iv', st%weights, rtol=wtol)
call set_stack(st)
st%cv_ignore = .true.
allocate (st%final_estimator, source=hierarchical_risk_parity())
call st%fit(x)
call check('stack_hrp_ignore', st%weights, rtol=wtol)
! defaults (MeanRisk)
nco = nested_clusters_optimization()
call nco%fit(x)
call check('nco_default', nco%weights, atol=2.0e-5_dp, rtol=0.0_dp)
call set_stack(st)
call st%fit(x)
call check('stack_default', st%weights, atol=2.0e-5_dp, rtol=0.0_dp)
call finish_tests('test_hierarchical')
contains
subroutine check_schur(g, label)
real(kind=dp), intent(in) :: g
character(len=*), intent(in) :: label
type(schur_complementary) :: s
s%gamma = g
call s%fit(x)
call check('schur_'//label, s%weights, rtol=wtol)
call check('schur_'//label//'_eff', [s%effective_gamma], rtol=1.0e-9_dp)
end subroutine check_schur
subroutine set_stack(s)
type(stacking_optimization), intent(out) :: s
allocate (s%estimators(3))
s%estimators(1)%name = 'iv'
allocate (s%estimators(1)%estimator, source=inverse_volatility())
s%estimators(2)%name = 'hrp'
allocate (s%estimators(2)%estimator, source=hierarchical_risk_parity())
s%estimators(3)%name = 'herc'
allocate (s%estimators(3)%estimator, source=hierarchical_equal_risk_contribution())
end subroutine set_stack
end program test_hierarchical

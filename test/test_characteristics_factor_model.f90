!> Tests of CharacteristicsFactorModel and of the FactorModel diagnostics against skfolio
!> (tools/ref_cfm.py), on synthetic characteristics, plus property tests of SyntheticData.
program test_characteristics_factor_model
use skf_kinds, only: dp, nan, is_finite
use skf_characteristics_factor_model, only: characteristics_factor_model, one_hot_exposures
use skf_factor_model, only: factor_model, name_len
use skf_covariance_sqrt, only: covariance_sqrt
use skf_attribution, only: attribution
use skf_stats, only: correlation_pearson, cs_weighting_identity
use skf_synthetic_data, only: synthetic_data
use skf_test_utils, only: load_reference, ref, check, check_true, finish_tests
implicit none
integer, parameter :: nt = 160, na = 40
real(kind=dp), allocatable :: returns(:, :), mcap(:, :), chars(:, :, :)
logical, allocatable :: est(:, :)
type(characteristics_factor_model) :: m
call load_reference('test/reference_cfm.txt')
call build_inputs()
m = make_model()
call m%fit(returns)
call check_model('m1', m)
call check_diagnostics('m1', m%factor_model)
m = make_model()
m%constrained_families = [character(len=name_len) :: 'industry']
m%neutralize_keys = [character(len=name_len) :: 's2']
allocate (m%neutralize_targets(1, 1))
m%neutralize_targets(1, 1) = 's1'
m%inv_idio_variance_weight_shrinkage = 0.5_dp
m%benchmark_mcap_power = 0.5_dp
m%regression_mcap_power = 1.0_dp
m%idio_corr_threshold = 0.2_dp
m%max_history = 100
m%exposure_lag = 2
call m%fit(returns)
call check_model('m2', m)
call check('m2_ratios', flat(m%factor_model%family_constraint_basis%constraint_ratios))
call check_diagnostics('m2', m%factor_model)
call test_synthetic_data()
call finish_tests('test_characteristics_factor_model')

contains

function flat(a) result(v)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), allocatable :: v(:)
v = reshape(transpose(a), [size(a)])
end function flat

function flat3(a) result(v)
real(kind=dp), intent(in) :: a(:, :, :)
real(kind=dp), allocatable :: v(:)
v = reshape(reshape(a, [size(a, 3), size(a, 2), size(a, 1)], order=[3, 2, 1]), [size(a)])
end function flat3

function ref2(name, d1, d2) result(a)
character(len=*), intent(in) :: name
integer, intent(in) :: d1, d2
real(kind=dp), allocatable :: a(:, :)
a = reshape(ref(name), [d1, d2], order=[2, 1])
end function ref2

subroutine build_inputs()
real(kind=dp), allocatable :: ind(:, :), m1(:)
integer :: i
returns = ref2('in_returns', nt, na)
m1 = ref('in_mcap')
mcap = ref2('in_mcap', nt, na)
ind = ref2('in_industry', nt, na)
allocate (chars(nt, na, 7))
chars(:, :, 1) = 1.0_dp
chars(:, :, 2) = ref2('in_s1', nt, na)
chars(:, :, 3) = ref2('in_s2', nt, na)
chars(:, :, 4:7) = one_hot_exposures(nint(ind) + 1, 4)
allocate (est(nt, na))
est = .true.
est(:, 1) = .false.
i = 0
end subroutine build_inputs

function make_model() result(md)
type(characteristics_factor_model) :: md
integer :: i
md%characteristics = chars
md%market_cap = mcap
md%estimation_mask = est
md%factor_names = [character(len=name_len) :: 'global', 's1', 's2', 'ind0', 'ind1', 'ind2', &
   'ind3']
md%factor_families = [character(len=name_len) :: 'market', 'style', 'style', 'industry', &
   'industry', 'industry', 'industry']
allocate (md%asset_names(na))
do i = 1, na
   write (md%asset_names(i), '(a,i0)') 'a', i - 1
end do
end function make_model

subroutine check_model(name, md)
character(len=*), intent(in) :: name
type(characteristics_factor_model), intent(in) :: md
real(kind=dp), parameter :: rt = 1.0e-7_dp
integer :: nr
associate (rd => md%return_distribution, fm => md%factor_model)
   call check(name//'_mu', rd%mu, atol=1.0e-12_dp, rtol=rt)
   call check(name//'_cov', flat(rd%covariance), atol=1.0e-14_dp, rtol=rt)
   nr = size(rd%returns, 1)
   call check(name//'_nret', [real(nr, dp)])
   call check(name//'_ret', flat(rd%returns(nr - 4:, :)), atol=1.0e-12_dp, rtol=rt)
   call check(name//'_fr', flat(fm%factor_returns), atol=1.0e-12_dp, rtol=rt)
   call check(name//'_fmu', fm%factor_mu, atol=1.0e-12_dp, rtol=rt)
   call check(name//'_fcov', flat(fm%factor_covariance), atol=1.0e-14_dp, rtol=rt)
   call check(name//'_idio', flat(fm%idio_returns), atol=1.0e-12_dp, rtol=rt)
   call check(name//'_iv', flat(fm%idio_variances), atol=1.0e-14_dp, rtol=rt)
   if (allocated(fm%idio_covariance_diag)) then
      call check(name//'_idiocov', fm%idio_covariance_diag, atol=1.0e-14_dp, rtol=rt)
   else
      call check(name//'_idiocov', flat(fm%idio_covariance_full), atol=1.0e-14_dp, rtol=rt)
   end if
   call check(name//'_rw', flat(fm%regression_weights), atol=1.0e-12_dp, rtol=rt)
   call check(name//'_bw', flat(fm%benchmark_weights), atol=1.0e-12_dp, rtol=rt)
   call check(name//'_lm', flat(fm%loading_matrix), atol=1.0e-12_dp, rtol=rt)
   call check(name//'_nobs', [real(size(fm%observations), dp)])
   if (allocated(rd%sample_weight)) call check(name//'_sw', rd%sample_weight, rtol=rt)
end associate
end subroutine check_model

subroutine check_diagnostics(name, fm)
character(len=*), intent(in) :: name
type(factor_model), intent(in) :: fm
real(kind=dp), allocatable :: s(:, :), w(:)
real(kind=dp), parameter :: rt = 1.0e-6_dp
type(covariance_sqrt) :: cs
type(factor_model) :: sub
type(attribution) :: att
logical, allocatable :: mask(:)
integer :: i
call check(name//'_scores', flat(fm%cs_regression_scores()), atol=1.0e-9_dp, rtol=rt)
call check(name//'_tstats', flat(fm%cs_regression_t_stats()), atol=1.0e-9_dp, rtol=rt)
call check(name//'_vif', flat(fm%exposure_vif()), atol=1.0e-9_dp, rtol=rt)
! condition numbers of (numerically) singular Gram matrices are not comparable: cap at 1e12
call check(name//'_cond', min(fm%exposure_condition_number(), 1.0e12_dp), rtol=rt, &
   expected=min(ref(name//'_cond'), 1.0e12_dp))
call check(name//'_exceed', fm%cs_regression_t_stat_exceedance_rate(), rtol=rt)
call check(name//'_expcorr', flat(fm%exposure_correlation()), atol=1.0e-9_dp, rtol=rt)
call check(name//'_expcorr_id', flat(fm%exposure_correlation( &
   cs_weighting=cs_weighting_identity)), atol=1.0e-9_dp, rtol=rt)
call check(name//'_ic_sp', flat(fm%exposure_ic_summary()), atol=1.0e-9_dp, rtol=rt)
call check(name//'_ic_pe', flat(fm%exposure_ic_summary(correlation_method=correlation_pearson,&
   horizon=3)), atol=1.0e-9_dp, rtol=rt)
call check(name//'_idio_ic', fm%idio_vol_ic(), atol=1.0e-9_dp, rtol=rt)
call check(name//'_idio_dep', fm%idio_vol_residual_dependence(), atol=1.0e-9_dp, rtol=rt)
call check(name//'_idio_cal', fm%idio_calibration_summary(), atol=1.0e-9_dp, rtol=rt)
call check(name//'_tail', fm%idio_tail_rate(2.0_dp), rtol=rt)
call fm%summary(s)
call check(name//'_summary', flat(s), atol=1.0e-9_dp, rtol=rt)
call check(name//'_eff_lm', flat(fm%effective_loading_matrix()), atol=1.0e-12_dp, rtol=rt)
cs = fm%covariance_sqrt_struct()
call check(name//'_sqrt_sys', flat(cs%components(1)%a), atol=1.0e-8_dp, rtol=rt)
allocate (mask(na))
mask = [(mod(i - 1, 3) == 0, i=1, na)]
sub = fm%select_assets_model(mask=mask)
call check(name//'_sub_lm', flat(sub%loading_matrix), atol=1.0e-12_dp, rtol=rt)
sub = fm%select_observations(mask=[(i > 10, i=1, size(fm%observations))])
call check(name//'_so_fr', flat(sub%factor_returns), atol=1.0e-12_dp, rtol=rt)
allocate (w(na))
w = 1.0_dp/na
call fm%predicted_attribution(att, w)
call check(name//'_att_vol', [att%total%vol, att%systematic%vol, att%idio%vol], rtol=rt)
call fm%realized_attribution(att, sum(merge(fm%idio_returns, 0.0_dp, &
   is_finite(fm%idio_returns)), dim=2)/na, weights=w, compute_uncertainty=.false.)
call check(name//'_ratt_vol', [att%total%vol, att%systematic%vol], rtol=rt)
end subroutine check_diagnostics

!> SyntheticData: properties of the synthetic scenarios (random streams differ from numpy's)
subroutine test_synthetic_data()
type(synthetic_data) :: sd
real(kind=dp), allocatable :: x(:, :), mu(:), sx(:)
integer :: j
x = returns(10:, 2:6)
where (.not. is_finite(x)) x = 0.0_dp
sd%n_samples = 2000
sd%distribution_estimator%random_state = 42
sd%distribution_estimator%max_depth = 3
call sd%fit(x)
associate (rd => sd%return_distribution)
   call check_true('sd_shape', size(rd%returns, 1) == 2000 .and. size(rd%returns, 2) == 5)
   mu = sum(x, dim=1)/size(x, 1)
   allocate (sx(5))
   do j = 1, 5
      sx(j) = sqrt(sum((x(:, j) - mu(j))**2)/(size(x, 1) - 1))
   end do
   call check_true('sd_mu', all(abs(rd%mu - mu) < 0.25_dp*sx))
   call check_true('sd_vol', all(abs(sqrt([(rd%covariance(j, j), j=1, 5)])/sx - 1.0_dp) < &
      0.25_dp))
   call check_true('sd_finite', all(is_finite(rd%returns)))
end associate
end subroutine test_synthetic_data

end program test_characteristics_factor_model

!> Tests of the moment estimators (expected returns, covariance, variance) against skfolio.
program test_moments
use skf_kinds, only: dp, nan, set_warnings
use skf_io, only: frame
use skf_datasets, only: load_sp500_dataset
use skf_preprocessing, only: prices_to_returns
use skf_moments_base, only: base_covariance_estimator, base_mu_estimator, &
   base_variance_estimator
use skf_covariance
use skf_covariance_glasso, only: graphical_lasso_cv
use skf_covariance_ew, only: ew_covariance
use skf_covariance_regime
use skf_expected_returns
use skf_variance
use skf_test_utils, only: load_reference, ref, ref_matrix, check, check_true, finish_tests
implicit none
type(frame) :: prices, ret
real(kind=dp), allocatable :: x(:, :), x15(:, :), x60(:, :), xn(:, :), sw(:), iv(:, :), &
   target(:, :)
logical, allocatable :: active(:, :), estim(:, :)
type(empirical_covariance) :: emp
type(gerber_covariance) :: gerber
type(denoise_covariance) :: denoise
type(detone_covariance) :: detone
type(ledoit_wolf) :: lw
type(oas) :: oa
type(shrunk_covariance) :: shrunk
type(graphical_lasso_cv) :: glasso
type(geodesic_shrinkage_covariance) :: geo
type(implied_covariance) :: implied
type(ew_covariance) :: ewc
type(regime_adjusted_ew_covariance) :: reg
type(empirical_mu) :: emu
type(ew_mu) :: ewm
type(shrunk_mu) :: smu
type(equilibrium_mu) :: eqmu
type(empirical_variance) :: evar
type(ew_variance) :: ewv
type(regime_adjusted_ew_variance) :: rvar
character(len=40) :: name
integer :: n, p, i, m, vw
real(kind=dp), parameter :: tight = 1.0e-9_dp

call set_warnings(.false.)
call load_reference('test/reference_moments.txt')
call load_sp500_dataset(prices)
call prices_to_returns(prices, ret)
n = size(ret%values, 1)
x = ret%values(n - 749:, :)
n = size(x, 1)
p = size(x, 2)
x15 = x(n - 14:, :)
x60 = x(n - 59:, :)
xn = x
allocate (active(n, p), estim(n, p))
active = .true.
xn(1:50, 3) = nan()
active(1:50, 3) = .false.
xn(601:, 8) = nan()
active(601:, 8) = .false.
xn(101:103, 6) = nan()
xn(201, 12) = nan()
xn(301, 12) = nan()
estim = .true.
estim(:, 1) = .false.

! ---------------- covariance ----------------
call cov_case('emp_cov', emp, x)
call check('emp_cov_location', emp%location)
emp = empirical_covariance(window_size=250, ddof=0)
call cov_case('emp_cov_w250_ddof0', emp, x)
emp = empirical_covariance(assume_centered=.true.)
call cov_case('emp_cov_centered', emp, x)
sw = [(0.99_dp**(n - i), i=1, n)]
emp = empirical_covariance()
call emp%fit(x, sample_weight=sw)
call check('emp_cov_sw', flat(emp%covariance), rtol=tight)
call check('emp_cov_sw_location', emp%location, rtol=tight)
emp = empirical_covariance()
call cov_case('emp_cov_x15', emp, x15, atol=1.0e-12_dp)
emp = empirical_covariance(higham=.true.)
call cov_case('emp_cov_x15_higham', emp, x15, atol=1.0e-12_dp)
emp = empirical_covariance(nearest=.false.)
call cov_case('emp_cov_x15_raw', emp, x15)

call cov_case('gerber', gerber, x)
gerber = gerber_covariance(psd_variant=.false.)
call cov_case('gerber_nonpsd', gerber, x)
gerber = gerber_covariance(threshold=0.3_dp, window_size=500)
call cov_case('gerber_t03_w500', gerber, x)

call cov_case('denoise', denoise, x)
denoise = denoise_covariance()
call cov_case('denoise_x60', denoise, x60)
denoise = denoise_covariance()
allocate (ledoit_wolf :: denoise%covariance_estimator)
call cov_case('denoise_lw', denoise, x)
call cov_case('detone', detone, x)
detone = detone_covariance(n_markets=2)
call cov_case('detone_2', detone, x)

call cov_case('lw', lw, x)
call check('lw_shrinkage', [lw%shrinkage], rtol=tight)
lw = ledoit_wolf(assume_centered=.true.)
call cov_case('lw_centered', lw, x)
call check('lw_centered_shrinkage', [lw%shrinkage], rtol=tight)
lw = ledoit_wolf()
call cov_case('lw_x15', lw, x15)
call cov_case('oas', oa, x)
call check('oas_shrinkage', [oa%shrinkage], rtol=tight)
oa = oas()
call cov_case('oas_x15', oa, x15)
call cov_case('shrunk', shrunk, x)
shrunk = shrunk_covariance(shrinkage=0.5_dp, assume_centered=.true.)
call cov_case('shrunk_05_centered', shrunk, x)

call cov_case('glasso', glasso, x(:, 1:10), rtol=1.0e-6_dp)
call check('glasso_alpha', [glasso%alpha], rtol=1.0e-8_dp)
call check('glasso_precision', flat(glasso%precision), rtol=1.0e-6_dp, atol=1.0e-3_dp)
call check('glasso_cv_alphas', glasso%cv_alphas, rtol=1.0e-8_dp)
call check('glasso_cv_mean', glasso%cv_mean_test_score, rtol=1.0e-7_dp)
glasso = graphical_lasso_cv(alphas=[1.0e-5_dp, 1.0e-6_dp, 1.0e-7_dp], cv=3)
call cov_case('glasso_grid', glasso, x(1:300, 1:8), rtol=1.0e-6_dp)
call check('glasso_grid_alpha', [glasso%alpha])

call cov_case('geodesic', geo, x)
geo = geodesic_shrinkage_covariance(shrinkage=0.3_dp, target=geodesic_diagonal)
call cov_case('geodesic_diag_03', geo, x)
shrunk = shrunk_covariance(shrinkage=0.5_dp)
call shrunk%fit(x)
geo = geodesic_shrinkage_covariance(shrinkage=0.6_dp, target_matrix=shrunk%covariance)
call cov_case('geodesic_matrix', geo, x)
geo = geodesic_shrinkage_covariance()
allocate (ledoit_wolf :: geo%covariance_estimator)
call cov_case('geodesic_lw_x15', geo, x15)

iv = ref_matrix('implied_vol', p)
call implied%fit(x, implied_vol=iv)
call check('implied', flat(implied%covariance), rtol=tight)
call check('implied_coefs', flat(implied%coefs), rtol=1.0e-8_dp)
call check('implied_intercepts', implied%intercepts, rtol=1.0e-8_dp)
call check('implied_r2', implied%r2_scores, rtol=1.0e-8_dp)
call check('implied_pred', implied%pred_realised_vols, rtol=1.0e-8_dp)
implied = implied_covariance(window_size=10)
allocate (ledoit_wolf :: implied%prior_covariance_estimator)
call implied%fit(x, implied_vol=iv)
call check('implied_w10_lw', flat(implied%covariance), rtol=1.0e-8_dp)
implied = implied_covariance(volatility_risk_premium_adj=[1.2_dp])
call implied%fit(x, implied_vol=iv)
call check('implied_vrp', flat(implied%covariance), rtol=tight)
implied = implied_covariance(volatility_risk_premium_adj=[(1.0_dp + (i - 1)/19.0_dp, i=1, p)], &
   annualization_factor=1.0_dp)
call implied%fit(x, implied_vol=iv/sqrt(252.0_dp))
call check('implied_vrp_assets', flat(implied%covariance), rtol=tight)

call cov_case('ew_cov', ewc, x)
ewc = ew_covariance(half_life=20.0_dp, min_observations=5)
call cov_case('ew_cov_hl20_min5', ewc, x)
ewc = ew_covariance(assume_centered=.false.)
call cov_case('ew_cov_noncentered', ewc, x)
call check('ew_cov_noncentered_location', ewc%location, rtol=tight)
ewc = ew_covariance(window_size=300)
call cov_case('ew_cov_w300', ewc, x)
ewc = ew_covariance()
call ewc%fit(xn, active_mask=active)
call check('ew_cov_nan_mask', flat(ewc%covariance), rtol=tight)
ewc = ew_covariance()
call cov_case('ew_cov_nan', ewc, xn)
ewc = ew_covariance(assume_centered=.false.)
call ewc%fit(xn, active_mask=active)
call check('ew_cov_nan_mask_nc', flat(ewc%covariance), rtol=tight)
ewc = ew_covariance()
call ewc%partial_fit(xn(1:400, :), active_mask=active(1:400, :))
call ewc%partial_fit(xn(401:, :), active_mask=active(401:, :))
call check('ew_cov_partial', flat(ewc%covariance), rtol=tight)

call regime_case('regime_default', reg, x)
reg = regime_adjusted_ew_covariance(regime_target=regime_target_mahalanobis, &
   regime_method=regime_method_log)
call regime_case('regime_maha_log', reg, x)
reg = regime_adjusted_ew_covariance(regime_target=regime_target_diagonal, &
   regime_method=regime_method_rms, has_regime_multiplier_clip=.false.)
call regime_case('regime_diag_rms', reg, x)
reg = regime_adjusted_ew_covariance(regime_half_life=10.0_dp)
allocate (reg%regime_portfolio_weights(2, p))
reg%regime_portfolio_weights(1, :) = 1.0_dp
reg%regime_portfolio_weights(2, :) = [(1.0_dp + (i - 1)/19.0_dp, i=1, p)]
call regime_case('regime_ptf_weights', reg, x)
reg = regime_adjusted_ew_covariance(corr_half_life=80.0_dp, half_life=30.0_dp)
call regime_case('regime_corr_hl', reg, x)
reg = regime_adjusted_ew_covariance(hac_lags=3, regime_min_observations=5)
call regime_case('regime_hac', reg, x)
reg = regime_adjusted_ew_covariance(assume_centered=.false.)
call regime_case('regime_noncentered', reg, x)
reg = regime_adjusted_ew_covariance()
call regime_case('regime_nan', reg, xn, active)
reg = regime_adjusted_ew_covariance(corr_half_life=60.0_dp, &
   regime_target=regime_target_mahalanobis)
call regime_case('regime_nan_corr_hl', reg, xn, active, estim)
reg = regime_adjusted_ew_covariance(hac_lags=2, assume_centered=.false.)
call regime_case('regime_nan_hac', reg, xn, active)

emp = empirical_covariance()
call emp%fit(x(1:500, :))
call check('score', [emp%score(x(501:, :))], rtol=tight)
call check('mahalanobis', emp%mahalanobis(x(501:510, :)), rtol=tight)
call check('score_nan', [emp%score(xn(96:110, :))], rtol=tight)
call check('mahalanobis_nan', emp%mahalanobis(xn(96:110, :)), rtol=tight)
ewc = ew_covariance()
call ewc%fit(xn, active_mask=active)
call check('score_ew_nan', [ewc%score(xn(591:620, :))], rtol=tight)

! ---------------- expected returns ----------------
call mu_case('emp_mu', emu, x)
emu = empirical_mu(window_size=100)
call mu_case('emp_mu_w100', emu, x)
call mu_case('ew_mu', ewm, x)
ewm = ew_mu(half_life=20.0_dp, window_size=300)
call mu_case('ew_mu_hl20_w300', ewm, x)
ewm = ew_mu()
call ewm%fit(xn, active_mask=active)
call check('ew_mu_nan_mask', ewm%mu, rtol=tight)
ewm = ew_mu(min_observations=1)
call mu_case('ew_mu_nan', ewm, xn)
ewm = ew_mu()
call ewm%partial_fit(xn(1:400, :), active_mask=active(1:400, :))
call ewm%partial_fit(xn(401:, :), active_mask=active(401:, :))
call check('ew_mu_partial', ewm%mu, rtol=tight)
do m = 1, 3
   do vw = 0, 1
      smu = shrunk_mu(method=m, vol_weighted_target=vw == 1)
      select case (m)
      case (shrunk_mu_james_stein)
         name = 'shrunk_mu_james_stein_'
      case (shrunk_mu_bayes_stein)
         name = 'shrunk_mu_bayes_stein_'
      case default
         name = 'shrunk_mu_bodnar_okhrin_'
      end select
      write (name(len_trim(name) + 1:), '(i0)') vw
      call mu_case(trim(name), smu, x, rtol=1.0e-7_dp)
      call check(trim(name)//'_ab', [smu%alpha, smu%beta], rtol=1.0e-7_dp)
   end do
end do
call mu_case('eq_mu', eqmu, x)
eqmu = equilibrium_mu(risk_aversion=2.0_dp, weights=[(0.1_dp*(i - 1)/19.0_dp, i=1, p)])
allocate (ledoit_wolf :: eqmu%covariance_estimator)
call mu_case('eq_mu_w_lw', eqmu, x)

! ---------------- variance ----------------
call var_case('emp_var', evar, x)
evar = empirical_variance(ddof=0, window_size=200)
call var_case('emp_var_ddof0_w200', evar, x)
evar = empirical_variance(assume_centered=.true.)
call var_case('emp_var_centered', evar, x)
call var_case('ew_var', ewv, x)
ewv = ew_variance()
call var_case('ew_var_nan_mask', ewv, xn, active)
ewv = ew_variance(assume_centered=.false., half_life=15.0_dp)
call var_case('ew_var_nc', ewv, xn, active)
call check('ew_var_nc_location', ewv%location, rtol=tight)
call rvar_case('rvar_default', rvar, x)
rvar = regime_adjusted_ew_variance(regime_method=regime_method_log)
call rvar_case('rvar_log', rvar, x)
rvar = regime_adjusted_ew_variance(regime_method=regime_method_rms, &
   has_regime_multiplier_clip=.false.)
call rvar_case('rvar_rms_noclip', rvar, x)
rvar = regime_adjusted_ew_variance(hac_lags=3, regime_half_life=10.0_dp)
call rvar_case('rvar_hac', rvar, x)
rvar = regime_adjusted_ew_variance(assume_centered=.false.)
call rvar_case('rvar_nan', rvar, xn, active)
rvar = regime_adjusted_ew_variance(hac_lags=2)
call rvar_case('rvar_nan_est', rvar, xn, active, estim)

call finish_tests('test_moments')

contains

function flat(a) result(v)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), allocatable :: v(:)
v = reshape(transpose(a), [size(a)])
end function flat

subroutine cov_case(label, est, data, rtol, atol)
character(len=*), intent(in) :: label
class(base_covariance_estimator), intent(inout) :: est
real(kind=dp), intent(in) :: data(:, :)
real(kind=dp), intent(in), optional :: rtol, atol
real(kind=dp) :: rt
rt = tight
if (present(rtol)) rt = rtol
call est%fit(data)
call check(label, flat(est%covariance), rtol=rt, atol=atol)
end subroutine cov_case

subroutine regime_case(label, est, data, amask, emask)
character(len=*), intent(in) :: label
type(regime_adjusted_ew_covariance), intent(inout) :: est
real(kind=dp), intent(in) :: data(:, :)
logical, intent(in), optional :: amask(:, :), emask(:, :)
call est%fit(data, active_mask=amask, estimation_mask=emask)
call check(label, flat(est%covariance), rtol=1.0e-8_dp)
call check(label//'_multiplier', [est%regime_multiplier], rtol=1.0e-8_dp)
end subroutine regime_case

subroutine mu_case(label, est, data, rtol)
character(len=*), intent(in) :: label
class(base_mu_estimator), intent(inout) :: est
real(kind=dp), intent(in) :: data(:, :)
real(kind=dp), intent(in), optional :: rtol
real(kind=dp) :: rt
rt = tight
if (present(rtol)) rt = rtol
call est%fit(data)
call check(label, est%mu, rtol=rt)
end subroutine mu_case

subroutine var_case(label, est, data, amask)
character(len=*), intent(in) :: label
class(base_variance_estimator), intent(inout) :: est
real(kind=dp), intent(in) :: data(:, :)
logical, intent(in), optional :: amask(:, :)
call est%fit(data, active_mask=amask)
call check(label, est%variance, rtol=tight)
end subroutine var_case

subroutine rvar_case(label, est, data, amask, emask)
character(len=*), intent(in) :: label
type(regime_adjusted_ew_variance), intent(inout) :: est
real(kind=dp), intent(in) :: data(:, :)
logical, intent(in), optional :: amask(:, :), emask(:, :)
call est%fit(data, active_mask=amask, estimation_mask=emask)
call check(label, est%variance, rtol=1.0e-8_dp)
call check(label//'_multiplier', [est%regime_multiplier], rtol=1.0e-8_dp)
end subroutine rvar_case

end program test_moments

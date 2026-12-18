!> Tests of skf_metrics against skfolio.metrics.
program test_metrics
use skf_kinds, only: dp, nan
use skf_metrics
use skf_test_utils, only: load_reference, ref, ref_matrix, check, finish_tests
implicit none
real(kind=dp), allocatable :: cov(:, :), x(:, :), w(:, :)
integer :: i_
call load_reference('test/reference_metrics.txt')
cov = ref_matrix('cov', 20)
x = ref_matrix('test', 20)
where (x == -999.0_dp) x = nan()
w = ref_matrix('W', 20)
call check('maha', [mahalanobis_calibration_ratio(cov, x)], rtol=1.0e-7_dp)
call check('diag', [diagonal_calibration_ratio(cov, x)])
call check('pvar', [portfolio_variance_calibration_ratio(cov, x)])
call check('pvar_w', [portfolio_variance_calibration_ratio(cov, x, w)])
call check('qlike_w', [portfolio_variance_qlike_loss(cov, x, w)])
call check('exceed', [exceedance_rate([1.0_dp, 5.0_dp, 30.0_dp, 40.0_dp, nan(), 12.0_dp], 10, &
   0.95_dp)])
call check('chi2', [chi2_ppf(0.95_dp, 10.0_dp), chi2_ppf(0.01_dp, 3.0_dp), &
   chi2_ppf(0.999_dp, 40.0_dp)], rtol=1.0e-10_dp)
call check('qlike', [qlike_loss(x(:, 1), [(4.0e-4_dp, i_=1, 30)])])
call finish_tests('test_metrics')
contains
end program test_metrics

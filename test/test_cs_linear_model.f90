!> Tests of skf_cs_linear_model against skfolio.linear_model.
program test_cs_linear_model
use skf_kinds, only: dp, nan
use skf_cs_linear_model
use skf_test_utils, only: load_reference, ref, ref_matrix, check, finish_tests
implicit none
integer, parameter :: t_ = 4, n_ = 30, k_ = 3
real(kind=dp), allocatable :: x(:, :, :), y(:, :), w(:, :), v(:)
type(cs_linear_regression) :: lr
type(cs_linear_regressor_wrapper) :: wrap
integer :: t, i
call load_reference('test/reference_cs_linear_model.txt')
v = ref('X')
allocate (x(t_, n_, k_))
do t = 1, t_
   do i = 1, n_
      x(t, i, :) = v(((t - 1)*n_ + (i - 1))*k_ + 1:((t - 1)*n_ + i)*k_)
   end do
end do
where (x == -999.0_dp) x = nan()
y = ref_matrix('y', n_)
w = ref_matrix('W', n_)
call lr%fit(x, y, w)
call check('lr_coef', reshape(transpose(lr%coef), [t_*k_]))
call check('lr_intercept', lr%intercept)
call check('lr_score', [lr%score(x, y, w)])
lr = cs_linear_regression(fit_intercept=.true.)
call lr%fit(x, y, w)
call check('lri_coef', reshape(transpose(lr%coef), [t_*k_]))
call check('lri_intercept', lr%intercept)
call check('lri_nvalid', real(lr%n_valid_assets, dp))
allocate (wrap%regressor, source=ridge_regressor(alpha=2.0_dp))
call wrap%fit(x, y, w)
call check('ridge_coef', reshape(transpose(wrap%coef), [t_*k_]))
call check('ridge_intercept', wrap%intercept)
call finish_tests('test_cs_linear_model')
end program test_cs_linear_model

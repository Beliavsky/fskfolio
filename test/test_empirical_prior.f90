!> Tests of skf_empirical_prior against skfolio's EmpiricalPrior.
program test_empirical_prior
use skf_kinds, only: dp
use skf_io, only: frame
use skf_datasets, only: load_sp500_dataset
use skf_preprocessing, only: prices_to_returns
use skf_empirical_prior, only: empirical_prior
use skf_expected_returns, only: ew_mu
use skf_covariance, only: ledoit_wolf
use skf_covariance_ew, only: ew_covariance
use skf_test_utils, only: load_reference, ref, check, finish_tests
implicit none
type(frame) :: prices, ret
real(kind=dp), allocatable :: x(:, :)
type(empirical_prior) :: p
integer :: i0
call load_reference('test/reference_empirical_prior.txt')
call load_sp500_dataset(prices)
i0 = findloc(prices%index >= '2020-01-01', .true., dim=1)
prices%index = prices%index(i0:)
prices%values = prices%values(i0:, :)
call prices_to_returns(prices, ret)
x = ret%values
call p%fit(x)
call check('mu', p%return_distribution%mu)
call check('cov', flat(p%return_distribution%covariance))
p = empirical_prior(is_log_normal=.true., investment_horizon=252.0_dp)
call p%fit(x)
call check('ln_mu', p%return_distribution%mu)
call check('ln_cov', flat(p%return_distribution%covariance))
p = empirical_prior()
allocate (p%covariance_estimator, source=ledoit_wolf())
call p%fit(x)
call check('lw_cov', flat(p%return_distribution%covariance))
p = empirical_prior(max_history=300)
allocate (p%mu_estimator, source=ew_mu())
allocate (p%covariance_estimator, source=ew_covariance())
call p%partial_fit(x(1:400, :))
call p%partial_fit(x(401:, :))
call check('pf_mu', p%return_distribution%mu)
call check('pf_cov', flat(p%return_distribution%covariance))
call check('pf_nret', [real(size(p%return_distribution%returns, 1), dp)])
call finish_tests('test_empirical_prior')
contains
function flat(a) result(v)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), allocatable :: v(:)
v = reshape(transpose(a), [size(a)])
end function flat
end program test_empirical_prior

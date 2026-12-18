!> Tests of dataset loading and prices_to_returns against skfolio.
program test_io
use skf_kinds, only: dp
use skf_io, only: frame
use skf_datasets, only: load_sp500_dataset, load_sp500_index, load_factors_dataset
use skf_preprocessing, only: prices_to_returns
use skf_test_utils, only: load_reference, check, check_true, finish_tests
implicit none
type(frame) :: prices, spx, factors, x, y
integer :: n
call load_reference('test/reference_io.txt')
call load_sp500_dataset(prices)
call load_sp500_index(spx)
call load_factors_dataset(factors)
call check_true('sp500 shape', size(prices%values, 1) == 8313 .and. size(prices%values, 2) == 20)
call check_true('sp500 first date', prices%index(1) == '1990-01-02')
call check_true('sp500 first column', prices%columns(1) == 'AAPL')
call check_true('index shape', size(spx%values, 1) == 8313)
call check_true('factors shape', size(factors%values, 1) == 2264 .and. size(factors%values, 2) == 5)
call prices_to_returns(prices, x)
n = size(x%values, 1)
call check('returns_shape', [real(n, dp), real(size(x%values, 2), dp)])
call check('returns_first', x%values(1, :))
call check('returns_last', x%values(n, :))
call check('returns_colsum', sum(x%values, dim=1), rtol=1.0e-10_dp)
call prices_to_returns(prices, x, y=factors, y_returns=y)
n = size(x%values, 1)
call check('joined_shape', [real(n, dp), real(size(x%values, 2), dp), real(size(y%values, 2), dp)])
call check('joined_y_first', y%values(1, :))
call check('joined_x_last', x%values(n, :))
call prices_to_returns(prices, x, log_returns=.true.)
call check('log_returns_colsum', sum(x%values, dim=1), rtol=1.0e-10_dp)
call finish_tests('test_io')
end program test_io

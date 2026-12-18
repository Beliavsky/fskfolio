!> Tests of skf_bootstrap and skf_mt19937 against skfolio, numpy and Python's random
!> (tools/ref_bootstrap.py).
program test_bootstrap
use, intrinsic :: iso_fortran_env, only: int64
use skf_kinds, only: dp
use skf_io, only: frame
use skf_datasets, only: load_sp500_dataset
use skf_preprocessing, only: prices_to_returns
use skf_bootstrap
use skf_mt19937
use skf_test_utils, only: load_reference, ref, check, check_true, finish_tests
implicit none
type(frame) :: prices, ret
real(kind=dp), allocatable :: x(:, :), y(:, :), z(:, :), s(:, :, :), u(:, :)
integer, allocatable :: idx(:, :), starts(:, :), p(:)
type(mt19937) :: rng
integer :: i, b, n, m
call load_reference('test/reference_bootstrap.txt')
call load_sp500_dataset(prices)
call prices_to_returns(prices, ret)
x = ret%values
n = size(x, 1)
m = size(x, 2)
call check('shape', [real(n, dp), real(m, dp)])
call check('optimal_block_size', [(optimal_block_size(x(:, i)), i=1, m)], rtol=1.0e-9_dp)
y = x(n - 299:n, 1:5)
call check('obs_small', [(optimal_block_size(y(:, i)), i=1, 5)], rtol=1.0e-9_dp)
call check('median_small', [median_block_size(y)], rtol=1.0e-9_dp)

z = x(1:60, 1:3)
idx = stationary_bootstrap_indices(z, 4, seed=42)
call check('idx_default', real([idx - 1], dp))
idx = stationary_bootstrap_indices(z, 3, 5.0_dp, 7)
call check('idx_bs5', real([idx - 1], dp))
s = stationary_bootstrap(z, 2, 3.0_dp, 123)
! reference is (2, 60, 3) in C order: sample, observation, asset
call check('samples_bs3', [(([s(i, :, b)], i=1, 60), b=1, 2)])

! properties: indices in range; block continuation when u >= 1/block_size
allocate (starts(10, 2), u(10, 2))
starts = reshape([(mod(7*i, 10) + 1, i=1, 20)], [10, 2])
u = 0.9_dp
u(4, 1) = 0.1_dp
idx = stationary_bootstrap_indices_from_draws(starts, u, 2.0_dp)
call check_true('draws_continue', idx(1, 1) == starts(1, 1) .and. idx(2, 1) == &
   modulo(starts(1, 1), 10) + 1 .and. idx(4, 1) == starts(4, 1))
call check_true('draws_range', all(idx >= 1 .and. idx <= 10))

! numpy legacy RandomState and Python random streams
call mt_seed(rng, 2024_int64)
call check('rs_randint', [(real(mt_randint(rng, 0, 1000), dp), i=1, 20)])
call check('rs_rand', [(mt_random_sample(rng), i=1, 5)], rtol=1.0e-15_dp)
p = mt_permutation(rng, 30)
call check('rs_perm', real(p, dp))
call mt_seed(rng, 5_int64)
p = mt_permutation(rng, 40)
call check('rs_choice', real(p(1:7), dp))
call mt_seed_python(rng, 11_int64)
call check('py_sample', real(py_sample_range(rng, 1000_int64, 10), dp))
call mt_seed_python(rng, 2_int64**40 + 3)
call check('py_sample_small', real(py_sample_range(rng, 15_int64, 6), dp))
call finish_tests('test_bootstrap')
end program test_bootstrap

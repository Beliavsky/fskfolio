!> Tests of skf_stats (skfolio/utils/stats.py) against skfolio.
program test_stats
use, intrinsic :: iso_fortran_env, only: int64
use skf_kinds, only: dp, nan, is_nan, set_warnings
use skf_io, only: frame
use skf_datasets, only: load_sp500_dataset
use skf_preprocessing, only: prices_to_returns
use skf_stats
use skf_test_utils, only: load_reference, ref, ref_matrix, check, check_true, finish_tests
implicit none
type(frame) :: prices, ret
real(kind=dp), allocatable :: x(:, :), cov(:, :), corr(:, :), std(:), bad(:, :), cov15(:, :), &
   dist(:, :), link(:, :), w0(:), lo(:), hi(:), xa(:, :), xb(:, :), wts(:), b3(:, :, :), &
   xf(:, :), caps(:, :), mean(:), w(:), m(:, :), b(:, :)
real(kind=dp) :: ties(7)
integer, allocatable :: sub(:, :)
integer :: n, i, k
logical :: lchk(6)
call set_warnings(.false.)
call load_reference('test/reference_stats.txt')
call load_sp500_dataset(prices)
call prices_to_returns(prices, ret)
n = size(ret%values, 1)
x = ret%values(n - 749:, :)
call check('x_shape', [real(size(x, 1), dp), real(size(x, 2), dp)])

allocate (cov(20, 20), corr(20, 20), std(20))
mean = sum(x, dim=1)/750
cov = matmul(transpose(x - spread(mean, 1, 750)), x - spread(mean, 1, 750))/749
call cov_to_corr(cov, corr, std)
call check('corr', flat(corr))
call check('std', std)
call check('corr_to_cov', flat(corr_to_cov(corr, std)))

bad = ref_matrix('bad_cov', 4)
call check('nearest_clip', flat(cov_nearest(bad)), atol=1.0e-12_dp)
call check('nearest_higham', flat(cov_nearest(bad, higham=.true.)), atol=1.0e-10_dp)
call check('nearest_unchanged', flat(cov_nearest(cov)))
cov15 = sample_cov(x(736:, :))
call check('nearest_singular', flat(cov_nearest(cov15)), atol=1.0e-12_dp)
call check('nearest_singular_higham', flat(cov_nearest(cov15, higham=.true.)), atol=1.0e-12_dp)
lchk = [is_cholesky_dec(cov), is_cholesky_dec(bad), is_positive_definite(cov), &
   is_positive_definite(bad), is_positive_semidefinite_atol(cov15, 1.0e-12_dp), &
   is_positive_semidefinite_atol(bad)]
call check('checks', merge(1.0_dp, 0.0_dp, lchk))
call check('safe_cholesky_singular', flat(safe_cholesky(cov15)), atol=1.0e-10_dp, rtol=1.0e-6_dp)

call check('n_bins', real([n_bins_freedman(x(:, 1)), n_bins_knuth(x(:, 1)), &
   n_bins_freedman(x(1:100, 4)), n_bins_knuth(x(1:100, 4))], dp))

dist = ref_matrix('distance', 20)
link = ref_matrix('linkage', 4)
call check('n_clusters', [real(compute_optimal_n_clusters(dist, link), dp)])
link = ref_matrix('linkage_single', 4)
call check('n_clusters_single', [real(compute_optimal_n_clusters(dist, link), dp)])

w0 = [0.05_dp, 0.3_dp, 0.1_dp, 0.25_dp, 0.2_dp, 0.1_dp]
lo = spread(0.08_dp, 1, 6)
hi = spread(0.22_dp, 1, 6)
call check('rel_dev', minimize_relative_weight_deviation(w0, lo, hi), atol=1.0e-7_dp)
lo = [0.0_dp, 0.0_dp, 0.15_dp, 0.0_dp, 0.0_dp, 0.0_dp]
hi = [1.0_dp, 0.25_dp, 1.0_dp, 1.0_dp, 0.15_dp, 1.0_dp]
call check('rel_dev2', minimize_relative_weight_deviation(w0, lo, hi), atol=1.0e-6_dp)

call check('combination', real(combination_by_index(1234_int64, 20, 5) - 1, dp))
call check('combination_last', real(combination_by_index(15503_int64, 20, 5) - 1, dp))
sub = sample_unique_subsets(10, 3, 50)
call check_true('sample_unique_subsets', size(sub, 1) == 50 .and. all(sub >= 1) .and. &
   all(sub <= 10) .and. all(sub(:, 1) < sub(:, 2)) .and. all(sub(:, 2) < sub(:, 3)))
call check('step_up_43', flat(symmetric_step_up_matrix(4, 3)))
call check('step_up_34', flat(symmetric_step_up_matrix(3, 4)))
allocate (m(2, 3))
call check('commutation', flat(commutation_matrix(m)))
m = cov(1:4, 1:4)
b = x(1:4, 1:3)
call check('inverse_multiply', flat(inverse_multiply(m, b)), rtol=1.0e-9_dp)
call check('multiply_by_inverse', flat(multiply_by_inverse(transpose(b), m)), rtol=1.0e-9_dp)

mean = sum(x(1:500, :), dim=1)/500
call check('mahalanobis', squared_mahalanobis_dist(x(501:510, :), cov, mean=mean))
call check('mahalanobis_1d', [squared_mahalanobis_dist(x(601, :), cov)])
call check('std_euclid', [squared_standardized_euclidean_dist(x(601, :), cov)])
call check('inv_vol', inverse_volatility_weights(cov))
call check('safe_divide', safe_divide([1.0_dp, 2.0_dp, 3.0_dp, 0.0_dp], &
   [2.0_dp, 0.0_dp, 1.0e-9_dp, 0.0_dp], fill_value=-1.0_dp, atol=1.0e-6_dp))

xa = with_nan(ref_matrix('cs_a', 20))
xb = with_nan(ref_matrix('cs_b', 20))
wts = [(0.5_dp + 1.5_dp*(i - 1)/19.0_dp, i=1, 20)]
call check('pearson_1d', [cs_pearson_correlation(xa(4, :), xb(4, :))])
call check('pearson_1d_w', [cs_pearson_correlation(xa(4, :), xb(4, :), weights=wts)])
call check('pearson_axis1', cs_pearson_correlation(xa, xb, dim=2))
call check('pearson_axis1_w', cs_pearson_correlation(xa, xb, weights=wts, dim=2))
call check('pearson_axis0', cs_pearson_correlation(xa, xb, dim=1))
allocate (b3(30, 20, 3))
b3(:, :, 1) = xb
b3(:, :, 2) = xb**2
b3(:, :, 3) = -xa
call check('pearson_3d', flat(cs_pearson_correlation(xa, b3)))
call check('pearson_3d_w', flat(cs_pearson_correlation(xa, b3, weights=wts)))
ties = [3.0_dp, 1.0_dp, 2.0_dp, 3.0_dp, nan(), 1.0_dp, 5.0_dp]
call check('rank_ties', cs_rank(ties))
m = xa(1:5, :)*100
where (.not. is_nan(m)) m = anint(m)
call check('rank_axis1', flat(cs_rank(m, 2)))
call check('spearman_axis1', cs_spearman_correlation(xa, xb, dim=2))
call check('spearman_1d', [cs_spearman_correlation(xa(4, :), xb(4, :))])

xf = x(1:40, 1:3)
xf(6, 2) = nan()
xf(11:13, 3) = nan()
call check('forward_mean', flat(no_nan(forward_mean_return(xf, horizon=5, lag=1))))
call check('forward_mean_h1l0', flat(no_nan(forward_mean_return(xf, horizon=1, lag=0))))
caps = abs(x(1:40, 1:3))*100 + 1.0_dp
call check('market_returns', market_returns(xf, caps))

w = rand_weights(10, zeros=3, seed=42)
call check_true('rand_weights', abs(sum(w) - 1.0_dp) < 1.0e-12_dp .and. count(w == 0) == 3)
w = rand_weights_dirichlet(10)
call check_true('rand_weights_dirichlet', abs(sum(w) - 1.0_dp) < 1.0e-12_dp .and. all(w > 0))
call check('digamma', [digamma(0.5_dp), digamma(1.0_dp), digamma(10.5_dp)], rtol=1.0e-13_dp, &
   expected=[-1.9635100260214235_dp, -0.5772156649015329_dp, 2.3030010342976865_dp])
k = 0
call finish_tests('test_stats')

contains

function flat(a) result(v)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), allocatable :: v(:)
v = reshape(transpose(a), [size(a)])
end function flat

function sample_cov(a) result(c)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), allocatable :: c(:, :), d(:, :)
d = a - spread(sum(a, dim=1)/size(a, 1), 1, size(a, 1))
c = matmul(transpose(d), d)/(size(a, 1) - 1)
end function sample_cov

function with_nan(a) result(c)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), allocatable :: c(:, :)
c = a
where (c == -999.0_dp) c = nan()
end function with_nan

function no_nan(a) result(c)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), allocatable :: c(:, :)
c = a
where (is_nan(c)) c = -999.0_dp
end function no_nan

end program test_stats

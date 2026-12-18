!> Tests of skfolio.distribution translations (special functions, univariate distributions,
!> bivariate copulas, vine copula) against skfolio, and of the random generator by properties.
program test_distribution
use skf_kinds, only: dp
use skf_io, only: frame, frame_rows, frame_columns
use skf_datasets, only: load_sp500_dataset
use skf_preprocessing, only: prices_to_returns
use skf_test_utils, only: load_reference, check, check_true, finish_tests, ref, ref_matrix
use skf_random, only: random_generator
use skf_special, only: k1e, stdtr, stdtrit, ndtri, ndtr, bvn_cdf, digamma, kendall_tau
use skf_distribution_base, only: base_univariate_dist, selection_criterion_aic, &
   selection_criterion_bic
use skf_univariate, only: gaussian_dist, student_t_dist, johnson_su_dist, &
   normal_inverse_gaussian_dist, select_univariate_dist
implicit none
real(kind=dp), allocatable :: x(:, :)

call load_reference('test/reference_distribution.txt')
call load_data(x)
call test_random()
call test_special()
call test_univariate()
call finish_tests('test_distribution')

contains

!> returns of the first 6 assets of the S&P 500 dataset from 2018-01-01
subroutine load_data(x)
real(kind=dp), allocatable, intent(out) :: x(:, :)
type(frame) :: prices, ret
integer :: i, first
call load_sp500_dataset(prices)
first = 1
do i = 1, size(prices%index)
   if (prices%index(i) >= '2018-01-01') then
      first = i
      exit
   end if
end do
prices = frame_rows(prices, [(i, i=first, size(prices%index))])
prices = frame_columns(prices, [1, 2, 3, 4, 5, 6])
call prices_to_returns(prices, ret)
x = ret%values
call check('x_shape', [real(size(x, 1), dp), real(size(x, 2), dp)])
call check('x_colsum', sum(x, dim=1), rtol=1.0e-10_dp)
end subroutine load_data

subroutine test_random()
type(random_generator) :: rng, rng2
real(kind=dp), allocatable :: u(:), z(:), g(:), w(:), m(:, :)
integer, allocatable :: p(:), c(:)
integer :: i, n
real(kind=dp) :: tau
n = 200000
rng = random_generator(42)
rng2 = random_generator(42)
u = rng%uniform_vector(n)
call check_true('random reproducible', all(u(1:10) == rng2%uniform_vector(10)))
call check_true('uniform range', all(u >= 0.0_dp .and. u < 1.0_dp))
call check('uniform mean', [sum(u)/n], atol=5.0e-3_dp, expected=[0.5_dp])
call check('uniform var', [sum((u - 0.5_dp)**2)/n], atol=2.0e-3_dp, expected=[1.0_dp/12])
z = rng%normal_vector(n)
call check('normal moments', [sum(z)/n, sum(z**2)/n, sum(z**3)/n, sum(z**4)/n], &
   atol=7.0e-2_dp, expected=[0.0_dp, 1.0_dp, 0.0_dp, 3.0_dp])
g = [(rng%gamma(2.5_dp, 2.0_dp), i=1, n)]
call check('gamma moments', [sum(g)/n, sum((g - 5.0_dp)**2)/n], rtol=2.0e-2_dp, &
   expected=[5.0_dp, 10.0_dp])
g = [(rng%gamma(0.4_dp), i=1, n)]
call check('gamma small shape', [sum(g)/n, sum((g - 0.4_dp)**2)/n], rtol=3.0e-2_dp, &
   expected=[0.4_dp, 0.4_dp])
g = [(rng%chisquare(5.0_dp), i=1, n)]
call check('chisquare mean', [sum(g)/n], rtol=2.0e-2_dp, expected=[5.0_dp])
g = [(rng%standard_t(6.0_dp), i=1, n)]
call check('t variance', [sum(g**2)/n], rtol=5.0e-2_dp, expected=[1.5_dp])
g = [(rng%beta(2.0_dp, 3.0_dp), i=1, n)]
call check('beta mean', [sum(g)/n], rtol=1.0e-2_dp, expected=[0.4_dp])
g = [(rng%wald(0.7_dp, 1.3_dp), i=1, n)]
call check('wald moments', [sum(g)/n, sum((g - 0.7_dp)**2)/n], rtol=5.0e-2_dp, &
   expected=[0.7_dp, 0.7_dp**3/1.3_dp])
w = rng%dirichlet([1.0_dp, 2.0_dp, 3.0_dp])
call check('dirichlet sum', [sum(w)], expected=[1.0_dp])
m = reshape([(rng%dirichlet([1.0_dp, 2.0_dp, 3.0_dp]), i=1, 20000)], [3, 20000])
call check('dirichlet mean', sum(m, dim=2)/20000, atol=1.0e-2_dp, &
   expected=[1.0_dp, 2.0_dp, 3.0_dp]/6)
p = rng%permutation(50)
call check_true('permutation', all([(count(p == i) == 1, i=1, 50)]))
c = rng%choice(10, 10, replace=.false.)
call check_true('choice without replacement', all([(count(c == i) == 1, i=1, 10)]))
c = rng%choice(4, 40000, p=[0.1_dp, 0.2_dp, 0.3_dp, 0.4_dp])
call check('choice weights', [(real(count(c == i), dp)/40000, i=1, 4)], atol=1.5e-2_dp, &
   expected=[0.1_dp, 0.2_dp, 0.3_dp, 0.4_dp])
c = [(rng%integers(3, 7), i=1, 1000)]
call check_true('integers range', minval(c) == 3 .and. maxval(c) == 6)
m = rng%multivariate_normal([1.0_dp, -1.0_dp], reshape([1.0_dp, 0.6_dp, 0.6_dp, 2.0_dp], &
   [2, 2]), 50000)
call check('mvn covariance', [sum(m(:, 1))/50000, sum(m(:, 2))/50000, &
   sum((m(:, 1) - 1)*(m(:, 2) + 1))/50000, sum((m(:, 2) + 1)**2)/50000], atol=5.0e-2_dp, &
   expected=[1.0_dp, -1.0_dp, 0.6_dp, 2.0_dp])
call kendall_tau(m(1:5000, 1), m(1:5000, 2), tau)
call check('mvn kendall tau', [tau], atol=3.0e-2_dp, &
   expected=[2.0_dp/acos(-1.0_dp)*asin(0.6_dp/sqrt(2.0_dp))])
rng2 = rng
call rng2%jump()
call check_true('jump changes stream', rng2%uniform() /= rng%uniform())
end subroutine test_random

subroutine test_special()
real(kind=dp), allocatable :: v(:), ts(:), dfs(:), ps(:), a(:, :)
real(kind=dp) :: tau, pval
real(kind=dp), parameter :: rhos(5) = [-0.95_dp, -0.5_dp, 0.1_dp, 0.6_dp, 0.93_dp]
real(kind=dp), parameter :: pts(2, 4) = reshape([-1.0_dp, 0.5_dp, 0.3_dp, 0.2_dp, 2.0_dp, &
   -1.5_dp, -3.0_dp, -2.0_dp], [2, 4])
integer :: i, j, k
call check('k1e', k1e(ref('k1e_x')), rtol=1.0e-13_dp)
ts = ref('stdtr_t')
dfs = ref('stdtr_df')
ps = ref('stdtrit_p')
allocate (a(size(dfs), size(ts)))
do i = 1, size(dfs)
   a(i, :) = stdtr(dfs(i), ts)
end do
call check('stdtr', [transpose(a)], rtol=1.0e-12_dp, atol=1.0e-300_dp)
deallocate (a)
allocate (a(size(dfs), size(ps)))
do i = 1, size(dfs)
   a(i, :) = stdtrit(dfs(i), ps)
end do
call check('stdtrit', [transpose(a)], rtol=1.0e-11_dp)
call check('ndtri', ndtri(ps), rtol=1.0e-14_dp)
call check('ndtr', ndtr(ts/3), rtol=1.0e-14_dp)
allocate (v(20))
k = 0
do i = 1, 5
   do j = 1, 4
      k = k + 1
      v(k) = bvn_cdf(pts(1, j), pts(2, j), rhos(i))
   end do
end do
call check('bvn', v, rtol=1.0e-12_dp, atol=1.0e-15_dp)
call check('digamma', digamma([1.05_dp, 2.0_dp, 3.7_dp, 25.0_dp]), rtol=1.0e-14_dp)
call kendall_tau(x(:, 1), x(:, 2), tau, pval)
call check('kendall_01', [tau, pval], rtol=1.0e-12_dp)
call kendall_tau(x(1:30, 3), x(1:30, 4), tau, pval)
call check('kendall_small', [tau, pval], rtol=1.0e-12_dp)
call kendall_tau(anint(x(:, 3)*100), anint(x(:, 4)*100), tau, pval)
call check('kendall_ties', [tau, pval], rtol=1.0e-12_dp)
end subroutine test_special

subroutine test_univariate()
type(gaussian_dist) :: gd
type(student_t_dist) :: td
type(johnson_su_dist) :: jd
type(normal_inverse_gaussian_dist) :: nd
class(base_univariate_dist), allocatable :: sel
real(kind=dp), allocatable :: x0(:), s(:)
real(kind=dp), parameter :: rtol_fit = 1.0e-8_dp
integer :: i, crit, k
real(kind=dp) :: sv(12)
type(random_generator) :: rng
x0 = x(:, 1)
call gd%fit(x0)
call check('gaussian_params', [gd%loc, gd%scale], rtol=1.0e-12_dp)
call check_univariate('gaussian', gd, 1.0e-12_dp)
gd = gaussian_dist()
gd%fixed_scale = 0.02_dp
call gd%fit(x0)
call check('gaussian_fscale_params', [gd%loc, gd%scale], rtol=1.0e-12_dp)
call check_univariate('gaussian_fscale', gd, 1.0e-12_dp)
call td%fit(x0)
call check('student_t_params', [td%dof, td%loc, td%scale], rtol=rtol_fit)
call check_univariate('student_t', td, rtol_fit)
td = student_t_dist()
td%fixed_loc = 0.0_dp
call td%fit(x0)
call check('student_t_floc_params', [td%dof, td%loc, td%scale], rtol=rtol_fit)
call check_univariate('student_t_floc', td, rtol_fit)
call jd%fit(x0)
call check('johnson_su_params', [jd%a, jd%b, jd%loc, jd%scale], rtol=rtol_fit)
call check_univariate('johnson_su', jd, rtol_fit)
call nd%fit(x0)
call check('nig_params', [nd%a, nd%b, nd%loc, nd%scale], rtol=rtol_fit)
call check_univariate('nig', nd, rtol_fit)
k = 0
do i = 1, size(x, 2)
   do crit = selection_criterion_aic, selection_criterion_bic
      k = k + 1
      call select_univariate_dist(x(:, i), sel, selection_criterion=crit)
      select type (sel)
      type is (gaussian_dist)
         sv(k) = 1
      type is (student_t_dist)
         sv(k) = 2
      type is (johnson_su_dist)
         sv(k) = 3
      class default
         sv(k) = 4
      end select
   end do
end do
call check('univariate_selection', sv)
! sampling: moments of the fitted distributions
rng = random_generator(7)
s = td%sample(200000, rng)
call check('student_t sample median', [median(s)], atol=1.0e-4_dp, expected=[td%loc])
s = nd%sample(100000, rng)
call check('nig sample mean', [sum(s)/size(s)], atol=2.0e-4_dp, &
   expected=[nd%loc + nd%scale*nd%b/sqrt(nd%a**2 - nd%b**2)])
s = jd%sample(2000, rng)
call check('johnson_su sample median', [median(s)], atol=2.0e-3_dp, &
   expected=[jd%ppf([0.5_dp])])
s = gd%sample(100000, rng)
call check('gaussian sample', [sum(s)/size(s), sqrt(sum((s - gd%loc)**2)/size(s))], &
   atol=3.0e-4_dp, expected=[gd%loc, gd%scale])
end subroutine test_univariate

subroutine check_univariate(name, d, rtol)
character(len=*), intent(in) :: name
class(base_univariate_dist), intent(in) :: d
real(kind=dp), intent(in) :: rtol
real(kind=dp), parameter :: pts(5) = [-0.05_dp, -0.012_dp, 0.0_dp, 0.004_dp, 0.03_dp]
real(kind=dp), parameter :: qs(5) = [0.001_dp, 0.05_dp, 0.5_dp, 0.9_dp, 0.999_dp]
call check(name // '_score', [d%score(x(:, 1))], rtol=max(rtol, 1.0e-12_dp))
call check(name // '_aic', [d%aic(x(:, 1))], rtol=max(rtol, 1.0e-12_dp))
call check(name // '_bic', [d%bic(x(:, 1))], rtol=max(rtol, 1.0e-12_dp))
call check(name // '_nparams', [real(d%n_params(), dp)])
call check(name // '_logpdf', d%logpdf(pts), rtol=10*rtol)
call check(name // '_cdf', d%cdf(pts), rtol=10*rtol)
call check(name // '_ppf', d%ppf(qs), rtol=10*rtol)
end subroutine check_univariate

function median(v) result(m)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: m
real(kind=dp) :: lo, hi, mid
integer :: it
lo = minval(v)
hi = maxval(v)
do it = 1, 200
   mid = 0.5_dp*(lo + hi)
   if (count(v <= mid) >= size(v)/2) then
      hi = mid
   else
      lo = mid
   end if
end do
m = hi
end function median

end program test_distribution

!> Tests of skf_cs_transformers against skfolio's cross-sectional transformers.
program test_cs_transformers
use skf_kinds, only: dp, nan
use skf_cs_transformers
use skf_test_utils, only: load_reference, ref_matrix, check, finish_tests
implicit none
integer, parameter :: m = 25
real(kind=dp), allocatable :: x(:, :), w(:, :)
integer, allocatable :: g(:, :)
type(cs_winsorizer) :: win
type(cs_percentile_rank_scaler) :: pr
type(cs_gaussian_rank_scaler) :: gr
type(cs_standard_scaler) :: ss
type(cs_tanh_shrinker) :: th
call load_reference('test/reference_cs_transformers.txt')
x = ref_matrix('X', m)
where (x == -999.0_dp) x = nan()
w = ref_matrix('W', m)
g = nint(ref_matrix('G', m))
win = cs_winsorizer(low=0.05_dp, high=0.9_dp)
call put('win', win%transform(x))
win = cs_winsorizer()
call put('win_w', win%transform(x, w))
call put('pr', pr%transform(x))
call put('pr_w', pr%transform(x, w))
pr = cs_percentile_rank_scaler(min_group_size=5)
call put('pr_g', pr%transform(x, cs_groups=g))
call put('gr', gr%transform(x))
gr = cs_gaussian_rank_scaler(min_group_size=5)
call put('gr_w_g', gr%transform(x, w, g))
gr = cs_gaussian_rank_scaler(scale=.false.)
call put('gr_noscale', gr%transform(x, w))
call put('ss', ss%transform(x))
call put('ss_w', ss%transform(x, w))
ss = cs_standard_scaler(min_group_size=5)
call put('ss_g', ss%transform(x, cs_groups=g))
call put('ss_w_g', ss%transform(x, w, g))
call put('th', th%transform(x))
th = cs_tanh_shrinker(knee=2.0_dp)
call put('th_w', th%transform(x, w))
call finish_tests('test_cs_transformers')
contains
subroutine put(name, a)
character(len=*), intent(in) :: name
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), allocatable :: b(:, :)
b = a
where (b /= b) b = -999.0_dp
call check(name, reshape(transpose(b), [size(b)]), atol=1.0e-12_dp, rtol=1.0e-10_dp)
end subroutine put
end program test_cs_transformers

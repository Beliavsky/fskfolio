!> Tests of skf_portfolio and skf_population against skfolio.
program test_portfolio
use skf_kinds, only: dp
use skf_io, only: frame
use skf_datasets, only: load_sp500_dataset
use skf_preprocessing, only: prices_to_returns
use skf_measures
use skf_portfolio
use skf_population
use skf_test_utils, only: load_reference, ref, ref_matrix, check, check_true, finish_tests
implicit none
type(frame) :: prices, ret
real(kind=dp), allocatable :: x(:, :), w(:), prev(:), tc(:), fees(:), sw(:), wm(:, :), v(:)
type(portfolio) :: p, p2, p3, p4, parts(3)
type(multi_period_portfolio) :: mpp
type(population) :: pop
type(front_list), allocatable :: fronts(:)
integer, allocatable :: all_m(:), flat(:), ord(:)
integer :: i0, n, m, k, i, lo, hi
character(len=8) :: nm
call load_reference('test/reference_portfolio.txt')
call load_sp500_dataset(prices)
i0 = findloc(prices%index >= '2020-01-01', .true., dim=1)
prices%index = prices%index(i0:)
prices%values = prices%values(i0:, :)
call prices_to_returns(prices, ret)
x = ret%values
n = size(x, 1)
m = size(x, 2)
call check('shape', [real(n, dp), real(m, dp)])
w = ref('weights')
prev = ref('prev')
tc = ref('tc')
fees = ref('fees')
all_m = [perf_measures, risk_measures, extra_risk_measures, ratio_measures]

p = make_portfolio(x, w, assets=ret%columns, observations=ret%index)
call check('p_measures', measures(p), rtol=1.0e-7_dp)
call check('p_returns_head', p%returns(1:10))
call check('p_contrib_cvar', p%contribution(risk_cvar), rtol=1.0e-6_dp, atol=1.0e-9_dp)
call check('p_contrib_std', p%contribution(risk_standard_deviation), rtol=1.0e-6_dp)
v = p%rolling_measure(ratio_sharpe_ratio, window=30)
where (v /= v) v = -999.0_dp
call check('p_rolling_sharpe', v)
v = p%rolling_measure(risk_cdar, window=50, min_periods=10)
where (v /= v) v = -999.0_dp
call check('p_rolling_cdar', v)
call check('p_diversification', [p%diversification()])
call check('p_sric', [p%sric()])
call check('p_fitness', p%fitness())

p2 = make_portfolio(x, w, prev, tc, fees, compounded=.true., risk_free_rate=0.0001_dp, &
   min_acceptable_return=0.0002_dp, cvar_beta=0.9_dp, evar_beta=0.8_dp, cdar_beta=0.9_dp, &
   edar_beta=0.85_dp, value_at_risk_beta=0.99_dp, drawdown_at_risk_beta=0.9_dp, &
   entropic_risk_measure_theta=2.0_dp, entropic_risk_measure_beta=0.9_dp, &
   annualization_factor=260.0_dp)
call check('p2_measures', measures(p2), rtol=1.0e-7_dp)
call check('p2_cost_fee_turnover', [p2%total_cost, p2%total_fee, p2%turnover()])

p3 = make_portfolio(x, 0.9_dp*w, weight_drift=.true.)
call check('p3_measures', measures(p3), rtol=1.0e-7_dp)
call check('p3_ending', p3%ending_weights)

sw = [(1.0_dp + 2.0_dp*(k - 1)/(n - 1), k=1, n)]
sw = sw/sum(sw)
p4 = make_portfolio(x, w, sample_weight=sw)
call check('p4_measures', measures(p4), rtol=1.0e-7_dp)

v = ref('mpp_split')
k = nint(v(1))
do i = 1, 3
   lo = (i - 1)*k + 1
   hi = merge(i*k, n, i < 3)
   if (i == 1) then
      parts(i) = make_portfolio(x(lo:hi, :), cshift(w, -(i - 1)), prev, tc, &
         observations=ret%index(lo:hi))
   else
      parts(i) = make_portfolio(x(lo:hi, :), cshift(w, -(i - 1)), cshift(w, -(i - 2)), tc, &
         observations=ret%index(lo:hi))
   end if
end do
mpp = make_multi_period_portfolio(parts)
call check('mpp_measures', measures(mpp), rtol=1.0e-7_dp)
call check('mpp_turnover', mpp%turnover())

wm = ref_matrix('pop_weights', m)
do i = 1, 12
   write (nm, '(a,i0)') 'p', i - 1
   call pop%append(make_portfolio(x, wm(i, :), name=trim(nm), &
      fitness_measures=[perf_mean, risk_cvar]))
end do
fronts = pop%non_dominated_sort()
flat = [integer ::]
do i = 1, size(fronts)
   flat = [flat, size(fronts(i)%idx), sorted(fronts(i)%idx - 1)]
end do
call check('pop_fronts', real(flat, dp))
call check('pop_sharpe', pop%measures(ratio_sharpe_ratio))
block
   type(population) :: s
   s = pop%sort_measure(risk_cvar)
   ord = [(name_index(s%items(i)%p%name), i=1, s%size())]
   call check('pop_sort_cvar', real(ord, dp))
end block
call check('pop_quantile', real([pop%quantile(risk_cvar, 0.3_dp), &
   pop%min_measure(ratio_sharpe_ratio), pop%max_measure(ratio_sharpe_ratio)] - 1, dp))
call check_true('format pct', format_measure(0.012345_dp, .true.) == '1.23%')
call check_true('format', format_measure(0.0012345_dp) == '0.0012')
call p%summary()
call finish_tests('test_portfolio')
contains
function measures(q) result(r)
class(base_portfolio), intent(in) :: q
real(kind=dp), allocatable :: r(:)
integer :: j
r = [(q%measure(all_m(j)), j=1, size(all_m))]
end function measures
function sorted(a) result(b)
integer, intent(in) :: a(:)
integer :: b(size(a)), i1, j1, t
b = a
do i1 = 2, size(b)
   t = b(i1)
   j1 = i1 - 1
   do while (j1 >= 1)
      if (b(j1) <= t) exit
      b(j1 + 1) = b(j1)
      j1 = j1 - 1
   end do
   b(j1 + 1) = t
end do
end function sorted
integer function name_index(s)
character(len=*), intent(in) :: s
read (s(2:), *) name_index
end function name_index
end program test_portfolio

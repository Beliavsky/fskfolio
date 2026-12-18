!> Translation of skfolio/measures (_enums.py and _measures.py): the performance, risk and
!> ratio measures, as functions of a vector of returns (one portfolio or asset) or, through
!> generic interfaces, of a matrix whose columns are assets. Missing values (NaN) are ignored,
!> and observations may be weighted (sample_weight).
!>
!> The Gini mean difference and the OWA GMD weights are derived from Riskfolio-Lib
!> (Copyright (c) 2020-2023 Dany Cajas, BSD 3-clause), as in skfolio.
module skf_measures
use skf_kinds, only: dp, nan, is_nan, is_finite, raise_error, skf_value_error, pos_inf, neg_inf
use skf_brent, only: brentq, norm_cdf, norm_isf
implicit none
private

! ---------------------------------------------------------------- measure identifiers
! PerfMeasure
integer, parameter, public :: perf_mean = 1, perf_annualized_mean = 2
! RiskMeasure
integer, parameter, public :: risk_variance = 11, risk_annualized_variance = 12, &
   risk_semi_variance = 13, risk_annualized_semi_variance = 14, risk_standard_deviation = 15, &
   risk_annualized_standard_deviation = 16, risk_semi_deviation = 17, &
   risk_annualized_semi_deviation = 18, risk_mean_absolute_deviation = 19, risk_cvar = 20, &
   risk_evar = 21, risk_worst_realization = 22, risk_cdar = 23, risk_max_drawdown = 24, &
   risk_average_drawdown = 25, risk_edar = 26, risk_first_lower_partial_moment = 27, &
   risk_ulcer_index = 28, risk_gini_mean_difference = 29
! ExtraRiskMeasure
integer, parameter, public :: extra_value_at_risk = 41, extra_drawdown_at_risk = 42, &
   extra_entropic_risk_measure = 43, extra_fourth_central_moment = 44, &
   extra_fourth_lower_partial_moment = 45, extra_skew = 46, extra_kurtosis = 47
! RatioMeasure
integer, parameter, public :: ratio_sharpe_ratio = 61, ratio_annualized_sharpe_ratio = 62, &
   ratio_sortino_ratio = 63, ratio_annualized_sortino_ratio = 64, &
   ratio_mean_absolute_deviation_ratio = 65, ratio_first_lower_partial_moment_ratio = 66, &
   ratio_value_at_risk_ratio = 67, ratio_cvar_ratio = 68, &
   ratio_entropic_risk_measure_ratio = 69, ratio_evar_ratio = 70, &
   ratio_worst_realization_ratio = 71, ratio_drawdown_at_risk_ratio = 72, &
   ratio_cdar_ratio = 73, ratio_calmar_ratio = 74, ratio_average_drawdown_ratio = 75, &
   ratio_edar_ratio = 76, ratio_ulcer_index_ratio = 77, ratio_gini_mean_difference_ratio = 78

!> all measures of each family, in skfolio's enum order
integer, parameter, public :: perf_measures(2) = [perf_mean, perf_annualized_mean]
integer, parameter, public :: risk_measures(19) = [11, 12, 13, 14, 15, 16, 17, 18, 19, 20, &
   21, 22, 23, 24, 25, 26, 27, 28, 29]
integer, parameter, public :: extra_risk_measures(7) = [41, 42, 43, 44, 45, 46, 47]
integer, parameter, public :: ratio_measures(18) = [61, 62, 63, 64, 65, 66, 67, 68, 69, 70, &
   71, 72, 73, 74, 75, 76, 77, 78]

public :: measure_value, measure_label, is_perf, is_risk, is_extra_risk, is_ratio, &
   is_annualized, annualized_measure, non_annualized_measure, linked_risk_measure, &
   measure_from_value
public :: mean, mean_absolute_deviation, first_lower_partial_moment, variance, semi_variance, &
   standard_deviation, semi_deviation, third_central_moment, skew, fourth_central_moment, &
   kurtosis, fourth_lower_partial_moment, worst_realization, value_at_risk, cvar, &
   entropic_risk_measure, evar, get_cumulative_returns, get_drawdowns, drawdown_at_risk, &
   max_drawdown, average_drawdown, cdar, edar, ulcer_index, owa_gmd_weights, &
   gini_mean_difference, effective_number_assets, correlation, expected_max_sharpe_ratio, &
   probabilistic_sharpe_ratio, deflated_sharpe_ratio, sort_real

interface mean
   module procedure mean_1d, mean_2d
end interface mean
interface mean_absolute_deviation
   module procedure mad_1d, mad_2d
end interface mean_absolute_deviation
interface first_lower_partial_moment
   module procedure flpm_1d, flpm_2d
end interface first_lower_partial_moment
interface variance
   module procedure variance_1d, variance_2d
end interface variance
interface semi_variance
   module procedure semi_variance_1d, semi_variance_2d
end interface semi_variance
interface standard_deviation
   module procedure std_1d, std_2d
end interface standard_deviation
interface semi_deviation
   module procedure semi_deviation_1d, semi_deviation_2d
end interface semi_deviation
interface third_central_moment
   module procedure third_cm_1d, third_cm_2d
end interface third_central_moment
interface fourth_central_moment
   module procedure fourth_cm_1d, fourth_cm_2d
end interface fourth_central_moment
interface fourth_lower_partial_moment
   module procedure fourth_lpm_1d, fourth_lpm_2d
end interface fourth_lower_partial_moment
interface skew
   module procedure skew_1d, skew_2d
end interface skew
interface kurtosis
   module procedure kurtosis_1d, kurtosis_2d
end interface kurtosis
interface worst_realization
   module procedure worst_1d, worst_2d
end interface worst_realization
interface value_at_risk
   module procedure var_1d, var_2d
end interface value_at_risk
interface cvar
   module procedure cvar_1d, cvar_2d
end interface cvar
interface entropic_risk_measure
   module procedure erm_1d, erm_2d
end interface entropic_risk_measure
interface evar
   module procedure evar_1d, evar_2d
end interface evar
interface get_cumulative_returns
   module procedure cumret_1d, cumret_2d
end interface get_cumulative_returns
interface get_drawdowns
   module procedure drawdowns_1d, drawdowns_2d
end interface get_drawdowns
interface drawdown_at_risk
   module procedure dar_1d, dar_2d
end interface drawdown_at_risk
interface max_drawdown
   module procedure mdd_1d, mdd_2d
end interface max_drawdown
interface average_drawdown
   module procedure add_1d, add_2d
end interface average_drawdown
interface cdar
   module procedure cdar_1d, cdar_2d
end interface cdar
interface edar
   module procedure edar_1d, edar_2d
end interface edar
interface ulcer_index
   module procedure ulcer_1d, ulcer_2d
end interface ulcer_index
interface gini_mean_difference
   module procedure gmd_1d, gmd_2d
end interface gini_mean_difference
interface probabilistic_sharpe_ratio
   module procedure psr_1d, psr_2d
end interface probabilistic_sharpe_ratio
interface deflated_sharpe_ratio
   module procedure dsr_1d, dsr_2d
end interface deflated_sharpe_ratio

real(kind=dp), parameter :: eps = epsilon(1.0_dp)

contains

! ================================================================ enums

!> skfolio's enum value (the snake-case name, e.g. 'annualized_sharpe_ratio')
function measure_value(m) result(s)
integer, intent(in) :: m
character(len=:), allocatable :: s
select case (m)
case (perf_mean); s = 'mean'
case (perf_annualized_mean); s = 'annualized_mean'
case (risk_variance); s = 'variance'
case (risk_annualized_variance); s = 'annualized_variance'
case (risk_semi_variance); s = 'semi_variance'
case (risk_annualized_semi_variance); s = 'annualized_semi_variance'
case (risk_standard_deviation); s = 'standard_deviation'
case (risk_annualized_standard_deviation); s = 'annualized_standard_deviation'
case (risk_semi_deviation); s = 'semi_deviation'
case (risk_annualized_semi_deviation); s = 'annualized_semi_deviation'
case (risk_mean_absolute_deviation); s = 'mean_absolute_deviation'
case (risk_cvar); s = 'cvar'
case (risk_evar); s = 'evar'
case (risk_worst_realization); s = 'worst_realization'
case (risk_cdar); s = 'cdar'
case (risk_max_drawdown); s = 'max_drawdown'
case (risk_average_drawdown); s = 'average_drawdown'
case (risk_edar); s = 'edar'
case (risk_first_lower_partial_moment); s = 'first_lower_partial_moment'
case (risk_ulcer_index); s = 'ulcer_index'
case (risk_gini_mean_difference); s = 'gini_mean_difference'
case (extra_value_at_risk); s = 'value_at_risk'
case (extra_drawdown_at_risk); s = 'drawdown_at_risk'
case (extra_entropic_risk_measure); s = 'entropic_risk_measure'
case (extra_fourth_central_moment); s = 'fourth_central_moment'
case (extra_fourth_lower_partial_moment); s = 'fourth_lower_partial_moment'
case (extra_skew); s = 'skew'
case (extra_kurtosis); s = 'kurtosis'
case (ratio_sharpe_ratio); s = 'sharpe_ratio'
case (ratio_annualized_sharpe_ratio); s = 'annualized_sharpe_ratio'
case (ratio_sortino_ratio); s = 'sortino_ratio'
case (ratio_annualized_sortino_ratio); s = 'annualized_sortino_ratio'
case (ratio_mean_absolute_deviation_ratio); s = 'mean_absolute_deviation_ratio'
case (ratio_first_lower_partial_moment_ratio); s = 'first_lower_partial_moment_ratio'
case (ratio_value_at_risk_ratio); s = 'value_at_risk_ratio'
case (ratio_cvar_ratio); s = 'cvar_ratio'
case (ratio_entropic_risk_measure_ratio); s = 'entropic_risk_measure_ratio'
case (ratio_evar_ratio); s = 'evar_ratio'
case (ratio_worst_realization_ratio); s = 'worst_realization_ratio'
case (ratio_drawdown_at_risk_ratio); s = 'drawdown_at_risk_ratio'
case (ratio_cdar_ratio); s = 'cdar_ratio'
case (ratio_calmar_ratio); s = 'calmar_ratio'
case (ratio_average_drawdown_ratio); s = 'average_drawdown_ratio'
case (ratio_edar_ratio); s = 'edar_ratio'
case (ratio_ulcer_index_ratio); s = 'ulcer_index_ratio'
case (ratio_gini_mean_difference_ratio); s = 'gini_mean_difference_ratio'
case default; s = ''
end select
end function measure_value

!> the measure with the given enum value (0 if none)
integer function measure_from_value(s) result(m)
character(len=*), intent(in) :: s
integer :: k
m = 0
do k = 1, 80
   if (measure_value(k) == trim(s) .and. len_trim(s) > 0) then
      m = k
      return
   end if
end do
end function measure_from_value

!> skfolio's repr of a measure, e.g. 'Annualized Sharpe Ratio', 'CVaR', 'Semi-Variance'
function measure_label(m) result(s)
integer, intent(in) :: m
character(len=:), allocatable :: s, v, w, first
integer :: p, q, nw
v = measure_value(m)
s = ''
p = 1
nw = 0
first = ''
do while (p <= len(v))
   q = index(v(p:), '_')
   if (q == 0) then
      q = len(v) + 1
   else
      q = p + q - 1
   end if
   w = v(p:q - 1)
   nw = nw + 1
   if (len(w) > 3) then
      w = upper(w(1:1))//w(2:)
   else if (len(w) /= 2) then
      w = upper(w)
   end if
   if (nw == 1) then
      first = w
   else
      s = s//' '//w
   end if
   p = q + 1
end do
if (len(first) == 3 .or. len(first) == 4) then
   if (lower(first(len(first) - 1:)) == 'ar') then
      first = upper(first)
      first(len(first) - 1:len(first) - 1) = lower(first(len(first) - 1:len(first) - 1))
   end if
end if
s = first//s
p = index(s, 'Semi ')
if (p > 0) s = s(1:p + 3)//'-'//s(p + 5:)
contains
function upper(t) result(u)
character(len=*), intent(in) :: t
character(len=len(t)) :: u
integer :: i
u = t
do i = 1, len(t)
   if (t(i:i) >= 'a' .and. t(i:i) <= 'z') u(i:i) = achar(iachar(t(i:i)) - 32)
end do
end function upper
function lower(t) result(u)
character(len=*), intent(in) :: t
character(len=len(t)) :: u
integer :: i
u = t
do i = 1, len(t)
   if (t(i:i) >= 'A' .and. t(i:i) <= 'Z') u(i:i) = achar(iachar(t(i:i)) + 32)
end do
end function lower
end function measure_label

pure logical function is_perf(m)
integer, intent(in) :: m
is_perf = m >= 1 .and. m <= 2
end function is_perf

pure logical function is_risk(m)
integer, intent(in) :: m
is_risk = (m >= 11 .and. m <= 29) .or. (m >= 41 .and. m <= 47)
end function is_risk

pure logical function is_extra_risk(m)
integer, intent(in) :: m
is_extra_risk = m >= 41 .and. m <= 47
end function is_extra_risk

pure logical function is_ratio(m)
integer, intent(in) :: m
is_ratio = m >= 61 .and. m <= 78
end function is_ratio

logical function is_annualized(m)
integer, intent(in) :: m
character(len=:), allocatable :: v
v = measure_value(m)
is_annualized = .false.
if (len(v) >= 10) is_annualized = v(1:10) == 'annualized'
end function is_annualized

!> the annualized version of a measure
integer function annualized_measure(m) result(a)
integer, intent(in) :: m
if (is_annualized(m)) then
   call raise_error(skf_value_error, measure_value(m)//' is already an annualized measure')
end if
a = measure_from_value('annualized_'//measure_value(m))
if (a == 0) call raise_error(skf_value_error, measure_value(m)// &
   " doesn't have an annualized version")
end function annualized_measure

!> the non-annualized version of an annualized measure
integer function non_annualized_measure(m) result(a)
integer, intent(in) :: m
character(len=:), allocatable :: v
if (.not. is_annualized(m)) then
   call raise_error(skf_value_error, measure_value(m)//' is already a non-annualized measure')
end if
v = measure_value(m)
a = measure_from_value(v(12:))
end function non_annualized_measure

!> the risk measure in the denominator of a ratio measure
integer function linked_risk_measure(m) result(r)
integer, intent(in) :: m
character(len=:), allocatable :: v
select case (m)
case (ratio_sharpe_ratio); r = risk_standard_deviation
case (ratio_annualized_sharpe_ratio); r = risk_annualized_standard_deviation
case (ratio_sortino_ratio); r = risk_semi_deviation
case (ratio_annualized_sortino_ratio); r = risk_annualized_semi_deviation
case (ratio_calmar_ratio); r = risk_max_drawdown
case default
   v = measure_value(m)
   r = measure_from_value(v(1:len(v) - 6))
end select
end function linked_risk_measure

! ================================================================ helpers

!> ascending sort (heap sort) of a copy of x
function sort_real(x) result(y)
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: y(size(x))
integer, allocatable :: idx(:)
idx = argsort(x)
y = x(idx)
end function sort_real

!> indices that sort x ascending (stable merge sort)
function argsort(x) result(idx)
real(kind=dp), intent(in) :: x(:)
integer :: idx(size(x))
integer, allocatable :: tmp(:)
integer :: n, i, width, lo, mid, hi, a, b, k
n = size(x)
idx = [(i, i=1, n)]
allocate (tmp(n))
width = 1
do while (width < n)
   lo = 1
   do while (lo <= n)
      mid = min(lo + width - 1, n)
      hi = min(lo + 2*width - 1, n)
      if (mid < hi) then
         a = lo
         b = mid + 1
         k = lo
         do while (a <= mid .and. b <= hi)
            if (x(idx(b)) < x(idx(a))) then
               tmp(k) = idx(b)
               b = b + 1
            else
               tmp(k) = idx(a)
               a = a + 1
            end if
            k = k + 1
         end do
         do while (a <= mid)
            tmp(k) = idx(a)
            a = a + 1
            k = k + 1
         end do
         do while (b <= hi)
            tmp(k) = idx(b)
            b = b + 1
            k = k + 1
         end do
         idx(lo:hi) = tmp(lo:hi)
      end if
      lo = lo + 2*width
   end do
   width = 2*width
end do
end function argsort

!> validate sample weights: finite, nonnegative, right size
subroutine validate_weights(w, n)
real(kind=dp), intent(in) :: w(:)
integer, intent(in) :: n
if (size(w) /= n) call raise_error(skf_value_error, &
   'sample_weight must have one weight per observation')
if (any(.not. is_finite(w))) call raise_error(skf_value_error, 'sample_weight must be finite')
if (any(w < 0.0_dp)) call raise_error(skf_value_error, 'sample_weight must be non-negative')
end subroutine validate_weights

!> weights rescaled to sum to one (NaN if they are all zero), as _normalize_sample_weight
function normalize_weights(w) result(p)
real(kind=dp), intent(in) :: w(:)
real(kind=dp) :: p(size(w))
real(kind=dp) :: total, m
total = sum(w)
if (is_finite(total)) then
   if (abs(total - 1.0_dp) <= 4*size(w)*eps) then
      p = w
      return
   end if
else
   m = maxval(w)
   total = sum(w/m)
   p = (w/m)/total
   return
end if
if (total == 0.0_dp) then
   p = nan()
else
   p = w/total
end if
end function normalize_weights

!> the valid values of r: non-missing and, when w is present, with positive weight;
!> p receives the normalized weights of the kept values
subroutine prepare(r, w, v, p, weighted)
real(kind=dp), intent(in) :: r(:)
real(kind=dp), intent(in), optional :: w(:)
real(kind=dp), allocatable, intent(out) :: v(:), p(:)
logical, intent(out) :: weighted
logical, allocatable :: keep(:)
weighted = present(w)
if (weighted) then
   call validate_weights(w, size(r))
   keep = (.not. is_nan(r)) .and. w > 0.0_dp
   v = pack(r, keep)
   p = normalize_weights(pack(w, keep))
else
   keep = .not. is_nan(r)
   v = pack(r, keep)
   allocate (p(0))
end if
end subroutine prepare

!> mean of v, weighted by p if weighted (NaN when empty)
pure real(kind=dp) function wmean(v, p, weighted)
real(kind=dp), intent(in) :: v(:), p(:)
logical, intent(in) :: weighted
if (size(v) == 0) then
   wmean = nan()
else if (weighted) then
   wmean = sum(p*v)
else
   wmean = sum(v)/size(v)
end if
end function wmean

!> the unbiased variance correction of normalized weights: 1 - sum(p**2)
pure real(kind=dp) function variance_correction(p) result(c)
real(kind=dp), intent(in) :: p(:)
real(kind=dp) :: cum
integer :: i
c = 1.0_dp - sum(p*p)
if (c < sqrt(eps)) then
   c = 0.0_dp
   cum = 0.0_dp
   do i = 2, size(p)
      cum = cum + p(i - 1)
      c = c + cum*p(i)
   end do
   c = 2.0_dp*c
end if
end function variance_correction

!> weighted (semi-)variance, as skfolio's _weighted_variance for a vector
real(kind=dp) function weighted_variance(r, w, biased, mar, downside) result(res)
real(kind=dp), intent(in) :: r(:), w(:)
logical, intent(in) :: biased, downside
real(kind=dp), intent(in), optional :: mar
real(kind=dp), allocatable :: v(:), p(:), d(:)
real(kind=dp) :: c, dom
logical :: weighted
call prepare(r, w, v, p, weighted)
if (size(v) == 0) then
   res = nan()
   return
end if
c = 0.0_dp
if (.not. biased) c = variance_correction(p)
if (.not. present(mar)) then
   if (.not. biased .and. c < sqrt(eps)) then
      dom = v(maxloc(p, dim=1))
      d = v - dom
      d = d - sum(p*d)
   else
      d = v - sum(p*v)
   end if
else
   d = v - mar
end if
if (downside) d = min(d, 0.0_dp)
res = sum(p*d*d)
if (biased) return
if (c == 0.0_dp) then
   res = nan()
else
   res = res/c
end if
end function weighted_variance

! ================================================================ moments

!> mean of the returns
real(kind=dp) function mean_1d(returns, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:)
real(kind=dp), intent(in), optional :: sample_weight(:)
real(kind=dp), allocatable :: v(:), p(:)
logical :: weighted
call prepare(returns, sample_weight, v, p, weighted)
res = wmean(v, p, weighted)
end function mean_1d

function mean_2d(returns, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
real(kind=dp) :: res(size(returns, 2))
integer :: j
do j = 1, size(returns, 2)
   res(j) = mean_1d(returns(:, j), sample_weight)
end do
end function mean_2d

!> deviations from target (the mean when absent) and the weights of the valid values
subroutine deviations(r, w, target, d, p, weighted, center)
real(kind=dp), intent(in) :: r(:)
real(kind=dp), intent(in), optional :: w(:), target
real(kind=dp), allocatable, intent(out) :: d(:), p(:)
logical, intent(out) :: weighted
real(kind=dp), intent(out), optional :: center
real(kind=dp), allocatable :: v(:)
real(kind=dp) :: t
call prepare(r, w, v, p, weighted)
if (present(target)) then
   t = target
else
   t = wmean(v, p, weighted)
end if
d = v - t
if (present(center)) center = t
end subroutine deviations

!> mean absolute deviation from min_acceptable_return (default: the mean)
real(kind=dp) function mad_1d(returns, min_acceptable_return, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:)
real(kind=dp), intent(in), optional :: min_acceptable_return, sample_weight(:)
real(kind=dp), allocatable :: d(:), p(:)
logical :: weighted
call deviations(returns, sample_weight, min_acceptable_return, d, p, weighted)
res = wmean(abs(d), p, weighted)
end function mad_1d

function mad_2d(returns, min_acceptable_return, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp), intent(in), optional :: min_acceptable_return, sample_weight(:)
real(kind=dp) :: res(size(returns, 2))
integer :: j
do j = 1, size(returns, 2)
   res(j) = mad_1d(returns(:, j), min_acceptable_return, sample_weight)
end do
end function mad_2d

!> first lower partial moment: mean of max(target - r, 0)
real(kind=dp) function flpm_1d(returns, min_acceptable_return, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:)
real(kind=dp), intent(in), optional :: min_acceptable_return, sample_weight(:)
real(kind=dp), allocatable :: d(:), p(:)
logical :: weighted
call deviations(returns, sample_weight, min_acceptable_return, d, p, weighted)
res = wmean(max(-d, 0.0_dp), p, weighted)
end function flpm_1d

function flpm_2d(returns, min_acceptable_return, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp), intent(in), optional :: min_acceptable_return, sample_weight(:)
real(kind=dp) :: res(size(returns, 2))
integer :: j
do j = 1, size(returns, 2)
   res(j) = flpm_1d(returns(:, j), min_acceptable_return, sample_weight)
end do
end function flpm_2d

!> variance (unbiased unless biased is true)
real(kind=dp) function variance_1d(returns, biased, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:)
logical, intent(in), optional :: biased
real(kind=dp), intent(in), optional :: sample_weight(:)
real(kind=dp), allocatable :: v(:)
logical :: b
integer :: n, ddof
b = .false.
if (present(biased)) b = biased
if (present(sample_weight)) then
   res = weighted_variance(returns, sample_weight, b, downside=.false.)
   return
end if
v = pack(returns, .not. is_nan(returns))
n = size(v)
ddof = merge(0, 1, b)
if (n - ddof <= 0) then
   res = nan()
else
   res = sum((v - sum(v)/n)**2)/(n - ddof)
end if
end function variance_1d

function variance_2d(returns, biased, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:, :)
logical, intent(in), optional :: biased
real(kind=dp), intent(in), optional :: sample_weight(:)
real(kind=dp) :: res(size(returns, 2))
integer :: j
do j = 1, size(returns, 2)
   res(j) = variance_1d(returns(:, j), biased, sample_weight)
end do
end function variance_2d

!> semi-variance below min_acceptable_return (default: the mean)
real(kind=dp) function semi_variance_1d(returns, min_acceptable_return, sample_weight, biased) &
   result(res)
real(kind=dp), intent(in) :: returns(:)
real(kind=dp), intent(in), optional :: min_acceptable_return, sample_weight(:)
logical, intent(in), optional :: biased
real(kind=dp), allocatable :: v(:)
real(kind=dp) :: mar
logical :: b
integer :: n
b = .false.
if (present(biased)) b = biased
if (present(sample_weight)) then
   res = weighted_variance(returns, sample_weight, b, min_acceptable_return, downside=.true.)
   return
end if
v = pack(returns, .not. is_nan(returns))
n = size(v)
if (n == 0) then
   res = nan()
   return
end if
if (present(min_acceptable_return)) then
   mar = min_acceptable_return
else
   mar = sum(v)/n
end if
res = sum(max(0.0_dp, mar - v)**2)/n
if (b) return
if (n - 1 == 0) then
   res = nan()
else
   res = res*real(n, dp)/real(n - 1, dp)
end if
end function semi_variance_1d

function semi_variance_2d(returns, min_acceptable_return, sample_weight, biased) result(res)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp), intent(in), optional :: min_acceptable_return, sample_weight(:)
logical, intent(in), optional :: biased
real(kind=dp) :: res(size(returns, 2))
integer :: j
do j = 1, size(returns, 2)
   res(j) = semi_variance_1d(returns(:, j), min_acceptable_return, sample_weight, biased)
end do
end function semi_variance_2d

!> standard deviation
real(kind=dp) function std_1d(returns, sample_weight, biased) result(res)
real(kind=dp), intent(in) :: returns(:)
real(kind=dp), intent(in), optional :: sample_weight(:)
logical, intent(in), optional :: biased
res = sqrt(variance_1d(returns, biased, sample_weight))
end function std_1d

function std_2d(returns, sample_weight, biased) result(res)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
logical, intent(in), optional :: biased
real(kind=dp) :: res(size(returns, 2))
res = sqrt(variance_2d(returns, biased, sample_weight))
end function std_2d

!> semi-deviation
real(kind=dp) function semi_deviation_1d(returns, min_acceptable_return, sample_weight, biased) &
   result(res)
real(kind=dp), intent(in) :: returns(:)
real(kind=dp), intent(in), optional :: min_acceptable_return, sample_weight(:)
logical, intent(in), optional :: biased
res = sqrt(semi_variance_1d(returns, min_acceptable_return, sample_weight, biased))
end function semi_deviation_1d

function semi_deviation_2d(returns, min_acceptable_return, sample_weight, biased) result(res)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp), intent(in), optional :: min_acceptable_return, sample_weight(:)
logical, intent(in), optional :: biased
real(kind=dp) :: res(size(returns, 2))
res = sqrt(semi_variance_2d(returns, min_acceptable_return, sample_weight, biased))
end function semi_deviation_2d

!> third central moment
real(kind=dp) function third_cm_1d(returns, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:)
real(kind=dp), intent(in), optional :: sample_weight(:)
real(kind=dp), allocatable :: d(:), p(:)
logical :: weighted
call deviations(returns, sample_weight, d=d, p=p, weighted=weighted)
res = wmean(d**3, p, weighted)
end function third_cm_1d

function third_cm_2d(returns, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
real(kind=dp) :: res(size(returns, 2))
integer :: j
do j = 1, size(returns, 2)
   res(j) = third_cm_1d(returns(:, j), sample_weight)
end do
end function third_cm_2d

!> fourth central moment
real(kind=dp) function fourth_cm_1d(returns, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:)
real(kind=dp), intent(in), optional :: sample_weight(:)
real(kind=dp), allocatable :: d(:), p(:)
logical :: weighted
call deviations(returns, sample_weight, d=d, p=p, weighted=weighted)
res = wmean(d**4, p, weighted)
end function fourth_cm_1d

function fourth_cm_2d(returns, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
real(kind=dp) :: res(size(returns, 2))
integer :: j
do j = 1, size(returns, 2)
   res(j) = fourth_cm_1d(returns(:, j), sample_weight)
end do
end function fourth_cm_2d

!> fourth lower partial moment below min_acceptable_return (default: the mean)
real(kind=dp) function fourth_lpm_1d(returns, min_acceptable_return, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:)
real(kind=dp), intent(in), optional :: min_acceptable_return, sample_weight(:)
real(kind=dp), allocatable :: d(:), p(:)
logical :: weighted
call deviations(returns, sample_weight, min_acceptable_return, d, p, weighted)
res = wmean(min(d, 0.0_dp)**4, p, weighted)
end function fourth_lpm_1d

function fourth_lpm_2d(returns, min_acceptable_return, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp), intent(in), optional :: min_acceptable_return, sample_weight(:)
real(kind=dp) :: res(size(returns, 2))
integer :: j
do j = 1, size(returns, 2)
   res(j) = fourth_lpm_1d(returns(:, j), min_acceptable_return, sample_weight)
end do
end function fourth_lpm_2d

!> standardized moment of the given order (3: skew, 4: kurtosis)
real(kind=dp) function standardized_moment(r, order, w) result(res)
real(kind=dp), intent(in) :: r(:)
integer, intent(in) :: order
real(kind=dp), intent(in), optional :: w(:)
real(kind=dp), allocatable :: d(:), p(:)
real(kind=dp) :: m, m2, center
logical :: weighted
call deviations(r, w, d=d, p=p, weighted=weighted, center=center)
if (size(d) == 0) then
   res = nan()
   return
end if
d = d - wmean(d, p, weighted)
m = wmean(d**order, p, weighted)
m2 = wmean(d**2, p, weighted)
if (m2 <= (eps*center)**2) then
   res = nan()
else
   res = m/m2**(order/2.0_dp)
end if
end function standardized_moment

!> skewness (biased, Fisher-Pearson)
real(kind=dp) function skew_1d(returns, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:)
real(kind=dp), intent(in), optional :: sample_weight(:)
res = standardized_moment(returns, 3, sample_weight)
end function skew_1d

function skew_2d(returns, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
real(kind=dp) :: res(size(returns, 2))
integer :: j
do j = 1, size(returns, 2)
   res(j) = standardized_moment(returns(:, j), 3, sample_weight)
end do
end function skew_2d

!> kurtosis (Pearson, not excess)
real(kind=dp) function kurtosis_1d(returns, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:)
real(kind=dp), intent(in), optional :: sample_weight(:)
res = standardized_moment(returns, 4, sample_weight)
end function kurtosis_1d

function kurtosis_2d(returns, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
real(kind=dp) :: res(size(returns, 2))
integer :: j
do j = 1, size(returns, 2)
   res(j) = standardized_moment(returns(:, j), 4, sample_weight)
end do
end function kurtosis_2d

! ================================================================ tail measures

!> worst realization: the largest loss, -min(returns)
real(kind=dp) function worst_1d(returns) result(res)
real(kind=dp), intent(in) :: returns(:)
real(kind=dp), allocatable :: v(:)
v = pack(returns, .not. is_nan(returns))
if (size(v) == 0) then
   res = nan()
else
   res = -minval(v) + 0.0_dp
end if
end function worst_1d

function worst_2d(returns) result(res)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp) :: res(size(returns, 2))
integer :: j
do j = 1, size(returns, 2)
   res(j) = worst_1d(returns(:, j))
end do
end function worst_2d

subroutine validate_beta(beta)
real(kind=dp), intent(in) :: beta
if (.not. (beta >= 0.0_dp .and. beta <= 1.0_dp)) &
   call raise_error(skf_value_error, 'beta must be in [0, 1]')
end subroutine validate_beta

!> the empirical value at risk (conditional = false) or CVaR (conditional = true)
real(kind=dp) function tail_risk(r, beta, w, conditional) result(res)
real(kind=dp), intent(in) :: r(:), beta
real(kind=dp), intent(in), optional :: w(:)
logical, intent(in) :: conditional
real(kind=dp), allocatable :: v(:), p(:), cum(:)
integer, allocatable :: order(:)
real(kind=dp) :: tail_mass, beta_tol, weight_tol, target
integer :: n, i
logical :: weighted
call prepare(r, w, v, p, weighted)
n = size(v)
if (n == 0) then
   res = nan()
   return
end if
if (weighted) then
   if (beta == 0.0_dp) then
      if (conditional) then
         res = -sum(p*v)
      else
         res = -maxval(v)
      end if
      return
   end if
   if (beta == 1.0_dp) then
      res = -minval(v)
      return
   end if
   if (all(p == p(1))) then
      res = unweighted()
      return
   end if
   order = argsort(v)
   v = v(order)
   p = p(order)
   allocate (cum(n))
   cum(1) = p(1)
   do i = 2, n
      cum(i) = cum(i - 1) + p(i)
   end do
   tail_mass = (1.0_dp - beta)*cum(n)
   if (.not. conditional) then
      beta_tol = 0.5_dp*spacing(beta)*cum(n)
      weight_tol = 4.0_dp*eps*n*tail_mass
      target = tail_mass + (beta_tol + weight_tol)
      i = count(cum <= target)   ! searchsorted side='right'
      res = -v(min(i, n - 1) + 1)
      return
   end if
   i = count(cum < tail_mass)    ! searchsorted side='left'
   if (i == 0) then
      res = -v(1)
   else
      res = -(sum(p(1:i)*v(1:i)) + v(i + 1)*(tail_mass - cum(i)))/tail_mass
   end if
else
   res = unweighted()
end if
contains
real(kind=dp) function unweighted() result(u)
real(kind=dp), allocatable :: s(:)
real(kind=dp) :: k
integer :: m, j
m = size(v)
if (beta == 1.0_dp) then
   u = -minval(v)
   return
end if
s = sort_real(v)
k = (1.0_dp - beta)*m
if (conditional) then
   j = max(0, int(ceiling(k)) - 1)
   u = -sum(s(1:j))/k + s(j + 1)*(j/k - 1.0_dp)
else
   j = min(m - 1, int(floor(k + 4.0_dp*eps*m)))
   u = -s(j + 1)
end if
end function unweighted
end function tail_risk

!> historical value at risk at confidence level beta
real(kind=dp) function var_1d(returns, beta, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:)
real(kind=dp), intent(in), optional :: beta, sample_weight(:)
real(kind=dp) :: b
b = 0.95_dp
if (present(beta)) b = beta
call validate_beta(b)
res = tail_risk(returns, b, sample_weight, .false.) + 0.0_dp
end function var_1d

function var_2d(returns, beta, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp), intent(in), optional :: beta, sample_weight(:)
real(kind=dp) :: res(size(returns, 2))
integer :: j
do j = 1, size(returns, 2)
   res(j) = var_1d(returns(:, j), beta, sample_weight)
end do
end function var_2d

!> historical CVaR (expected shortfall) at confidence level beta
real(kind=dp) function cvar_1d(returns, beta, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:)
real(kind=dp), intent(in), optional :: beta, sample_weight(:)
real(kind=dp) :: b
b = 0.95_dp
if (present(beta)) b = beta
call validate_beta(b)
res = tail_risk(returns, b, sample_weight, .true.) + 0.0_dp
end function cvar_1d

function cvar_2d(returns, beta, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp), intent(in), optional :: beta, sample_weight(:)
real(kind=dp) :: res(size(returns, 2))
integer :: j
do j = 1, size(returns, 2)
   res(j) = cvar_1d(returns(:, j), beta, sample_weight)
end do
end function cvar_2d

!> log(sum(exp(a))) computed stably (-inf entries allowed)
pure real(kind=dp) function logsumexp(a) result(s)
real(kind=dp), intent(in) :: a(:)
real(kind=dp) :: m
m = maxval(a)
if (.not. ieee_finite(m)) then
   s = m
   return
end if
s = m + log(sum(exp(a - m)))
contains
pure logical function ieee_finite(x)
real(kind=dp), intent(in) :: x
ieee_finite = x == x .and. abs(x) <= huge(x)
end function ieee_finite
end function logsumexp

!> entropic risk measure: theta*log(E[exp(-r/theta)]/(1 - beta))
real(kind=dp) function erm_1d(returns, theta, beta, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:)
real(kind=dp), intent(in), optional :: theta, beta, sample_weight(:)
real(kind=dp), allocatable :: v(:), p(:), lw(:)
real(kind=dp) :: t, b
logical :: weighted
integer :: v_
t = 1.0_dp
if (present(theta)) t = theta
b = 0.95_dp
if (present(beta)) b = beta
call validate_beta(b)
if (present(sample_weight)) then
   call prepare(returns, sample_weight, v, p, weighted)
else
   call prepare(returns, [(1.0_dp, v_ = 1, size(returns))], v, p, weighted)
end if
if (size(v) == 0) then
   res = nan()
   return
end if
allocate (lw(size(p)))
where (p /= 0.0_dp)
   lw = log(p)
elsewhere
   lw = neg_inf()
end where
res = t*(logsumexp(-v/t + lw) - log(1.0_dp - b))
end function erm_1d

function erm_2d(returns, theta, beta, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp), intent(in), optional :: theta, beta, sample_weight(:)
real(kind=dp) :: res(size(returns, 2))
integer :: j
do j = 1, size(returns, 2)
   res(j) = erm_1d(returns(:, j), theta, beta, sample_weight)
end do
end function erm_2d

!> entropic value at risk at confidence level beta
real(kind=dp) function evar_1d(returns, beta, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:)
real(kind=dp), intent(in), optional :: beta, sample_weight(:)
real(kind=dp), allocatable :: losses(:), lp(:), sw(:)
logical, allocatable :: valid(:)
real(kind=dp) :: b, max_loss, spread, scaled
logical :: have_lp
integer :: v_
b = 0.95_dp
if (present(beta)) b = beta
call validate_beta(b)
valid = .not. is_nan(returns)
have_lp = .false.
if (present(sample_weight)) then
   call validate_weights(sample_weight, size(returns))
   valid = valid .and. sample_weight > 0.0_dp
   sw = pack(sample_weight, valid)
   if (size(sw) > 0) then
      if (.not. all(sw == sw(1))) then
         lp = log(sw)
         lp = lp - logsumexp(lp)
         have_lp = .true.
      end if
   end if
end if
losses = -pack(returns, valid)
if (size(losses) == 0) then
   res = nan()
   return
end if
max_loss = maxval(losses)
spread = max_loss - minval(losses)
if (b == 0.0_dp) then
   if (present(sample_weight)) then
      res = sum(normalize_weights(sw)*losses)
   else
      res = sum(losses)/size(losses)
   end if
else if (b == 1.0_dp .or. spread == 0.0_dp) then
   res = max_loss
else
   losses = (losses - max_loss)/spread
   if (.not. have_lp .and. b < sqrt(eps)) then
      lp = [(-log(real(size(losses), dp)), v_ = 1, size(losses))]
      have_lp = .true.
   end if
   if (have_lp) then
      scaled = weighted_evar(losses, b, lp)
   else
      scaled = unweighted_evar(losses, b)
   end if
   res = max_loss + spread*scaled
end if
res = res + 0.0_dp
end function evar_1d

function evar_2d(returns, beta, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp), intent(in), optional :: beta, sample_weight(:)
real(kind=dp) :: res(size(returns, 2))
integer :: j
do j = 1, size(returns, 2)
   res(j) = evar_1d(returns(:, j), beta, sample_weight)
end do
end function evar_2d

!> EVaR of losses scaled to [-1, 0] with equal probabilities
real(kind=dp) function unweighted_evar(losses, beta) result(res)
real(kind=dp), intent(in) :: losses(:), beta
real(kind=dp) :: c, lower, upper
c = log(real(size(losses), dp)) + log(1.0_dp - beta)
lower = 0.5_dp*log(-2.0_dp*log(1.0_dp - beta))
upper = 20.0_dp
if (gradient_sign(upper) <= 0.0_dp) then
   res = 0.0_dp
   return
end if
res = objective(brentq(gradient_sign, lower, upper))
contains
real(kind=dp) function objective(log_t)
real(kind=dp), intent(in) :: log_t
real(kind=dp) :: t
t = exp(log_t)
objective = (log(sum(exp(t*losses))) - c)/t
end function objective
real(kind=dp) function gradient_sign(log_t)
real(kind=dp), intent(in) :: log_t
real(kind=dp) :: t, total
real(kind=dp), allocatable :: e(:)
t = exp(log_t)
e = exp(t*losses)
total = sum(e)
gradient_sign = t*sum(e*losses)/total - log(total) + c
end function gradient_sign
end function unweighted_evar

!> EVaR of losses scaled to [-1, 0] with the given log probabilities
real(kind=dp) function weighted_evar(losses, beta, log_probabilities) result(res)
real(kind=dp), intent(in) :: losses(:), beta, log_probabilities(:)
real(kind=dp), allocatable :: probabilities(:)
real(kind=dp) :: log_tail, log_maximum_mass, risk_tolerance, lower, upper, root, obj, grad
log_tail = log(1.0_dp - beta)
if (any(losses == 0.0_dp)) then
   log_maximum_mass = logsumexp(pack(log_probabilities, losses == 0.0_dp))
else
   log_maximum_mass = neg_inf()
end if
if (log_maximum_mass >= log_tail) then
   res = 0.0_dp
   return
end if
probabilities = normalize_weights(exp(log_probabilities))
risk_tolerance = 1.0e-12_dp
if (sqrt(-0.5_dp*log_tail) <= risk_tolerance) then
   res = sum(probabilities*losses)
   return
end if
lower = 0.5_dp*log(-2.0_dp*log_tail)
upper = 20.0_dp
do while (gradient_sign(upper) <= 0.0_dp)
   if ((log_tail - log_maximum_mass)*exp(-upper) <= risk_tolerance) then
      res = 0.0_dp
      return
   end if
   upper = upper + 4.0_dp
end do
root = brentq(gradient_sign, lower, upper)
call evaluate(root, obj, grad)
res = obj
contains
subroutine evaluate(log_inverse_temperature, objective, gradient)
real(kind=dp), intent(in) :: log_inverse_temperature
real(kind=dp), intent(out) :: objective, gradient
real(kind=dp) :: inv_t, log_average
real(kind=dp), allocatable :: scaled(:), tilted(:)
inv_t = exp(log_inverse_temperature)
scaled = inv_t*losses
if (inv_t < 1.0_dp) then
   log_average = log(1.0_dp + sum(probabilities*(exp(scaled) - 1.0_dp)))
   tilted = probabilities*exp(scaled - log_average)
else
   log_average = logsumexp(log_probabilities + scaled)
   tilted = exp(log_probabilities + scaled - log_average)
end if
objective = (log_average - log_tail)/inv_t
gradient = sum(tilted*scaled) - log_average + log_tail
end subroutine evaluate
real(kind=dp) function gradient_sign(x)
real(kind=dp), intent(in) :: x
real(kind=dp) :: o
call evaluate(x, o, gradient_sign)
end function gradient_sign
end function weighted_evar

! ================================================================ drawdowns

!> cumulative returns: compounded (base*cumprod(1 + r)) or not (cumsum(r));
!> missing returns count as zero and stay missing in the result
function cumret_1d(returns, compounded, base) result(c)
real(kind=dp), intent(in) :: returns(:)
logical, intent(in), optional :: compounded
real(kind=dp), intent(in), optional :: base
real(kind=dp) :: c(size(returns))
logical :: comp
real(kind=dp) :: b, acc
integer :: i
comp = .false.
if (present(compounded)) comp = compounded
b = 1.0_dp
if (present(base)) b = base
if (all(is_nan(returns))) then
   c = nan()
   return
end if
if (comp) then
   acc = b
   do i = 1, size(returns)
      if (.not. is_nan(returns(i))) acc = acc*(1.0_dp + returns(i))
      c(i) = acc
   end do
else
   acc = 0.0_dp
   do i = 1, size(returns)
      if (.not. is_nan(returns(i))) acc = acc + returns(i)
      c(i) = acc
   end do
end if
where (is_nan(returns)) c = nan()
end function cumret_1d

function cumret_2d(returns, compounded, base) result(c)
real(kind=dp), intent(in) :: returns(:, :)
logical, intent(in), optional :: compounded
real(kind=dp), intent(in), optional :: base
real(kind=dp) :: c(size(returns, 1), size(returns, 2))
integer :: j
do j = 1, size(returns, 2)
   c(:, j) = cumret_1d(returns(:, j), compounded, base)
end do
end function cumret_2d

!> drawdowns from the running peak of the cumulative returns (starting wealth is the first peak)
function drawdowns_1d(returns, compounded) result(d)
real(kind=dp), intent(in) :: returns(:)
logical, intent(in), optional :: compounded
real(kind=dp) :: d(size(returns))
real(kind=dp) :: c(size(returns)), peak
logical :: comp
integer :: i
comp = .false.
if (present(compounded)) comp = compounded
if (all(is_nan(returns))) then
   d = nan()
   return
end if
c = cumret_1d(returns, comp)
peak = merge(1.0_dp, 0.0_dp, comp)
do i = 1, size(c)
   if (is_nan(c(i))) then
      d(i) = nan()
      cycle
   end if
   peak = max(peak, c(i))
   if (comp) then
      d(i) = c(i)/peak - 1.0_dp
   else
      d(i) = c(i) - peak
   end if
end do
end function drawdowns_1d

function drawdowns_2d(returns, compounded) result(d)
real(kind=dp), intent(in) :: returns(:, :)
logical, intent(in), optional :: compounded
real(kind=dp) :: d(size(returns, 1), size(returns, 2))
integer :: j
do j = 1, size(returns, 2)
   d(:, j) = drawdowns_1d(returns(:, j), compounded)
end do
end function drawdowns_2d

!> drawdown at risk: the value at risk of the drawdowns
real(kind=dp) function dar_1d(drawdowns, beta, sample_weight) result(res)
real(kind=dp), intent(in) :: drawdowns(:)
real(kind=dp), intent(in), optional :: beta, sample_weight(:)
res = var_1d(drawdowns, beta, sample_weight)
end function dar_1d

function dar_2d(drawdowns, beta, sample_weight) result(res)
real(kind=dp), intent(in) :: drawdowns(:, :)
real(kind=dp), intent(in), optional :: beta, sample_weight(:)
real(kind=dp) :: res(size(drawdowns, 2))
res = var_2d(drawdowns, beta, sample_weight)
end function dar_2d

!> maximum drawdown
real(kind=dp) function mdd_1d(drawdowns) result(res)
real(kind=dp), intent(in) :: drawdowns(:)
res = var_1d(drawdowns, 1.0_dp)
end function mdd_1d

function mdd_2d(drawdowns) result(res)
real(kind=dp), intent(in) :: drawdowns(:, :)
real(kind=dp) :: res(size(drawdowns, 2))
res = var_2d(drawdowns, 1.0_dp)
end function mdd_2d

!> average drawdown
real(kind=dp) function add_1d(drawdowns, sample_weight) result(res)
real(kind=dp), intent(in) :: drawdowns(:)
real(kind=dp), intent(in), optional :: sample_weight(:)
res = -mean_1d(drawdowns, sample_weight) + 0.0_dp
end function add_1d

function add_2d(drawdowns, sample_weight) result(res)
real(kind=dp), intent(in) :: drawdowns(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
real(kind=dp) :: res(size(drawdowns, 2))
res = -mean_2d(drawdowns, sample_weight) + 0.0_dp
end function add_2d

!> conditional drawdown at risk: the CVaR of the drawdowns
real(kind=dp) function cdar_1d(drawdowns, beta, sample_weight) result(res)
real(kind=dp), intent(in) :: drawdowns(:)
real(kind=dp), intent(in), optional :: beta, sample_weight(:)
res = cvar_1d(drawdowns, beta, sample_weight)
end function cdar_1d

function cdar_2d(drawdowns, beta, sample_weight) result(res)
real(kind=dp), intent(in) :: drawdowns(:, :)
real(kind=dp), intent(in), optional :: beta, sample_weight(:)
real(kind=dp) :: res(size(drawdowns, 2))
res = cvar_2d(drawdowns, beta, sample_weight)
end function cdar_2d

!> entropic drawdown at risk: the EVaR of the drawdowns
real(kind=dp) function edar_1d(drawdowns, beta, sample_weight) result(res)
real(kind=dp), intent(in) :: drawdowns(:)
real(kind=dp), intent(in), optional :: beta, sample_weight(:)
res = evar_1d(drawdowns, beta, sample_weight)
end function edar_1d

function edar_2d(drawdowns, beta, sample_weight) result(res)
real(kind=dp), intent(in) :: drawdowns(:, :)
real(kind=dp), intent(in), optional :: beta, sample_weight(:)
real(kind=dp) :: res(size(drawdowns, 2))
res = evar_2d(drawdowns, beta, sample_weight)
end function edar_2d

!> ulcer index: root mean square of the drawdowns
real(kind=dp) function ulcer_1d(drawdowns, sample_weight) result(res)
real(kind=dp), intent(in) :: drawdowns(:)
real(kind=dp), intent(in), optional :: sample_weight(:)
res = sqrt(mean_1d(drawdowns**2, sample_weight))
end function ulcer_1d

function ulcer_2d(drawdowns, sample_weight) result(res)
real(kind=dp), intent(in) :: drawdowns(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
real(kind=dp) :: res(size(drawdowns, 2))
res = sqrt(mean_2d(drawdowns**2, sample_weight))
end function ulcer_2d

! ================================================================ Gini mean difference

!> OWA weights of the Gini mean difference for n observations
pure function owa_gmd_weights(n) result(w)
integer, intent(in) :: n
real(kind=dp) :: w(n)
integer :: i
do i = 1, n
   w(i) = (4.0_dp*i - 2.0_dp*(n + 1))/(real(n, dp)*(n - 1))
end do
end function owa_gmd_weights

!> Gini mean difference
real(kind=dp) function gmd_1d(returns, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:)
real(kind=dp), intent(in), optional :: sample_weight(:)
real(kind=dp), allocatable :: v(:), p(:), gaps(:), gw(:), suffix(:)
integer, allocatable :: order(:)
real(kind=dp) :: pair_weight
logical :: weighted
integer :: n, i
if (.not. present(sample_weight)) then
   v = pack(returns, .not. is_nan(returns))
   if (size(v) == 0) then
      res = nan()
      return
   end if
   res = sum(owa_gmd_weights(size(v))*sort_real(v))
   return
end if
call prepare(returns, sample_weight, v, p, weighted)
n = size(v)
if (n < 2) then
   res = nan()
   return
end if
order = argsort(v)
v = v(order)
p = p(order)
gaps = v(2:n) - v(1:n - 1)
allocate (gw(n - 1), suffix(n - 1))
gw(1) = p(1)
do i = 2, n - 1
   gw(i) = gw(i - 1) + p(i)
end do
pair_weight = sum(p(2:n)*gw)
suffix(n - 1) = p(n)
do i = n - 2, 1, -1
   suffix(i) = suffix(i + 1) + p(i + 1)
end do
gw = gw*suffix
if (pair_weight > 0.0_dp) then
   gw = gw/pair_weight
else
   gw = nan()
end if
res = sum(gaps*gw)
end function gmd_1d

function gmd_2d(returns, sample_weight) result(res)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
real(kind=dp) :: res(size(returns, 2))
integer :: j
do j = 1, size(returns, 2)
   res(j) = gmd_1d(returns(:, j), sample_weight)
end do
end function gmd_2d

! ================================================================ other measures

!> effective number of assets: 1/sum(w**2)
pure real(kind=dp) function effective_number_assets(weights)
real(kind=dp), intent(in) :: weights(:)
effective_number_assets = 1.0_dp/sum(weights**2)
end function effective_number_assets

!> correlation matrix of the columns of x (optionally weighted, as numpy.cov with aweights)
function correlation(x, sample_weight) result(c)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
real(kind=dp) :: c(size(x, 2), size(x, 2))
real(kind=dp), allocatable :: w(:), mu(:), d(:, :), sd(:)
real(kind=dp) :: v1, v2, fact
integer :: n, m, i, j
n = size(x, 1)
m = size(x, 2)
if (present(sample_weight)) then
   call validate_weights(sample_weight, n)
   if (all(sample_weight == 0.0_dp)) then
      c = nan()
      return
   end if
   w = normalize_weights(sample_weight)
else
   w = [(1.0_dp, i=1, n)]
end if
v1 = sum(w)
v2 = sum(w*w)
allocate (mu(m), d(n, m), sd(m))
do j = 1, m
   mu(j) = sum(w*x(:, j))/v1
   d(:, j) = x(:, j) - mu(j)
end do
fact = v1 - v2/v1   ! ddof = 1 with aweights
do j = 1, m
   do i = 1, j
      c(i, j) = sum(w*d(:, i)*d(:, j))/fact
      c(j, i) = c(i, j)
   end do
end do
do j = 1, m
   sd(j) = sqrt(c(j, j))
end do
do j = 1, m
   do i = 1, m
      c(i, j) = c(i, j)/(sd(i)*sd(j))
   end do
end do
end function correlation

!> expected maximum Sharpe ratio of n_trials independent trials (Bailey and Lopez de Prado)
real(kind=dp) function expected_max_sharpe_ratio(n_trials, trial_sharpe_ratio_std, &
   trial_sharpe_ratio_mean) result(res)
real(kind=dp), intent(in) :: n_trials, trial_sharpe_ratio_std
real(kind=dp), intent(in), optional :: trial_sharpe_ratio_mean
real(kind=dp), parameter :: euler_gamma = 0.57721566490153286061_dp
real(kind=dp) :: m, tail
m = 0.0_dp
if (present(trial_sharpe_ratio_mean)) m = trial_sharpe_ratio_mean
if (.not. (n_trials > 0.0_dp)) call raise_error(skf_value_error, 'n_trials must be positive')
if (n_trials < 1.0_dp) call raise_error(skf_value_error, 'n_trials must be at least 1')
if (trial_sharpe_ratio_std < 0.0_dp) call raise_error(skf_value_error, &
   'trial_sharpe_ratio_std must be non-negative')
if (n_trials == 1.0_dp .or. trial_sharpe_ratio_std == 0.0_dp) then
   res = m
   return
end if
tail = 1.0_dp/n_trials
res = m + trial_sharpe_ratio_std*((1.0_dp - euler_gamma)*norm_isf(tail) + &
   euler_gamma*norm_isf(tail/exp(1.0_dp)))
end function expected_max_sharpe_ratio

!> probabilistic Sharpe ratio: probability that the true Sharpe ratio exceeds the benchmark
real(kind=dp) function psr_1d(returns, benchmark_sharpe_ratio, risk_free_rate) result(res)
real(kind=dp), intent(in) :: returns(:)
real(kind=dp), intent(in), optional :: benchmark_sharpe_ratio, risk_free_rate
real(kind=dp) :: bench, rf, sr, sd, adj
integer :: n
bench = 0.0_dp
if (present(benchmark_sharpe_ratio)) bench = benchmark_sharpe_ratio
rf = 0.0_dp
if (present(risk_free_rate)) rf = risk_free_rate
n = count(.not. is_nan(returns))
sd = std_1d(returns)
if (sd == 0.0_dp .or. is_nan(sd)) then
   sr = nan()
else
   sr = (mean_1d(returns) - rf)/sd
end if
adj = 1.0_dp - skew_1d(returns)*sr + (kurtosis_1d(returns) - 1.0_dp)/4.0_dp*sr**2
if (n < 3 .or. .not. (adj > 0.0_dp)) then
   res = nan()
else
   res = norm_cdf((sr - bench)*sqrt(real(n - 1, dp))/sqrt(adj))
end if
end function psr_1d

function psr_2d(returns, benchmark_sharpe_ratio, risk_free_rate) result(res)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp), intent(in), optional :: benchmark_sharpe_ratio, risk_free_rate
real(kind=dp) :: res(size(returns, 2))
integer :: j
do j = 1, size(returns, 2)
   res(j) = psr_1d(returns(:, j), benchmark_sharpe_ratio, risk_free_rate)
end do
end function psr_2d

!> deflated Sharpe ratio: the probabilistic Sharpe ratio against the expected maximum
!> Sharpe ratio of the trials
real(kind=dp) function dsr_1d(returns, trial_sharpe_ratios, risk_free_rate) result(res)
real(kind=dp), intent(in) :: returns(:), trial_sharpe_ratios(:)
real(kind=dp), intent(in), optional :: risk_free_rate
res = psr_1d(returns, dsr_benchmark(trial_sharpe_ratios), risk_free_rate)
end function dsr_1d

function dsr_2d(returns, trial_sharpe_ratios, risk_free_rate) result(res)
real(kind=dp), intent(in) :: returns(:, :), trial_sharpe_ratios(:)
real(kind=dp), intent(in), optional :: risk_free_rate
real(kind=dp) :: res(size(returns, 2))
res = psr_2d(returns, dsr_benchmark(trial_sharpe_ratios), risk_free_rate)
end function dsr_2d

real(kind=dp) function dsr_benchmark(trial_sharpe_ratios) result(bench)
real(kind=dp), intent(in) :: trial_sharpe_ratios(:)
real(kind=dp), allocatable :: t(:)
real(kind=dp) :: sd
if (any(abs(trial_sharpe_ratios) > huge(1.0_dp) .and. .not. is_nan(trial_sharpe_ratios))) &
   call raise_error(skf_value_error, 'trial_sharpe_ratios must not contain infinite values')
t = pack(trial_sharpe_ratios, .not. is_nan(trial_sharpe_ratios))
if (size(t) == 0) call raise_error(skf_value_error, &
   'trial_sharpe_ratios must contain at least one finite value')
sd = 0.0_dp
if (size(t) > 1) sd = std_1d(t)
bench = expected_max_sharpe_ratio(real(size(t), dp), sd)
end function dsr_benchmark

end module skf_measures

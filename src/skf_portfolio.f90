!> Translation of skfolio/portfolio (_base.py, _portfolio.py, _failed_portfolio.py,
!> _multi_period_portfolio.py): portfolios built from asset returns and weights, with all the
!> skfolio measures, contributions, rolling measures and summaries (plotting is left out).
module skf_portfolio
use skf_kinds, only: dp, nan, is_nan, is_finite, raise_error, skf_value_error, skf_warn
use skf_io, only: label_len
use skf_measures
implicit none
private
public :: base_portfolio, portfolio, multi_period_portfolio, make_portfolio, &
   make_failed_portfolio, make_multi_period_portfolio, dominate, format_measure, &
   optimal_rounding_decimals, zero_threshold, default_asset_names

real(kind=dp), parameter :: zero_threshold = 1.0e-5_dp
real(kind=dp), parameter :: default_contribution_spacing = 1.0e-5_dp

!> state shared by Portfolio and MultiPeriodPortfolio (skfolio's BasePortfolio)
type :: base_portfolio
   real(kind=dp), allocatable :: returns(:)                    !< portfolio returns
   character(len=label_len), allocatable :: observations(:)   !< observation labels
   character(len=:), allocatable :: name, tag
   real(kind=dp) :: annualization_factor = 252.0_dp
   real(kind=dp) :: risk_free_rate = 0.0_dp
   logical :: compounded = .false.
   real(kind=dp), allocatable :: sample_weight(:)              !< unallocated: equal weights
   logical :: has_min_acceptable_return = .false.
   real(kind=dp) :: min_acceptable_return = 0.0_dp
   real(kind=dp) :: value_at_risk_beta = 0.95_dp
   real(kind=dp) :: entropic_risk_measure_theta = 1.0_dp
   real(kind=dp) :: entropic_risk_measure_beta = 0.95_dp
   real(kind=dp) :: cvar_beta = 0.95_dp
   real(kind=dp) :: evar_beta = 0.95_dp
   real(kind=dp) :: drawdown_at_risk_beta = 0.95_dp
   real(kind=dp) :: cdar_beta = 0.95_dp
   real(kind=dp) :: edar_beta = 0.95_dp
   integer, allocatable :: fitness_measures(:)                 !< default [mean, variance]
contains
   procedure :: n_observations => bp_n_observations
   procedure :: measure => bp_measure
   procedure :: cumulative_returns => bp_cumulative_returns
   procedure :: drawdowns => bp_drawdowns
   procedure :: fitness => bp_fitness
   procedure :: dominates => bp_dominates
   procedure :: rolling_measure => bp_rolling_measure
   procedure :: summary_values => bp_summary_values
   procedure :: summary_labels => bp_summary_labels
   procedure :: summary => bp_summary
   procedure :: copy_params_from => bp_copy_params
   procedure :: effective_sample_weight => bp_effective_sample_weight
end type base_portfolio

!> a portfolio of assets with fixed weights (skfolio's Portfolio; FailedPortfolio when failed)
type, extends(base_portfolio) :: portfolio
   real(kind=dp), allocatable :: x(:, :)                      !< asset returns (n_obs, n_assets)
   real(kind=dp), allocatable :: weights(:)
   real(kind=dp), allocatable :: previous_weights(:)
   real(kind=dp), allocatable :: transaction_costs(:)
   real(kind=dp), allocatable :: management_fees(:)
   character(len=label_len), allocatable :: assets(:)
   real(kind=dp) :: total_cost = 0.0_dp
   real(kind=dp) :: total_fee = 0.0_dp
   logical :: weight_drift = .false.
   real(kind=dp), allocatable :: ending_weights(:)
   logical :: failed = .false.                                 !< a FailedPortfolio
   character(len=:), allocatable :: optimization_error
   character(len=:), allocatable :: fallback_chain             !< description of fallbacks used
contains
   procedure :: n_assets => pf_n_assets
   procedure :: nonzero_assets_index => pf_nonzero_assets_index
   procedure :: turnover => pf_turnover
   procedure :: weights_per_observation => pf_weights_per_observation
   procedure :: diversification => pf_diversification
   procedure :: sric => pf_sric
   procedure :: effective_number_assets => pf_effective_number_assets
   procedure :: expected_returns_from_assets => pf_expected_returns_from_assets
   procedure :: variance_from_assets => pf_variance_from_assets
   procedure :: contribution => pf_contribution
   procedure :: get_weight => pf_get_weight
   procedure :: with_weights => pf_with_weights
end type portfolio

!> a sequence of portfolios over consecutive periods (skfolio's MultiPeriodPortfolio)
type, extends(base_portfolio) :: multi_period_portfolio
   type(portfolio), allocatable :: portfolios(:)
   logical :: check_observations_order = .true.
contains
   procedure :: n_portfolios => mpp_n_portfolios
   procedure :: append => mpp_append
   procedure :: n_failed_portfolios => mpp_n_failed
   procedure :: n_fallback_portfolios => mpp_n_fallback
   procedure :: turnover => mpp_turnover
   procedure :: weights_per_observation => mpp_weights_per_observation
   procedure :: contribution => mpp_contribution
end type multi_period_portfolio

contains

! ================================================================ helpers

!> default asset names x0, x1, ...
function default_asset_names(n) result(names)
integer, intent(in) :: n
character(len=label_len) :: names(n)
integer :: i
do i = 1, n
   write (names(i), '(a,i0)') 'x', i - 1
end do
end function default_asset_names

!> default observation labels 0, 1, ...
function default_observations(n) result(obs)
integer, intent(in) :: n
character(len=label_len) :: obs(n)
integer :: i
do i = 1, n
   write (obs(i), '(i0)') i - 1
end do
end function default_observations

!> fitness_1 dominates fitness_2: no worse in every objective and better in at least one
pure logical function dominate(fitness_1, fitness_2)
real(kind=dp), intent(in) :: fitness_1(:), fitness_2(:)
integer :: i
dominate = .false.
do i = 1, size(fitness_1)
   if (fitness_1(i) > fitness_2(i)) then
      dominate = .true.
   else if (fitness_1(i) < fitness_2(i)) then
      dominate = .false.
      return
   end if
end do
end function dominate

!> number of decimals used when displaying x
integer function optimal_rounding_decimals(x) result(n)
real(kind=dp), intent(in) :: x
if (.not. is_finite(x) .or. abs(x) <= 1.0e-8_dp) then
   n = 2
else
   n = min(6, max(int(-log10(abs(x))) + 2, 2))
end if
end function optimal_rounding_decimals

!> a measure formatted as skfolio's format_measure (percent: times 100 with a % sign)
function format_measure(x, percent) result(s)
real(kind=dp), intent(in) :: x
logical, intent(in), optional :: percent
character(len=:), allocatable :: s
character(len=64) :: buf, fmt
real(kind=dp) :: xn
integer :: n
logical :: pc
pc = .false.
if (present(percent)) pc = percent
if (is_nan(x)) then
   s = 'nan'
   return
end if
if (.not. is_finite(x)) then
   s = merge('inf ', '-inf', x > 0.0_dp)
   s = trim(s)
   return
end if
xn = x
if (pc) xn = 100.0_dp*x
if (xn == 0.0_dp) then
   n = 0
else
   n = optimal_rounding_decimals(xn)
end if
write (fmt, '(a,i0,a)') '(f0.', n, ')'
write (buf, fmt) xn
s = trim(adjustl(buf))
if (s(1:1) == '.') s = '0'//s
if (len(s) >= 2) then
   if (s(1:2) == '-.') s = '-0'//s(2:)
end if
if (s(len(s):len(s)) == '.') s = s(1:len(s) - 1)
if (pc) s = s//'%'
end function format_measure

! ================================================================ base portfolio

integer function bp_n_observations(self)
class(base_portfolio), intent(in) :: self
bp_n_observations = 0
if (allocated(self%returns)) bp_n_observations = size(self%returns)
end function bp_n_observations

!> copy the measure parameters of another portfolio
subroutine bp_copy_params(self, other)
class(base_portfolio), intent(inout) :: self
class(base_portfolio), intent(in) :: other
self%annualization_factor = other%annualization_factor
self%risk_free_rate = other%risk_free_rate
self%compounded = other%compounded
self%has_min_acceptable_return = other%has_min_acceptable_return
self%min_acceptable_return = other%min_acceptable_return
self%value_at_risk_beta = other%value_at_risk_beta
self%entropic_risk_measure_theta = other%entropic_risk_measure_theta
self%entropic_risk_measure_beta = other%entropic_risk_measure_beta
self%cvar_beta = other%cvar_beta
self%evar_beta = other%evar_beta
self%drawdown_at_risk_beta = other%drawdown_at_risk_beta
self%cdar_beta = other%cdar_beta
self%edar_beta = other%edar_beta
if (allocated(other%fitness_measures)) self%fitness_measures = other%fitness_measures
end subroutine bp_copy_params

!> the sample weights in use (for a multi-period portfolio, combined from its portfolios);
!> has is false when observations are equally weighted
subroutine bp_effective_sample_weight(self, w, has)
class(base_portfolio), intent(in) :: self
real(kind=dp), allocatable, intent(out) :: w(:)
logical, intent(out) :: has
integer :: n, start, k, sz
has = allocated(self%sample_weight)
if (has) then
   w = self%sample_weight
   return
end if
select type (self)
type is (multi_period_portfolio)
   if (.not. allocated(self%portfolios)) return
   if (.not. any([(allocated(self%portfolios(k)%sample_weight), k=1, size(self%portfolios))])) &
      return
   n = self%n_observations()
   allocate (w(n))
   w = 1.0_dp/n
   start = 0
   do k = 1, size(self%portfolios)
      sz = self%portfolios(k)%n_observations()
      if (sz == 0) cycle
      if (allocated(self%portfolios(k)%sample_weight)) &
         w(start + 1:start + sz) = self%portfolios(k)%sample_weight*(real(sz, dp)/n)
      start = start + sz
   end do
   has = .true.
end select
end subroutine bp_effective_sample_weight

function bp_cumulative_returns(self) result(c)
class(base_portfolio), intent(in) :: self
real(kind=dp), allocatable :: c(:)
c = get_cumulative_returns(self%returns, self%compounded, 1.0_dp)
end function bp_cumulative_returns

function bp_drawdowns(self) result(d)
class(base_portfolio), intent(in) :: self
real(kind=dp), allocatable :: d(:)
d = get_drawdowns(self%returns, self%compounded)
end function bp_drawdowns

!> value of a non-ratio measure computed from returns r (with optional weights)
real(kind=dp) function base_measure_value(self, m, r, w, has_w) result(v)
class(base_portfolio), intent(in) :: self
integer, intent(in) :: m
real(kind=dp), intent(in) :: r(:)
real(kind=dp), intent(in) :: w(:)
logical, intent(in) :: has_w
real(kind=dp), allocatable :: dd(:)
integer :: mm
mm = m
if (is_annualized(m)) mm = non_annualized_measure(m)
select case (mm)
case (risk_max_drawdown, risk_average_drawdown, risk_cdar, risk_edar, risk_ulcer_index, &
   extra_drawdown_at_risk)
   dd = get_drawdowns(r, self%compounded)
end select
if (has_w) then
   select case (mm)
   case (perf_mean); v = mean(r, w)
   case (risk_variance); v = variance(r, sample_weight=w)
   case (risk_semi_variance)
      if (self%has_min_acceptable_return) then
         v = semi_variance(r, self%min_acceptable_return, w)
      else
         v = semi_variance(r, sample_weight=w)
      end if
   case (risk_standard_deviation); v = standard_deviation(r, w)
   case (risk_semi_deviation)
      if (self%has_min_acceptable_return) then
         v = semi_deviation(r, self%min_acceptable_return, w)
      else
         v = semi_deviation(r, sample_weight=w)
      end if
   case (risk_mean_absolute_deviation)
      if (self%has_min_acceptable_return) then
         v = mean_absolute_deviation(r, self%min_acceptable_return, w)
      else
         v = mean_absolute_deviation(r, sample_weight=w)
      end if
   case (risk_first_lower_partial_moment)
      if (self%has_min_acceptable_return) then
         v = first_lower_partial_moment(r, self%min_acceptable_return, w)
      else
         v = first_lower_partial_moment(r, sample_weight=w)
      end if
   case (risk_cvar); v = cvar(r, self%cvar_beta, w)
   case (risk_evar); v = evar(r, self%evar_beta, w)
   case (risk_worst_realization); v = worst_realization(r)
   case (risk_cdar); v = cdar(dd, self%cdar_beta, w)
   case (risk_max_drawdown); v = max_drawdown(dd)
   case (risk_average_drawdown); v = average_drawdown(dd, w)
   case (risk_edar); v = edar(dd, self%edar_beta, w)
   case (risk_ulcer_index); v = ulcer_index(dd, w)
   case (risk_gini_mean_difference); v = gini_mean_difference(r, w)
   case (extra_value_at_risk); v = value_at_risk(r, self%value_at_risk_beta, w)
   case (extra_drawdown_at_risk); v = drawdown_at_risk(dd, self%drawdown_at_risk_beta, w)
   case (extra_entropic_risk_measure)
      v = entropic_risk_measure(r, self%entropic_risk_measure_theta, &
         self%entropic_risk_measure_beta, w)
   case (extra_fourth_central_moment); v = fourth_central_moment(r, w)
   case (extra_fourth_lower_partial_moment)
      if (self%has_min_acceptable_return) then
         v = fourth_lower_partial_moment(r, self%min_acceptable_return, w)
      else
         v = fourth_lower_partial_moment(r, sample_weight=w)
      end if
   case (extra_skew); v = skew(r, w)
   case (extra_kurtosis); v = kurtosis(r, w)
   case default
      call raise_error(skf_value_error, 'not a measure: '//measure_value(m))
   end select
else
   select case (mm)
   case (perf_mean); v = mean(r)
   case (risk_variance); v = variance(r)
   case (risk_semi_variance)
      if (self%has_min_acceptable_return) then
         v = semi_variance(r, self%min_acceptable_return)
      else
         v = semi_variance(r)
      end if
   case (risk_standard_deviation); v = standard_deviation(r)
   case (risk_semi_deviation)
      if (self%has_min_acceptable_return) then
         v = semi_deviation(r, self%min_acceptable_return)
      else
         v = semi_deviation(r)
      end if
   case (risk_mean_absolute_deviation)
      if (self%has_min_acceptable_return) then
         v = mean_absolute_deviation(r, self%min_acceptable_return)
      else
         v = mean_absolute_deviation(r)
      end if
   case (risk_first_lower_partial_moment)
      if (self%has_min_acceptable_return) then
         v = first_lower_partial_moment(r, self%min_acceptable_return)
      else
         v = first_lower_partial_moment(r)
      end if
   case (risk_cvar); v = cvar(r, self%cvar_beta)
   case (risk_evar); v = evar(r, self%evar_beta)
   case (risk_worst_realization); v = worst_realization(r)
   case (risk_cdar); v = cdar(dd, self%cdar_beta)
   case (risk_max_drawdown); v = max_drawdown(dd)
   case (risk_average_drawdown); v = average_drawdown(dd)
   case (risk_edar); v = edar(dd, self%edar_beta)
   case (risk_ulcer_index); v = ulcer_index(dd)
   case (risk_gini_mean_difference); v = gini_mean_difference(r)
   case (extra_value_at_risk); v = value_at_risk(r, self%value_at_risk_beta)
   case (extra_drawdown_at_risk); v = drawdown_at_risk(dd, self%drawdown_at_risk_beta)
   case (extra_entropic_risk_measure)
      v = entropic_risk_measure(r, self%entropic_risk_measure_theta, &
         self%entropic_risk_measure_beta)
   case (extra_fourth_central_moment); v = fourth_central_moment(r)
   case (extra_fourth_lower_partial_moment)
      if (self%has_min_acceptable_return) then
         v = fourth_lower_partial_moment(r, self%min_acceptable_return)
      else
         v = fourth_lower_partial_moment(r)
      end if
   case (extra_skew); v = skew(r)
   case (extra_kurtosis); v = kurtosis(r)
   case default
      call raise_error(skf_value_error, 'not a measure: '//measure_value(m))
   end select
end if
select case (m)
case (perf_annualized_mean, risk_annualized_variance, risk_annualized_semi_variance)
   v = v*self%annualization_factor
case (risk_annualized_standard_deviation, risk_annualized_semi_deviation)
   v = v*sqrt(self%annualization_factor)
end select
end function base_measure_value

!> the value of any measure (perf, risk, extra risk or ratio) of the portfolio
recursive real(kind=dp) function bp_measure(self, m) result(v)
class(base_portfolio), intent(in) :: self
integer, intent(in) :: m
real(kind=dp), allocatable :: w(:)
real(kind=dp) :: excess, risk
logical :: has_w
if (self%n_observations() == 0) then
   v = nan()
   return
end if
call self%effective_sample_weight(w, has_w)
if (.not. allocated(w)) allocate (w(0))
if (is_ratio(m)) then
   excess = base_measure_value(self, perf_mean, self%returns, w, has_w) - self%risk_free_rate
   if (is_annualized(m)) excess = excess*self%annualization_factor
   risk = self%measure(linked_risk_measure(m))
   v = excess/risk
else
   v = base_measure_value(self, m, self%returns, w, has_w)
end if
end function bp_measure

!> fitness: the fitness measures, with risk measures negated
function bp_fitness(self) result(f)
class(base_portfolio), intent(in) :: self
real(kind=dp), allocatable :: f(:)
integer, allocatable :: fm(:)
integer :: k
if (allocated(self%fitness_measures)) then
   fm = self%fitness_measures
else
   fm = [perf_mean, risk_variance]
end if
allocate (f(size(fm)))
do k = 1, size(fm)
   f(k) = self%measure(fm(k))
   if (is_risk(fm(k))) f(k) = -f(k)
end do
end function bp_fitness

logical function bp_dominates(self, other)
class(base_portfolio), intent(in) :: self, other
bp_dominates = dominate(self%fitness(), other%fitness())
end function bp_dominates

!> rolling measure over windows of `window` observations (NaN where there are fewer than
!> min_periods valid observations, default window)
function bp_rolling_measure(self, m, window, min_periods) result(res)
class(base_portfolio), intent(in) :: self
integer, intent(in), optional :: m, window, min_periods
real(kind=dp), allocatable :: res(:)
real(kind=dp), allocatable :: w(:), r(:)
integer :: mm, win, minp, n, e, s, base, nonann
logical :: has_w, ratio, use_w
real(kind=dp) :: value
mm = ratio_sharpe_ratio
if (present(m)) mm = m
win = 30
if (present(window)) win = window
minp = win
if (present(min_periods)) minp = min_periods
if (win < 1 .or. minp < 1) call raise_error(skf_value_error, 'window must be a positive integer')
if (minp > win) call raise_error(skf_value_error, &
   'min_periods must be less than or equal to window')
nonann = mm
if (is_annualized(mm)) nonann = non_annualized_measure(mm)
ratio = is_ratio(mm)
base = nonann
if (ratio) base = linked_risk_measure(nonann)
call self%effective_sample_weight(w, has_w)
n = self%n_observations()
allocate (res(n))
res = nan()
! worst realization and max drawdown do not take sample weights
use_w = has_w .and. (ratio .or. .not. (base == risk_worst_realization .or. &
   base == risk_max_drawdown))
do e = 1, n
   s = max(1, e - win + 1)
   r = self%returns(s:e)
   if (count(is_finite(r)) < minp) cycle
   if (any(.not. is_finite(r) .and. .not. is_nan(r))) cycle
   if (use_w) then
      value = base_measure_value(self, base, r, w(s:e), .true.)
   else
      value = base_measure_value(self, base, r, [real(kind=dp) ::], .false.)
   end if
   if (ratio) then
      if (has_w) then
         value = (mean(r, w(s:e)) - self%risk_free_rate)/value
      else
         value = (mean(r) - self%risk_free_rate)/value
      end if
   end if
   res(e) = value
end do
select case (mm)
case (perf_annualized_mean, risk_annualized_variance, risk_annualized_semi_variance)
   res = res*self%annualization_factor
case (risk_annualized_standard_deviation, risk_annualized_semi_deviation, &
   ratio_annualized_sharpe_ratio, ratio_annualized_sortino_ratio)
   res = res*sqrt(self%annualization_factor)
end select
end function bp_rolling_measure

!> the measures shown by summary(), in skfolio's order
function summary_measures() result(ms)
integer, allocatable :: ms(:)
ms = [perf_measures, risk_measures, extra_risk_measures, ratio_measures]
end function summary_measures

!> the beta of a measure used in its summary label (0 if none)
real(kind=dp) function summary_beta(self, m) result(b)
class(base_portfolio), intent(in) :: self
integer, intent(in) :: m
integer :: base
base = m
if (is_ratio(m)) base = linked_risk_measure(m)
select case (base)
case (extra_value_at_risk); b = self%value_at_risk_beta
case (risk_cvar); b = self%cvar_beta
case (risk_evar); b = self%evar_beta
case (extra_drawdown_at_risk); b = self%drawdown_at_risk_beta
case (risk_cdar); b = self%cdar_beta
case (risk_edar); b = self%edar_beta
case (extra_entropic_risk_measure); b = self%entropic_risk_measure_beta
case default; b = -1.0_dp
end select
end function summary_beta

!> labels of the summary entries (e.g. 'CVaR at 95%')
function bp_summary_labels(self) result(labels)
class(base_portfolio), intent(in) :: self
character(len=64), allocatable :: labels(:)
integer, allocatable :: ms(:)
character(len=16) :: pct
real(kind=dp) :: b
integer :: k
ms = summary_measures()
allocate (labels(size(ms)))
do k = 1, size(ms)
   b = summary_beta(self, ms(k))
   if (b >= 0.0_dp) then
      write (pct, '(i0)') nint(100.0_dp*b)
      labels(k) = measure_label(ms(k))//' at '//trim(pct)//'%'
   else
      labels(k) = measure_label(ms(k))
   end if
end do
end function bp_summary_labels

!> values of the summary entries
function bp_summary_values(self) result(values)
class(base_portfolio), intent(in) :: self
real(kind=dp), allocatable :: values(:)
integer, allocatable :: ms(:)
integer :: k
ms = summary_measures()
allocate (values(size(ms)))
do k = 1, size(ms)
   values(k) = self%measure(ms(k))
end do
end function bp_summary_values

!> write the formatted summary (label: value) to unit (default standard output)
subroutine bp_summary(self, unit)
class(base_portfolio), intent(in) :: self
integer, intent(in), optional :: unit
character(len=64), allocatable :: labels(:)
real(kind=dp), allocatable :: values(:)
integer, allocatable :: ms(:)
logical :: percent
integer :: k, u
u = 6
if (present(unit)) u = unit
labels = self%summary_labels()
values = self%summary_values()
ms = summary_measures()
do k = 1, size(ms)
   percent = .not. (is_ratio(ms(k)) .or. ms(k) == risk_variance .or. &
      ms(k) == risk_semi_variance .or. ms(k) == extra_entropic_risk_measure .or. &
      ms(k) == risk_ulcer_index)
   write (u, '(a40,1x,a)') trim(labels(k)), format_measure(values(k), percent)
end do
select type (self)
type is (portfolio)
   write (u, '(a40,1x,g0)') 'Effective Number of Assets', self%effective_number_assets()
   write (u, '(a40,1x,i0)') 'Assets Number', self%n_assets()
type is (multi_period_portfolio)
   if (allocated(self%portfolios)) then
      write (u, '(a40,1x,f0.1)') 'Avg nb of Assets per Portfolio', &
         sum([(real(self%portfolios(k)%n_assets(), dp), k=1, size(self%portfolios))])/ &
         max(1, size(self%portfolios))
   end if
   write (u, '(a40,1x,i0)') 'Number of Portfolios', self%n_portfolios()
   write (u, '(a40,1x,i0)') 'Number of Failed Portfolios', self%n_failed_portfolios()
   write (u, '(a40,1x,i0)') 'Number of Fallback Portfolios', self%n_fallback_portfolios()
end select
end subroutine bp_summary

! ================================================================ portfolio

!> Build a portfolio from asset returns x(n_observations, n_assets) and weights.
!> transaction_costs and management_fees are per-asset rates (scalars: pass a constant
!> array); weight_drift lets the weights drift with the asset returns within the period.
function make_portfolio(x, weights, previous_weights, transaction_costs, management_fees, &
   risk_free_rate, name, tag, annualization_factor, fitness_measures, compounded, &
   weight_drift, sample_weight, min_acceptable_return, value_at_risk_beta, &
   entropic_risk_measure_theta, entropic_risk_measure_beta, cvar_beta, evar_beta, &
   drawdown_at_risk_beta, cdar_beta, edar_beta, assets, observations) result(p)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: weights(:), previous_weights(:), transaction_costs(:), &
   management_fees(:), risk_free_rate, annualization_factor, sample_weight(:), &
   min_acceptable_return, value_at_risk_beta, entropic_risk_measure_theta, &
   entropic_risk_measure_beta, cvar_beta, evar_beta, drawdown_at_risk_beta, cdar_beta, edar_beta
character(len=*), intent(in), optional :: name, tag, assets(:), observations(:)
integer, intent(in), optional :: fitness_measures(:)
logical, intent(in), optional :: compounded, weight_drift
type(portfolio) :: p
integer :: n_obs, n_assets
real(kind=dp), allocatable :: rets(:, :), pos(:, :), wealth(:)
n_obs = size(x, 1)
n_assets = size(x, 2)
p%x = x
if (present(assets)) then
   allocate (p%assets(size(assets)))
   p%assets = assets
else
   p%assets = default_asset_names(n_assets)
end if
if (present(observations)) then
   allocate (p%observations(size(observations)))
   p%observations = observations
else
   p%observations = default_observations(n_obs)
end if
if (present(name)) then
   p%name = name
else
   p%name = 'portfolio'
end if
if (present(tag)) p%tag = tag
if (present(risk_free_rate)) p%risk_free_rate = risk_free_rate
if (present(annualization_factor)) p%annualization_factor = annualization_factor
if (present(compounded)) p%compounded = compounded
if (present(weight_drift)) p%weight_drift = weight_drift
if (present(min_acceptable_return)) then
   p%has_min_acceptable_return = .true.
   p%min_acceptable_return = min_acceptable_return
end if
if (present(value_at_risk_beta)) p%value_at_risk_beta = value_at_risk_beta
if (present(entropic_risk_measure_theta)) p%entropic_risk_measure_theta = &
   entropic_risk_measure_theta
if (present(entropic_risk_measure_beta)) p%entropic_risk_measure_beta = entropic_risk_measure_beta
if (present(cvar_beta)) p%cvar_beta = cvar_beta
if (present(evar_beta)) p%evar_beta = evar_beta
if (present(drawdown_at_risk_beta)) p%drawdown_at_risk_beta = drawdown_at_risk_beta
if (present(cdar_beta)) p%cdar_beta = cdar_beta
if (present(edar_beta)) p%edar_beta = edar_beta
if (present(fitness_measures)) then
   p%fitness_measures = fitness_measures
else
   p%fitness_measures = [perf_mean, risk_variance]
end if
if (present(sample_weight)) then
   if (size(sample_weight) /= n_obs) call raise_error(skf_value_error, &
      'sample_weight must have one weight per observation')
   if (abs(sum(sample_weight) - 1.0_dp) > 1.001e-5_dp) call raise_error(skf_value_error, &
      'sample_weight must sum to one')
   p%sample_weight = sample_weight
end if
allocate (p%previous_weights(n_assets), p%transaction_costs(n_assets), &
   p%management_fees(n_assets))
p%previous_weights = 0.0_dp
p%transaction_costs = 0.0_dp
p%management_fees = 0.0_dp
if (present(previous_weights)) p%previous_weights = previous_weights
if (present(transaction_costs)) p%transaction_costs = transaction_costs
if (present(management_fees)) p%management_fees = management_fees
if (.not. present(weights)) then
   allocate (p%weights(n_assets), p%returns(n_obs))
   p%weights = nan()
   p%returns = nan()
   p%ending_weights = p%weights
   return
end if
if (size(weights) /= n_assets) call raise_error(skf_value_error, &
   'weights must have one weight per asset')
p%weights = weights
p%total_cost = sum(p%transaction_costs*abs(p%previous_weights - p%weights))
p%total_fee = sum(p%management_fees*p%weights)
rets = x
where (is_nan(rets)) rets = 0.0_dp
p%ending_weights = p%weights
if (p%weight_drift .and. n_obs > 0) then
   call position_values_and_wealth(rets, p%weights, pos, wealth)
   p%returns = wealth/[1.0_dp, wealth(1:n_obs - 1)] - 1.0_dp - p%total_cost - p%total_fee
   p%ending_weights = pos(n_obs, :)/wealth(n_obs)
else
   p%returns = matmul(rets, p%weights) - p%total_cost - p%total_fee
end if
end function make_portfolio

!> a FailedPortfolio: NaN weights and returns, keeping the error message
function make_failed_portfolio(x, name, tag, optimization_error, previous_weights, &
   transaction_costs, management_fees, assets, observations) result(p)
real(kind=dp), intent(in) :: x(:, :)
character(len=*), intent(in), optional :: name, tag, optimization_error, assets(:), &
   observations(:)
real(kind=dp), intent(in), optional :: previous_weights(:), transaction_costs(:), &
   management_fees(:)
type(portfolio) :: p
p = make_portfolio(x, previous_weights=previous_weights, transaction_costs=transaction_costs, &
   management_fees=management_fees, name=name, tag=tag, assets=assets, &
   observations=observations)
p%failed = .true.
if (present(optimization_error)) p%optimization_error = optimization_error
end function make_failed_portfolio

!> buy-and-hold position values and wealth (cash = 1 - sum(weights))
subroutine position_values_and_wealth(rets, weights, pos, wealth)
real(kind=dp), intent(in) :: rets(:, :), weights(:)
real(kind=dp), allocatable, intent(out) :: pos(:, :), wealth(:)
integer :: i, n
real(kind=dp) :: cash
n = size(rets, 1)
allocate (pos(n, size(weights)), wealth(n))
cash = 1.0_dp - sum(weights)
do i = 1, n
   if (i == 1) then
      pos(i, :) = (1.0_dp + rets(i, :))*weights
   else
      pos(i, :) = pos(i - 1, :)*(1.0_dp + rets(i, :))
   end if
   wealth(i) = sum(pos(i, :)) + cash
   if (wealth(i) <= 0.0_dp) call raise_error(skf_value_error, &
      'The portfolio wealth is non-positive, so the drifted weights are undefined')
end do
end subroutine position_values_and_wealth

integer function pf_n_assets(self)
class(portfolio), intent(in) :: self
pf_n_assets = 0
if (allocated(self%weights)) pf_n_assets = size(self%weights)
end function pf_n_assets

!> positions of the assets with a nonzero weight (|w| > 1e-5 or NaN)
function pf_nonzero_assets_index(self) result(idx)
class(portfolio), intent(in) :: self
integer, allocatable :: idx(:)
integer :: i
idx = pack([(i, i=1, size(self%weights))], is_nan(self%weights) .or. &
   abs(self%weights) > zero_threshold)
end function pf_nonzero_assets_index

real(kind=dp) function pf_turnover(self)
class(portfolio), intent(in) :: self
if (self%failed) then
   pf_turnover = nan()
else
   pf_turnover = sum(abs(self%weights - self%previous_weights))
end if
end function pf_turnover

!> weights at each observation: constant, or drifting when weight_drift is set
function pf_weights_per_observation(self) result(wp)
class(portfolio), intent(in) :: self
real(kind=dp), allocatable :: wp(:, :)
real(kind=dp), allocatable :: rets(:, :), pos(:, :), wealth(:)
integer :: n, i
n = self%n_observations()
allocate (wp(n, self%n_assets()))
if (self%failed) then
   wp = nan()
   return
end if
if (.not. self%weight_drift .or. n == 0) then
   do i = 1, n
      wp(i, :) = self%weights
   end do
   return
end if
rets = self%x
where (is_nan(rets)) rets = 0.0_dp
call position_values_and_wealth(rets, self%weights, pos, wealth)
wp(1, :) = self%weights
do i = 2, n
   wp(i, :) = pos(i - 1, :)/wealth(i - 1)
end do
end function pf_weights_per_observation

!> diversification ratio: weighted average asset volatility over portfolio volatility
real(kind=dp) function pf_diversification(self) result(d)
class(portfolio), intent(in) :: self
real(kind=dp), allocatable :: rets(:, :), sd(:)
if (self%failed) then
   d = nan()
   return
end if
rets = self%x
where (is_nan(rets)) rets = 0.0_dp
if (allocated(self%sample_weight)) then
   sd = standard_deviation(rets, self%sample_weight)
else
   sd = standard_deviation(rets)
end if
d = sum(self%weights*sd)/self%measure(risk_standard_deviation)
end function pf_diversification

!> Sharpe ratio information criterion
real(kind=dp) function pf_sric(self)
class(portfolio), intent(in) :: self
real(kind=dp) :: sr
sr = self%measure(ratio_sharpe_ratio)
pf_sric = sr - self%n_assets()/(self%n_observations()*sr)
end function pf_sric

real(kind=dp) function pf_effective_number_assets(self)
class(portfolio), intent(in) :: self
pf_effective_number_assets = effective_number_assets(self%weights)
end function pf_effective_number_assets

real(kind=dp) function pf_expected_returns_from_assets(self, assets_expected_returns)
class(portfolio), intent(in) :: self
real(kind=dp), intent(in) :: assets_expected_returns(:)
pf_expected_returns_from_assets = sum(self%weights*assets_expected_returns) - self%total_cost &
   - self%total_fee
end function pf_expected_returns_from_assets

real(kind=dp) function pf_variance_from_assets(self, assets_covariance)
class(portfolio), intent(in) :: self
real(kind=dp), intent(in) :: assets_covariance(:, :)
pf_variance_from_assets = dot_product(self%weights, matmul(assets_covariance, self%weights))
end function pf_variance_from_assets

!> a copy of the portfolio with other weights (same data and parameters)
function pf_with_weights(self, weights) result(q)
class(portfolio), intent(in) :: self
real(kind=dp), intent(in) :: weights(:)
type(portfolio) :: q
if (allocated(self%sample_weight)) then
   q = make_portfolio(self%x, weights, self%previous_weights, self%transaction_costs, &
      self%management_fees, name=self%name, weight_drift=self%weight_drift, &
      sample_weight=self%sample_weight, assets=self%assets, observations=self%observations)
else
   q = make_portfolio(self%x, weights, self%previous_weights, self%transaction_costs, &
      self%management_fees, name=self%name, weight_drift=self%weight_drift, &
      assets=self%assets, observations=self%observations)
end if
call q%copy_params_from(self)
if (allocated(self%tag)) q%tag = self%tag
end function pf_with_weights

!> contribution of each asset to a measure: w_i * d(measure)/d(w_i) by central differences
function pf_contribution(self, m, spacing) result(c)
class(portfolio), intent(in) :: self
integer, intent(in) :: m
real(kind=dp), intent(in), optional :: spacing
real(kind=dp), allocatable :: c(:)
real(kind=dp), allocatable :: w(:)
type(portfolio) :: up, down
real(kind=dp) :: h
integer :: i
h = default_contribution_spacing
if (present(spacing)) h = spacing
allocate (c(self%n_assets()))
if (self%failed) then
   c = nan()
   return
end if
c = 0.0_dp
do i = 1, self%n_assets()
   if (self%weights(i) == 0.0_dp) cycle
   w = self%weights
   w(i) = w(i) + h
   up = self%with_weights(w)
   w(i) = w(i) - 2.0_dp*h
   down = self%with_weights(w)
   c(i) = (up%measure(m) - down%measure(m))/(2.0_dp*h)*self%weights(i)
end do
end function pf_contribution

!> weight of the named asset
real(kind=dp) function pf_get_weight(self, asset) result(w)
class(portfolio), intent(in) :: self
character(len=*), intent(in) :: asset
integer :: i
do i = 1, size(self%assets)
   if (self%assets(i) == asset) then
      w = self%weights(i)
      return
   end if
end do
call raise_error(skf_value_error, trim(asset)//' is not a valid asset name.')
end function pf_get_weight

! ================================================================ multi-period portfolio

!> build a multi-period portfolio from consecutive portfolios
function make_multi_period_portfolio(portfolios, name, tag, risk_free_rate, &
   annualization_factor, fitness_measures, compounded, sample_weight, min_acceptable_return, &
   value_at_risk_beta, entropic_risk_measure_theta, entropic_risk_measure_beta, cvar_beta, &
   evar_beta, drawdown_at_risk_beta, cdar_beta, edar_beta, check_observations_order) result(mp)
type(portfolio), intent(in), optional :: portfolios(:)
character(len=*), intent(in), optional :: name, tag
real(kind=dp), intent(in), optional :: risk_free_rate, annualization_factor, sample_weight(:), &
   min_acceptable_return, value_at_risk_beta, entropic_risk_measure_theta, &
   entropic_risk_measure_beta, cvar_beta, evar_beta, drawdown_at_risk_beta, cdar_beta, edar_beta
integer, intent(in), optional :: fitness_measures(:)
logical, intent(in), optional :: compounded, check_observations_order
type(multi_period_portfolio) :: mp
if (present(name)) then
   mp%name = name
else
   mp%name = 'multi_period_portfolio'
end if
if (present(tag)) mp%tag = tag
if (present(risk_free_rate)) mp%risk_free_rate = risk_free_rate
if (present(annualization_factor)) mp%annualization_factor = annualization_factor
if (present(compounded)) mp%compounded = compounded
if (present(min_acceptable_return)) then
   mp%has_min_acceptable_return = .true.
   mp%min_acceptable_return = min_acceptable_return
end if
if (present(value_at_risk_beta)) mp%value_at_risk_beta = value_at_risk_beta
if (present(entropic_risk_measure_theta)) mp%entropic_risk_measure_theta = &
   entropic_risk_measure_theta
if (present(entropic_risk_measure_beta)) mp%entropic_risk_measure_beta = &
   entropic_risk_measure_beta
if (present(cvar_beta)) mp%cvar_beta = cvar_beta
if (present(evar_beta)) mp%evar_beta = evar_beta
if (present(drawdown_at_risk_beta)) mp%drawdown_at_risk_beta = drawdown_at_risk_beta
if (present(cdar_beta)) mp%cdar_beta = cdar_beta
if (present(edar_beta)) mp%edar_beta = edar_beta
if (present(check_observations_order)) mp%check_observations_order = check_observations_order
if (present(fitness_measures)) then
   mp%fitness_measures = fitness_measures
else
   mp%fitness_measures = [perf_mean, risk_variance]
end if
allocate (mp%portfolios(0), mp%returns(0), mp%observations(0))
if (present(portfolios)) then
   call mp%append(portfolios)
end if
if (present(sample_weight)) then
   if (size(sample_weight) /= mp%n_observations()) call raise_error(skf_value_error, &
      'sample_weight must have one weight per observation')
   mp%sample_weight = sample_weight
end if
end function make_multi_period_portfolio

integer function mpp_n_portfolios(self)
class(multi_period_portfolio), intent(in) :: self
mpp_n_portfolios = 0
if (allocated(self%portfolios)) mpp_n_portfolios = size(self%portfolios)
end function mpp_n_portfolios

!> append portfolios (their observations must follow the existing ones)
subroutine mpp_append(self, portfolios)
class(multi_period_portfolio), intent(inout) :: self
type(portfolio), intent(in) :: portfolios(:)
integer :: k
if (.not. allocated(self%portfolios)) allocate (self%portfolios(0))
if (.not. allocated(self%returns)) allocate (self%returns(0), self%observations(0))
do k = 1, size(portfolios)
   if (portfolios(k)%n_observations() > 0) then
      if (self%check_observations_order .and. size(self%observations) > 0) then
         if (llt_obs(portfolios(k)%observations(1), &
            self%observations(size(self%observations)))) &
            call raise_error(skf_value_error, 'Portfolios observations should not overlap')
      end if
      self%returns = [self%returns, portfolios(k)%returns]
      self%observations = [self%observations, portfolios(k)%observations]
   end if
   self%portfolios = [self%portfolios, portfolios(k)]
end do
contains
!> a <= b for observation labels: numerically when both are integers, else as strings
logical function llt_obs(a, b)
character(len=*), intent(in) :: a, b
integer :: ia, ib, s1, s2
read (a, *, iostat=s1) ia
read (b, *, iostat=s2) ib
if (s1 == 0 .and. s2 == 0 .and. verify(trim(adjustl(a)), '0123456789') == 0 .and. &
   verify(trim(adjustl(b)), '0123456789') == 0) then
   llt_obs = ia <= ib
else
   llt_obs = lle(a, b)
end if
end function llt_obs
end subroutine mpp_append

integer function mpp_n_failed(self)
class(multi_period_portfolio), intent(in) :: self
integer :: k
mpp_n_failed = 0
do k = 1, self%n_portfolios()
   if (self%portfolios(k)%failed) mpp_n_failed = mpp_n_failed + 1
end do
end function mpp_n_failed

integer function mpp_n_fallback(self)
class(multi_period_portfolio), intent(in) :: self
integer :: k
mpp_n_fallback = 0
do k = 1, self%n_portfolios()
   if (allocated(self%portfolios(k)%fallback_chain)) mpp_n_fallback = mpp_n_fallback + 1
end do
end function mpp_n_fallback

!> turnover of each (non-empty) portfolio
function mpp_turnover(self) result(t)
class(multi_period_portfolio), intent(in) :: self
real(kind=dp), allocatable :: t(:)
integer :: k
allocate (t(0))
do k = 1, self%n_portfolios()
   if (self%portfolios(k)%n_observations() > 0) t = [t, self%portfolios(k)%turnover()]
end do
end function mpp_turnover

!> weights per observation over all periods, on the union of the assets (assets(:) returns
!> their names); assets absent from a period have weight 0, failed periods NaN
subroutine mpp_weights_per_observation(self, assets, wp)
class(multi_period_portfolio), intent(in) :: self
character(len=label_len), allocatable, intent(out) :: assets(:)
real(kind=dp), allocatable, intent(out) :: wp(:, :)
real(kind=dp), allocatable :: w(:, :)
integer :: k, j, a, start, n
allocate (assets(0))
do k = 1, self%n_portfolios()
   do j = 1, size(self%portfolios(k)%assets)
      if (.not. any(assets == self%portfolios(k)%assets(j))) &
         assets = [assets, self%portfolios(k)%assets(j)]
   end do
end do
allocate (wp(self%n_observations(), size(assets)))
wp = 0.0_dp
start = 0
do k = 1, self%n_portfolios()
   n = self%portfolios(k)%n_observations()
   if (n == 0) cycle
   if (self%portfolios(k)%failed) then
      wp(start + 1:start + n, :) = nan()
   else
      w = self%portfolios(k)%weights_per_observation()
      do j = 1, size(self%portfolios(k)%assets)
         a = findloc(assets, self%portfolios(k)%assets(j), dim=1)
         wp(start + 1:start + n, a) = w(:, j)
      end do
   end if
   start = start + n
end do
end subroutine mpp_weights_per_observation

!> contribution of each asset to a measure in each period: c(n_union_assets, n_portfolios)
subroutine mpp_contribution(self, m, assets, c, spacing)
class(multi_period_portfolio), intent(in) :: self
integer, intent(in) :: m
character(len=label_len), allocatable, intent(out) :: assets(:)
real(kind=dp), allocatable, intent(out) :: c(:, :)
real(kind=dp), intent(in), optional :: spacing
real(kind=dp), allocatable :: ck(:)
integer :: k, j, a
allocate (assets(0))
do k = 1, self%n_portfolios()
   do j = 1, size(self%portfolios(k)%assets)
      if (.not. any(assets == self%portfolios(k)%assets(j))) &
         assets = [assets, self%portfolios(k)%assets(j)]
   end do
end do
allocate (c(size(assets), self%n_portfolios()))
c = 0.0_dp
do k = 1, self%n_portfolios()
   ck = self%portfolios(k)%contribution(m, spacing)
   do j = 1, size(ck)
      a = findloc(assets, self%portfolios(k)%assets(j), dim=1)
      c(a, k) = ck(j)
   end do
end do
end subroutine mpp_contribution

end module skf_portfolio

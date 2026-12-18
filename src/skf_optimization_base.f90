!> Translation of skfolio/optimization/_base.py: the base type of all portfolio optimization
!> estimators, with skfolio's error handling (fallback chain, raise_on_failure), predict
!> (a Portfolio, or a Population for several weight vectors) and score.
module skf_optimization_base
use skf_kinds, only: dp, nan, is_finite, raise_error, skf_value_error, skf_optimization_error, &
   skf_warn
use skf_io, only: label_len
use skf_measures, only: ratio_sharpe_ratio
use skf_portfolio, only: portfolio, make_portfolio, make_failed_portfolio
use skf_population, only: population
use skf_prior_base, only: return_distribution
implicit none
private
public :: base_optimization, portfolio_params

!> parameters passed to the portfolios built by predict (skfolio's portfolio_params)
type :: portfolio_params
   character(len=:), allocatable :: name, tag
   real(kind=dp) :: annualization_factor = 252.0_dp
   logical :: compounded = .false.
   logical :: weight_drift = .false.
   logical :: has_risk_free_rate = .false.
   real(kind=dp) :: risk_free_rate = 0.0_dp
   logical :: has_min_acceptable_return = .false.
   real(kind=dp) :: min_acceptable_return = 0.0_dp
   real(kind=dp) :: cvar_beta = 0.95_dp, evar_beta = 0.95_dp, cdar_beta = 0.95_dp, &
      edar_beta = 0.95_dp, value_at_risk_beta = 0.95_dp, drawdown_at_risk_beta = 0.95_dp, &
      entropic_risk_measure_theta = 1.0_dp, entropic_risk_measure_beta = 0.95_dp
   integer, allocatable :: fitness_measures(:)
end type portfolio_params

type, abstract :: base_optimization
   ! parameters
   type(portfolio_params) :: portfolio_params
   !> fallback estimator tried when the fit fails (its own fallback continues the chain, as
   !> skfolio's list of fallbacks); then previous weights if fallback_previous_weights
   class(base_optimization), allocatable :: fallback
   logical :: fallback_previous_weights = .false.
   real(kind=dp), allocatable :: previous_weights(:)
   real(kind=dp), allocatable :: transaction_costs(:)
   real(kind=dp), allocatable :: management_fees(:)
   logical :: raise_on_failure = .true.
   ! fitted attributes
   real(kind=dp), allocatable :: weights(:)          !< unallocated when the fit failed
   real(kind=dp), allocatable :: weights_2d(:, :)    !< several portfolios (n_portfolios, n_assets)
   character(len=:), allocatable :: error
   character(len=:), allocatable :: fallback_chain
   integer :: n_features_in = 0
   character(len=label_len), allocatable :: feature_names_in(:)
   logical, allocatable :: investable_mask(:)
contains
   procedure(fit_impl_iface), deferred :: fit_impl
   procedure(name_iface), deferred :: class_name
   procedure :: fit => opt_fit
   procedure :: predict => opt_predict
   procedure :: predict_population => opt_predict_population
   procedure :: score => opt_score
   procedure :: fitted => opt_fitted
   procedure :: clean_previous_weights => opt_clean_previous_weights
   procedure :: expand_weights => opt_expand_weights
   procedure :: needs_previous_weights => opt_needs_previous_weights
end type base_optimization

abstract interface
   !> the estimator's own fit: set self%weights (or weights_2d); on failure set stat /= 0 and
   !> errmsg instead of stopping
   subroutine fit_impl_iface(self, x, y, stat, errmsg)
      import :: base_optimization, dp
      class(base_optimization), intent(inout) :: self
      real(kind=dp), intent(in) :: x(:, :)
      real(kind=dp), intent(in), optional :: y(:, :)
      integer, intent(out) :: stat
      character(len=:), allocatable, intent(out) :: errmsg
   end subroutine fit_impl_iface
   function name_iface(self) result(s)
      import :: base_optimization
      class(base_optimization), intent(in) :: self
      character(len=:), allocatable :: s
   end function name_iface
end interface

contains

!> fit on asset returns x(n_observations, n_assets) (and optional factor returns y), applying
!> the fallback chain on failure; with raise_on_failure false a failure leaves the weights
!> unallocated and sets error instead of stopping
recursive subroutine opt_fit(self, x, y, stat)
class(base_optimization), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out), optional :: stat
character(len=:), allocatable :: msg, last
integer :: st
class(base_optimization), allocatable :: fb
if (present(stat)) stat = 0
if (allocated(self%error)) deallocate (self%error)
if (allocated(self%fallback_chain)) deallocate (self%fallback_chain)
if (allocated(self%weights)) deallocate (self%weights)
if (allocated(self%weights_2d)) deallocate (self%weights_2d)
if (allocated(self%investable_mask)) deallocate (self%investable_mask)
self%n_features_in = size(x, 2)
call self%fit_impl(x, y, st, msg)
if (st == 0) then
   if (allocated(self%weights)) then
      if (.not. all(is_finite(self%weights))) then
         st = skf_optimization_error
         msg = 'Allocation produced non-finite weights.'
         deallocate (self%weights)
      end if
   end if
end if
if (st == 0) return
last = msg
if (allocated(self%fallback) .or. self%fallback_previous_weights) &
   self%fallback_chain = self%class_name()//': '//msg
if (allocated(self%fallback)) then
   allocate (fb, source=self%fallback)
   if (allocated(self%previous_weights)) fb%previous_weights = self%previous_weights
   fb%raise_on_failure = .false.
   call fb%fit(x, y)
   if (allocated(fb%fallback_chain)) then
      self%fallback_chain = self%fallback_chain//'; '//fb%fallback_chain
   else if (allocated(fb%weights)) then
      self%fallback_chain = self%fallback_chain//'; '//fb%class_name()//': success'
   end if
   if (allocated(fb%weights)) then
      self%weights = fb%weights
      return
   end if
   last = 'Fallback estimator returned no weights.'
   if (allocated(fb%error)) last = fb%error
end if
if (self%fallback_previous_weights) then
   if (.not. allocated(self%previous_weights)) then
      last = "Fallback 'previous_weights' requested, but 'previous_weights' is None."
      self%fallback_chain = self%fallback_chain//'; previous_weights: '//last
   else
      self%weights = self%previous_weights
      if (allocated(self%investable_mask)) then
         where (.not. self%investable_mask) self%weights = 0.0_dp
      end if
      self%fallback_chain = self%fallback_chain//'; previous_weights: success'
      return
   end if
end if
self%error = last
if (self%raise_on_failure) then
   call raise_error(skf_optimization_error, self%class_name()//'.fit failed: '//last, stat)
   return
end if
call skf_warn(self%class_name()//'.fit failed: '//last//'. Because raise_on_failure=False, '// &
   'weights_ is set to None.')
if (present(stat)) stat = skf_optimization_error
end subroutine opt_fit

logical function opt_fitted(self)
class(base_optimization), intent(in) :: self
opt_fitted = allocated(self%weights) .or. allocated(self%weights_2d)
end function opt_fitted

!> previous weights as a full vector (zeros when not given)
function opt_clean_previous_weights(self, n_assets) result(w)
class(base_optimization), intent(in) :: self
integer, intent(in) :: n_assets
real(kind=dp), allocatable :: w(:)
allocate (w(n_assets))
w = 0.0_dp
if (allocated(self%previous_weights)) then
   if (size(self%previous_weights) /= n_assets) call raise_error(skf_value_error, &
      'previous_weights must have one weight per asset')
   w = self%previous_weights
end if
end function opt_clean_previous_weights

!> weights of the investable assets expanded to the full universe (zeros elsewhere)
function opt_expand_weights(self, w) result(full)
class(base_optimization), intent(in) :: self
real(kind=dp), intent(in) :: w(:)
real(kind=dp), allocatable :: full(:)
integer :: i, k
if (.not. allocated(self%investable_mask)) then
   full = w
   return
end if
allocate (full(size(self%investable_mask)))
full = 0.0_dp
k = 0
do i = 1, size(full)
   if (self%investable_mask(i)) then
      k = k + 1
      full(i) = w(k)
   end if
end do
end function opt_expand_weights

recursive logical function opt_needs_previous_weights(self) result(needs)
class(base_optimization), intent(in) :: self
needs = self%portfolio_params%weight_drift
if (allocated(self%transaction_costs)) needs = needs .or. any(self%transaction_costs /= 0.0_dp)
if (self%fallback_previous_weights) needs = .true.
if (allocated(self%fallback)) needs = needs .or. self%fallback%needs_previous_weights()
end function opt_needs_previous_weights

!> build a portfolio with the given weights (or a failed one) on returns x
function build_portfolio(self, x, w, name, sample_weight, failed) result(p)
class(base_optimization), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in) :: w(:)
character(len=*), intent(in) :: name
real(kind=dp), intent(in), optional :: sample_weight(:)
logical, intent(in) :: failed
type(portfolio) :: p
type(portfolio_params) :: pp
real(kind=dp), allocatable :: prev(:), tc(:), fees(:)
real(kind=dp) :: rf
integer :: n
pp = self%portfolio_params
n = size(x, 2)
prev = self%clean_previous_weights(n)
allocate (tc(n), fees(n))
tc = 0.0_dp
fees = 0.0_dp
if (allocated(self%transaction_costs)) tc = self%transaction_costs
if (allocated(self%management_fees)) fees = self%management_fees
rf = 0.0_dp
if (pp%has_risk_free_rate) rf = pp%risk_free_rate
if (failed) then
   p = make_failed_portfolio(x, name=name, optimization_error=self%error, &
      previous_weights=prev, transaction_costs=tc, management_fees=fees)
else
   p = make_portfolio(x, w, prev, tc, fees, risk_free_rate=rf, name=name, &
      annualization_factor=pp%annualization_factor, compounded=pp%compounded, &
      weight_drift=pp%weight_drift, sample_weight=sample_weight, &
      value_at_risk_beta=pp%value_at_risk_beta, cvar_beta=pp%cvar_beta, &
      evar_beta=pp%evar_beta, cdar_beta=pp%cdar_beta, edar_beta=pp%edar_beta, &
      drawdown_at_risk_beta=pp%drawdown_at_risk_beta, &
      entropic_risk_measure_theta=pp%entropic_risk_measure_theta, &
      entropic_risk_measure_beta=pp%entropic_risk_measure_beta)
   if (pp%has_min_acceptable_return) then
      p%has_min_acceptable_return = .true.
      p%min_acceptable_return = pp%min_acceptable_return
   end if
   if (allocated(pp%fitness_measures)) p%fitness_measures = pp%fitness_measures
end if
if (allocated(pp%tag)) p%tag = pp%tag
if (allocated(self%feature_names_in)) then
   if (size(self%feature_names_in) == n) p%assets = self%feature_names_in
end if
if (allocated(self%fallback_chain)) p%fallback_chain = self%fallback_chain
end function build_portfolio

!> the portfolio of the fitted weights on returns x (a FailedPortfolio when the fit failed)
function opt_predict(self, x, sample_weight, observations) result(p)
class(base_optimization), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
character(len=*), intent(in), optional :: observations(:)
type(portfolio) :: p
character(len=:), allocatable :: name
real(kind=dp), allocatable :: w(:)
if (allocated(self%portfolio_params%name)) then
   name = self%portfolio_params%name
else
   name = self%class_name()
end if
if (allocated(self%weights)) then
   w = self%weights
   if (size(w) /= size(x, 2)) call raise_error(skf_value_error, &
      'X has a different number of assets than the fitted weights')
   p = build_portfolio(self, x, w, name, sample_weight, .false.)
else
   allocate (w(size(x, 2)))
   w = nan()
   p = build_portfolio(self, x, w, name, sample_weight, .true.)
end if
if (present(observations)) then
   if (size(observations) == size(x, 1)) p%observations = observations
end if
end function opt_predict

!> one portfolio per row of weights_2d (e.g. an efficient frontier), named "ptf<i> - <name>"
function opt_predict_population(self, x, sample_weight) result(pop)
class(base_optimization), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
type(population) :: pop
character(len=:), allocatable :: name
character(len=32) :: buf
integer :: i
logical :: failed
if (allocated(self%portfolio_params%name)) then
   name = self%portfolio_params%name
else
   name = self%class_name()
end if
allocate (pop%items(0))
if (.not. allocated(self%weights_2d)) then
   call pop%append(self%predict(x, sample_weight))
   return
end if
do i = 1, size(self%weights_2d, 1)
   write (buf, '(a,i0)') 'ptf', i - 1
   failed = all(.not. is_finite(self%weights_2d(i, :)))
   call pop%append(build_portfolio(self, x, self%weights_2d(i, :), trim(buf)//' - '//name, &
      sample_weight, failed))
end do
end function opt_predict_population

!> Sharpe ratio of the predicted portfolio (mean Sharpe ratio for several portfolios)
real(kind=dp) function opt_score(self, x) result(s)
class(base_optimization), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
type(portfolio) :: p
type(population) :: pop
if (allocated(self%weights_2d)) then
   pop = self%predict_population(x)
   s = pop%measures_mean(ratio_sharpe_ratio)
else
   p = self%predict(x)
   s = p%measure(ratio_sharpe_ratio)
end if
end function opt_score

end module skf_optimization_base

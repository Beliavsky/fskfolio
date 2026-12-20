!> Translation of skfolio/optimization/convex/_mean_risk.py: MeanRisk, the mean-risk
!> optimization (minimize risk, maximize return, maximize utility, maximize ratio through the
!> Charnes-Cooper homogenization) for every risk measure, with risk limits (max_<measure>),
!> minimum returns, efficient frontiers, tracking-error and turnover constraints and the
!> robust variants with expected-return and covariance uncertainty sets.
!>
!> Risk limits and min_return are arrays: size 1 for a single optimization, size k (equal
!> sizes) for k optimizations whose weights are stored in weights_2d.
module skf_mean_risk
use skf_kinds, only: dp, nan, is_finite, raise_error, skf_value_error, skf_optimization_error, &
   skf_warn
use skf_measures, only: risk_variance, risk_semi_variance, risk_standard_deviation, &
   risk_semi_deviation, risk_mean_absolute_deviation, risk_cvar, risk_evar, &
   risk_worst_realization, risk_cdar, risk_max_drawdown, risk_average_drawdown, risk_edar, &
   risk_first_lower_partial_moment, risk_ulcer_index, risk_gini_mean_difference
use skf_prior_base, only: return_distribution
use skf_conic_builder, only: affine, aff_zero, aff_add, aff_sub, aff_scale
use skf_convex_base
implicit none
private
public :: mean_risk, mean_risk_fit

!> MeanRisk
type, extends(convex_optimization) :: mean_risk
   integer :: objective_function = objective_minimize_risk
   real(kind=dp) :: risk_aversion = 1.0_dp
   integer :: efficient_frontier_size = 0              !< 0: None
   real(kind=dp), allocatable :: min_return(:)
   real(kind=dp) :: max_tracking_error = none
   real(kind=dp) :: max_turnover = none
   real(kind=dp), allocatable :: max_mean_absolute_deviation(:), &
      max_first_lower_partial_moment(:), max_variance(:), max_standard_deviation(:), &
      max_semi_variance(:), max_semi_deviation(:), max_worst_realization(:), max_cvar(:), &
      max_evar(:), max_max_drawdown(:), max_average_drawdown(:), max_cdar(:), max_edar(:), &
      max_ulcer_index(:), max_gini_mean_difference(:)
contains
   procedure :: fit_impl => mean_risk_fit
   procedure :: class_name => mr_class_name
   procedure :: return_coefficients => mr_return_coefficients
   procedure :: risk_limit => mr_risk_limit
end type mean_risk

!> risk measures in skfolio's enum order (non-annualized)
integer, parameter :: measures(15) = [risk_variance, risk_semi_variance, &
   risk_standard_deviation, risk_semi_deviation, risk_mean_absolute_deviation, risk_cvar, &
   risk_evar, risk_worst_realization, risk_cdar, risk_max_drawdown, risk_average_drawdown, &
   risk_edar, risk_first_lower_partial_moment, risk_ulcer_index, risk_gini_mean_difference]

contains

function mr_class_name(self) result(s)
class(mean_risk), intent(in) :: self
character(len=:), allocatable :: s
s = 'MeanRisk'
end function mr_class_name

!> the linear expected-return coefficients (unallocated: mu or overwrite_expected_return)
subroutine mr_return_coefficients(self, rd, c)
class(mean_risk), intent(in) :: self
type(return_distribution), intent(in) :: rd
real(kind=dp), allocatable, intent(out) :: c(:)
end subroutine mr_return_coefficients

!> the max_<measure> limits of a measure (unallocated: None)
subroutine mr_risk_limit(self, measure, v)
class(mean_risk), intent(in) :: self
integer, intent(in) :: measure
real(kind=dp), allocatable, intent(out) :: v(:)
select case (measure)
case (risk_mean_absolute_deviation)
   if (allocated(self%max_mean_absolute_deviation)) v = self%max_mean_absolute_deviation
case (risk_first_lower_partial_moment)
   if (allocated(self%max_first_lower_partial_moment)) v = self%max_first_lower_partial_moment
case (risk_variance)
   if (allocated(self%max_variance)) v = self%max_variance
case (risk_standard_deviation)
   if (allocated(self%max_standard_deviation)) v = self%max_standard_deviation
case (risk_semi_variance)
   if (allocated(self%max_semi_variance)) v = self%max_semi_variance
case (risk_semi_deviation)
   if (allocated(self%max_semi_deviation)) v = self%max_semi_deviation
case (risk_worst_realization)
   if (allocated(self%max_worst_realization)) v = self%max_worst_realization
case (risk_cvar)
   if (allocated(self%max_cvar)) v = self%max_cvar
case (risk_evar)
   if (allocated(self%max_evar)) v = self%max_evar
case (risk_max_drawdown)
   if (allocated(self%max_max_drawdown)) v = self%max_max_drawdown
case (risk_average_drawdown)
   if (allocated(self%max_average_drawdown)) v = self%max_average_drawdown
case (risk_cdar)
   if (allocated(self%max_cdar)) v = self%max_cdar
case (risk_edar)
   if (allocated(self%max_edar)) v = self%max_edar
case (risk_ulcer_index)
   if (allocated(self%max_ulcer_index)) v = self%max_ulcer_index
case (risk_gini_mean_difference)
   if (allocated(self%max_gini_mean_difference)) v = self%max_gini_mean_difference
end select
end subroutine mr_risk_limit

!> value k of a parameter array (size 1: broadcast)
pure real(kind=dp) function pick(a, k)
real(kind=dp), intent(in) :: a(:)
integer, intent(in) :: k
if (size(a) == 1) then
   pick = a(1)
else
   pick = a(k)
end if
end function pick

!> MeanRisk's fit (also used by MaximumDiversification and BenchmarkTracker)
recursive subroutine mean_risk_fit(self, x, y, stat, errmsg)
class(mean_risk), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
type(return_distribution) :: rd
real(kind=dp), allocatable :: lim(:), frontier(:), w(:), wall(:, :)
real(kind=dp) :: er
integer :: n_opt, k, i, nfail, status
character(len=:), allocatable :: msg, last
logical :: has_mu_us, has_cov_us
stat = 0
! validation
call self%validate_convex(stat, errmsg)
if (stat /= 0) return
if (self%objective_function < 1 .or. self%objective_function > 4) then
   call fail('objective_function is not valid')
   return
end if
if (self%objective_function == objective_maximize_utility .and. &
   (.not. is_finite(self%risk_aversion) .or. self%risk_aversion < 0.0_dp)) then
   call fail('risk_aversion must be a non-negative real number')
   return
end if
if (allocated(self%covariance_uncertainty_set_estimator)) then
   if (self%risk_measure /= risk_variance .and. .not. allocated(self%max_variance)) then
      call fail('`covariance_uncertainty_set_estimator` requires `risk_measure=RiskMeasure.'// &
         'VARIANCE` or a `max_variance` constraint.')
      return
   end if
end if
if (self%efficient_frontier_size /= 0) then
   if (self%efficient_frontier_size <= 1) then
      call fail('`efficient_frontier_size` must be strictly greater than one')
      return
   end if
   if (self%objective_function /= objective_minimize_risk) then
      call fail('`efficient_frontier_size` must be used only with `objective_function = '// &
         'ObjectiveFunction.MINIMIZE_RISK`')
      return
   end if
end if
! risk limits and number of optimizations
n_opt = 1
do i = 1, size(measures)
   call self%risk_limit(measures(i), lim)
   if (.not. allocated(lim)) cycle
   if (size(lim) == 0) then
      call fail('Parameter arrays must be nonempty and have the same length.')
      return
   end if
   if (any(.not. is_finite(lim)) .or. any(lim < 0.0_dp)) then
      call fail('`max_<measure>` must contain finite, non-negative real values.')
      return
   end if
   if (.not. update_n(size(lim))) return
end do
if (allocated(self%min_return)) then
   if (.not. update_n(size(self%min_return))) return
end if
if (self%efficient_frontier_size /= 0 .and. n_opt > 1) then
   call fail('`efficient_frontier_size` requires scalar values for `min_return` and all '// &
      'risk limits.')
   return
end if
if (.not. is_none(self%max_tracking_error)) then
   if (.not. present(y)) then
      call fail('If `max_tracking_error` is provided, `y` must also be provided')
      return
   end if
   if (size(y, 2) /= 1 .or. size(y, 1) /= size(x, 1)) then
      call fail('If `max_tracking_error` is provided, `y` must be a 1d-array, a '// &
         'single-column DataFrame or a Series')
      return
   end if
end if
! prior and uncertainty sets
call self%prepare_distribution(x, y, rd, stat, errmsg)
if (stat /= 0) return
has_mu_us = allocated(self%mu_uncertainty_set_estimator)
has_cov_us = allocated(self%covariance_uncertainty_set_estimator)
if (.not. self%frozen) then
   if (has_mu_us) then
      call self%mu_uncertainty_set_estimator%fit(x, y, rd, stat)
      if (stat /= 0) then
         errmsg = 'mu uncertainty set estimator fit failed'
         return
      end if
   end if
   if (has_cov_us) then
      call self%covariance_uncertainty_set_estimator%fit(x, y, rd, stat)
      if (stat /= 0) then
         errmsg = 'covariance uncertainty set estimator fit failed'
         return
      end if
   end if
end if
! efficient frontier
if (self%efficient_frontier_size /= 0) then
   call frontier_returns(frontier, stat, errmsg)
   if (stat /= 0) return
   n_opt = self%efficient_frontier_size
end if
! solve
if (allocated(self%problem_expected_return)) deallocate (self%problem_expected_return)
if (allocated(self%solver_status)) deallocate (self%solver_status)
allocate (self%problem_expected_return(n_opt), self%solver_status(n_opt))
self%problem_expected_return = nan()
self%solver_status = 0
allocate (wall(n_opt, size(rd%mu)))
nfail = 0
do k = 1, n_opt
   call solve_one(k, w, er, status, stat, msg)
   self%solver_status(k) = status
   if (stat /= 0) then
      if (n_opt == 1 .or. self%raise_on_failure) then
         errmsg = msg
         return
      end if
      call skf_warn(msg)
      nfail = nfail + 1
      last = msg
      wall(k, :) = nan()
      stat = 0
   else
      wall(k, :) = w
      self%problem_expected_return(k) = er
   end if
end do
if (n_opt == 1) then
   self%weights = self%expand_weights(wall(1, :))
else
   if (nfail == n_opt) then
      stat = skf_optimization_error
      errmsg = 'All optimizations failed, with last optimization error '//last
      return
   end if
   allocate (self%weights_2d(n_opt, size(self%investable_mask)))
   do k = 1, n_opt
      self%weights_2d(k, :) = self%expand_weights(wall(k, :))
      if (.not. is_finite(wall(k, 1))) self%weights_2d(k, :) = nan()
   end do
end if

contains

   subroutine fail(m)
   character(len=*), intent(in) :: m
   stat = skf_value_error
   errmsg = m
   end subroutine fail

   logical function update_n(m)
   integer, intent(in) :: m
   update_n = .true.
   if (m == 1) return
   if (n_opt == 1) then
      n_opt = m
   else if (n_opt /= m) then
      call fail('Parameter arrays must be nonempty and have the same length.')
      update_n = .false.
   end if
   end function update_n

   !> min-risk and max-return expected returns -> linspace of target returns
   subroutine frontier_returns(fr, st, em)
   real(kind=dp), allocatable, intent(out) :: fr(:)
   integer, intent(out) :: st
   character(len=:), allocatable, intent(out) :: em
   class(mean_risk), allocatable :: model
   real(kind=dp) :: rmin, rmax, lo
   integer :: j, nf
   allocate (model, source=self)
   model%objective_function = objective_minimize_risk
   model%efficient_frontier_size = 0
   if (allocated(model%fallback)) deallocate (model%fallback)
   model%raise_on_failure = .true.
   model%frozen = .true.
   call model%fit_impl(x, y, st, em)
   if (st /= 0) return
   rmin = model%problem_expected_return(1)
   model%objective_function = objective_maximize_return
   call model%fit_impl(x, y, st, em)
   if (st /= 0) return
   rmax = model%problem_expected_return(1)
   if (rmax <= 0.0_dp) then
      st = skf_value_error
      em = 'Unable to compute the Efficient Frontier with only negative expected returns'
      return
   end if
   lo = min(max(rmin, 0.0_dp), rmax)
   nf = self%efficient_frontier_size
   allocate (fr(nf))
   do j = 1, nf
      fr(j) = (lo + 0.01_dp*(rmax - lo)) + (rmax - (lo + 0.01_dp*(rmax - lo)))* &
         real(j - 1, dp)/real(nf - 1, dp)
   end do
   fr(nf) = rmax
   end subroutine frontier_returns

   !> build and solve optimization k
   subroutine solve_one(k, wk, erk, status, st, em)
   integer, intent(in) :: k
   real(kind=dp), allocatable, intent(out) :: wk(:)
   real(kind=dp), intent(out) :: erk
   integer, intent(out) :: status, st
   character(len=:), allocatable, intent(out) :: em
   type(convex_context) :: ctx
   type(affine) :: gross, costs, mu_unc, er_expr
   type(risk_term) :: risk, reg, lr, obj
   real(kind=dp), allocatable :: coefs(:), limk(:)
   real(kind=dp) :: so, sc, factor, c
   logical :: ratio, er_affine, have_obj, is_sq, lifted, use_us, use_cs, has_risk
   integer :: j, m
   st = 0
   ratio = self%objective_function == objective_maximize_ratio
   if (ratio) then
      call self%scales(1.0_dp, 1.0_dp, so, sc)
   else
      select case (self%risk_measure)
      case (risk_mean_absolute_deviation, risk_first_lower_partial_moment, risk_cvar, &
         risk_worst_realization, risk_average_drawdown, risk_max_drawdown, risk_cdar, &
         risk_ulcer_index)
         call self%scales(1.0e-1_dp, 1.0e2_dp, so, sc)
      case (risk_evar)
         call self%scales(1.0_dp, 1.0e-2_dp, so, sc)
      case (risk_edar)
         call self%scales(1.0_dp, 1.0e2_dp, so, sc)
      case default
         call self%scales(1.0_dp, 1.0_dp, so, sc)
      end select
   end if
   call ctx_init(self, ctx, rd, ratio, so, sc)
   call self%return_coefficients(rd, coefs)
   if (allocated(coefs)) then
      gross = cvx_expected_return(self, ctx, coefs)
   else
      gross = cvx_expected_return(self, ctx)
      if (.not. allocated(self%overwrite_expected_return)) coefs = rd%mu
   end if
   costs = cvx_costs_and_fees(ctx)
   if (has_mu_us) then
      mu_unc = cvx_mu_uncertainty(ctx, self%mu_uncertainty_set_estimator%uncertainty_set)
   else
      mu_unc = aff_zero(1)
   end if
   er_expr = aff_sub(aff_sub(gross, costs), mu_unc)
   er_affine = ctx%costs_affine .and. .not. has_mu_us
   ! positive excess return required by the ratio
   if (ratio .and. allocated(coefs) .and. .not. is_none(self%budget) .and. &
      .not. allocated(self%min_weights)) then
      if (self%budget >= 0.0_dp .and. self%min_weight >= 0.0_dp .and. &
         self%budget*maxval(coefs - ctx%fees) - ctx%liquidation <= self%risk_free_rate) then
         st = skf_value_error
         em = 'MAXIMIZE_RATIO requires positive excess return. No long-only portfolio can '// &
            'exceed risk_free_rate. Use the same frequency for risk_free_rate and the '// &
            'input returns.'
         return
      end if
   end if
   reg = cvx_regularization(self, ctx)
   if (.not. is_none(self%max_tracking_error)) &
      call cvx_tracking_error(ctx, y(:, 1), self%max_tracking_error)
   if (.not. is_none(self%max_turnover)) call cvx_turnover(ctx, self%max_turnover)
   ! risks
   has_risk = .false.
   do j = 1, size(measures)
      m = measures(j)
      call self%risk_limit(m, limk)
      if (m /= self%risk_measure .and. .not. allocated(limk)) cycle
      use_us = .false.
      use_cs = .false.
      if (m == risk_variance .and. has_cov_us) then
         use_cs = self%covariance_uncertainty_set_estimator%is_compact
         use_us = .not. use_cs
      end if
      is_sq = m == risk_variance .or. m == risk_semi_variance
      lifted = ratio .and. use_us
      have_obj = .false.
      if (allocated(limk)) then
         c = pick(limk, k)
         if (ratio .and. is_sq .and. .not. lifted) then
            c = sqrt(c)
            if (m == risk_variance) then
               if (use_cs) then
                  lr = cvx_standard_deviation_risk(self, ctx, &
                     self%covariance_uncertainty_set_estimator%compact_set)
               else
                  lr = cvx_standard_deviation_risk(self, ctx)
               end if
               if (self%risk_measure == m) then
                  obj%lin = aff_zero(1)
                  obj%qidx = [lr%lin%col(1)]
                  obj%qcoef = [1.0_dp]
                  have_obj = .true.
               end if
            else
               lr = cvx_semi_deviation_risk(self, ctx, st, em)
               if (st /= 0) return
            end if
         else
            lr = risk_of(self, ctx, m, .false., use_us, use_cs, st, em)
            if (st /= 0) return
            if (.not. lifted) then
               obj = lr
               have_obj = .true.
            end if
         end if
         call cvx_add_risk_limit(ctx, lr, c)
      end if
      if (m == self%risk_measure) then
         if (.not. have_obj) then
            obj = risk_of(self, ctx, m, lifted, use_us, use_cs, st, em)
            if (st /= 0) return
         end if
         risk = obj
         has_risk = .true.
      end if
   end do
   call cvx_weight_constraints(self, ctx, .true., st, em)
   if (st /= 0) return
   if (allocated(frontier)) call ctx%b%add_ge(aff_scale(aff_sub(er_expr, &
      aff_scale(ctx%f, frontier(k))), sc))
   if (allocated(self%min_return)) call ctx%b%add_ge(aff_scale(aff_sub(er_expr, &
      aff_scale(ctx%f, pick(self%min_return, k))), sc))
   ! objective
   select case (self%objective_function)
   case (objective_maximize_return)
      call ctx%b%add_objective(aff_scale(er_expr, -so))
      call cvx_add_to_objective(ctx, reg, so)
   case (objective_minimize_risk)
      call cvx_add_to_objective(ctx, risk, so)
      call cvx_add_to_objective(ctx, reg, so)
   case (objective_maximize_utility)
      call ctx%b%add_objective(aff_scale(er_expr, -so))
      call cvx_add_to_objective(ctx, risk, so*self%risk_aversion)
      call cvx_add_to_objective(ctx, reg, so)
   case (objective_maximize_ratio)
      block
         type(affine) :: excess
         excess = aff_scale(aff_sub(aff_sub(er_expr, aff_scale(ctx%f, self%risk_free_rate)), &
            aff_const1(ratio_normalization_target(rd%mu))), sc)
         if (er_affine) then
            call ctx%b%add_eq(excess)
         else
            call ctx%b%add_ge(excess)
         end if
      end block
      call cvx_add_to_objective(ctx, risk, so)
      call cvx_add_to_objective(ctx, reg, so)
   end select
   call cvx_solve(self, ctx, wk, factor, status, st, em)
   if (st /= 0) return
   if (has_mu_us .and. allocated(coefs)) then
      erk = expected_return_value(self, ctx, wk, coefs, &
         self%mu_uncertainty_set_estimator%uncertainty_set)
   else if (has_mu_us) then
      erk = expected_return_value(self, ctx, wk, &
         us=self%mu_uncertainty_set_estimator%uncertainty_set)
   else if (allocated(coefs)) then
      erk = expected_return_value(self, ctx, wk, coefs)
   else
      erk = expected_return_value(self, ctx, wk)
   end if
   end subroutine solve_one

end subroutine mean_risk_fit

!> the risk term of measure mm with the covariance uncertainty set when requested
function risk_of(self, ctx, mm, lift, use_us, use_cs, st, em) result(rr)
class(mean_risk), intent(in) :: self
type(convex_context), intent(inout) :: ctx
integer, intent(in) :: mm
logical, intent(in) :: lift, use_us, use_cs
integer, intent(out) :: st
character(len=:), allocatable, intent(out) :: em
type(risk_term) :: rr
if (use_us .and. mm == risk_variance) then
   rr = cvx_risk(self, ctx, mm, st, em, &
      us=self%covariance_uncertainty_set_estimator%uncertainty_set, lifted_one=lift)
else if (use_cs .and. mm == risk_variance) then
   rr = cvx_risk(self, ctx, mm, st, em, cs=self%covariance_uncertainty_set_estimator%compact_set)
else
   rr = cvx_risk(self, ctx, mm, st, em)
end if
end function risk_of

function aff_const1(v) result(a)
use skf_conic_builder, only: aff_const
real(kind=dp), intent(in) :: v
type(affine) :: a
a = aff_const([v])
end function aff_const1

end module skf_mean_risk

!> Translation of skfolio/optimization/convex/_base.py (ConvexOptimization) and _utils.py:
!> the parameters shared by the convex portfolio optimizations and the conic formulations of
!> their constraints (weights, budget, exposures, linear constraints, costs and fees, turnover,
!> tracking error, regularization) and of all risk measures (variance, semi-variance, standard
!> deviation, semi-deviation, mean absolute deviation, first lower partial moment, CVaR, EVaR,
!> worst realization, CDaR, max drawdown, average drawdown, EDaR, ulcer index, Gini mean
!> difference, worst-case variance over a covariance uncertainty set), reproducing skfolio's
!> variables and scalings. The problems are assembled with skf_conic_builder and solved with
!> Clarabel (skf_clarabel) in place of CVXPY.
!>
!> Optional scalar parameters use NaN (the parameter `none`) for skfolio's None.
!> Not translated: add_objective / add_constraints (Python callables) and the mixed-integer
!> constraints (cardinality, group_cardinalities, threshold_long, threshold_short), which need
!> a mixed-integer solver: they are rejected with an error. overwrite_expected_return is given
!> as linear coefficients c (expected return c'w) instead of a callable.
module skf_convex_base
use, intrinsic :: iso_fortran_env, only: int64
use skf_kinds, only: dp, nan, is_nan, is_finite, raise_error, skf_value_error, &
   skf_optimization_error, skf_not_implemented, skf_warn
use skf_io, only: label_len
use skf_measures, only: risk_variance, risk_semi_variance, risk_standard_deviation, &
   risk_semi_deviation, risk_mean_absolute_deviation, risk_cvar, risk_evar, &
   risk_worst_realization, risk_cdar, risk_max_drawdown, risk_average_drawdown, risk_edar, &
   risk_first_lower_partial_moment, risk_ulcer_index, risk_gini_mean_difference, &
   is_annualized, non_annualized_measure, owa_gmd_weights
use skf_prior_base, only: base_prior, return_distribution
use skf_empirical_prior, only: empirical_prior
use skf_optimization_base, only: base_optimization
use skf_uncertainty_set, only: uncertainty_set, compact_covariance_uncertainty_set, &
   base_mu_uncertainty_set, base_covariance_uncertainty_set
use skf_equations, only: equations_to_matrix
use skf_conic_builder
use skf_clarabel, only: clarabel_settings, status_solved, status_almost_solved, &
   status_max_iterations, status_max_time, status_primal_infeasible, status_dual_infeasible, &
   status_almost_primal_infeasible, status_almost_dual_infeasible, status_name
implicit none
private
public :: convex_optimization, convex_context, risk_term, none, is_none
public :: objective_minimize_risk, objective_maximize_return, objective_maximize_utility, &
   objective_maximize_ratio
public :: ctx_init, cvx_costs_and_fees, cvx_active_weights, cvx_expected_return, &
   cvx_mu_uncertainty, cvx_regularization, cvx_tracking_error, cvx_turnover, cvx_risk, &
   cvx_standard_deviation_risk, cvx_semi_deviation_risk, cvx_worst_case_variance_risk, &
   cvx_weight_constraints, cvx_add_risk_limit, cvx_add_to_objective, cvx_solve, &
   risk_scaled, ratio_normalization_target, default_solver_settings, masked_input, &
   expected_return_value, has_quadratic

!> skfolio's None for optional real parameters (a quiet NaN)
real(kind=dp), parameter :: none = transfer(int(z'7FF8000000000000', int64), 1.0_dp)

! ObjectiveFunction
integer, parameter :: objective_minimize_risk = 1, objective_maximize_return = 2, &
   objective_maximize_utility = 3, objective_maximize_ratio = 4

!> parameters of the convex optimizations (ConvexOptimization)
type, abstract, extends(base_optimization) :: convex_optimization
   !> risk measure (0: the estimator's default, VARIANCE for MeanRisk and RiskBudgeting,
   !> STANDARD_DEVIATION for BenchmarkTracker; resolved by fit)
   integer :: risk_measure = 0
   class(base_prior), allocatable :: prior_estimator            !< default EmpiricalPrior
   class(base_mu_uncertainty_set), allocatable :: mu_uncertainty_set_estimator
   class(base_covariance_uncertainty_set), allocatable :: covariance_uncertainty_set_estimator
   !> lower / upper weight bounds: per asset when the arrays are allocated, otherwise the
   !> scalars (none or an infinite value: no bound)
   real(kind=dp) :: min_weight = 0.0_dp, max_weight = 1.0_dp
   real(kind=dp), allocatable :: min_weights(:), max_weights(:)
   real(kind=dp) :: budget = 1.0_dp
   real(kind=dp) :: min_budget = none, max_budget = none
   real(kind=dp) :: max_short = none, max_long = none
   integer :: cardinality = 0                         !< 0: None (mixed-integer: rejected)
   real(kind=dp), allocatable :: threshold_long(:), threshold_short(:)  !< rejected
   real(kind=dp), allocatable :: target_weights(:)
   !> groups(n_groups, n_assets) and linear_constraints, converted by equations_to_matrix
   character(len=label_len), allocatable :: groups(:, :)
   character(len=256), allocatable :: linear_constraints(:)
   real(kind=dp), allocatable :: left_inequality(:, :), right_inequality(:)
   !> extra equality constraints left_equality @ w == right_equality (an extension: the
   !> equality part of equations_to_matrix given directly)
   real(kind=dp), allocatable :: left_equality(:, :), right_equality(:)
   real(kind=dp) :: l1_coef = 0.0_dp, l2_coef = 0.0_dp
   real(kind=dp) :: risk_free_rate = 0.0_dp
   real(kind=dp) :: min_acceptable_return = none
   real(kind=dp) :: cvar_beta = 0.95_dp, evar_beta = 0.95_dp, cdar_beta = 0.95_dp, &
      edar_beta = 0.95_dp
   real(kind=dp) :: scale_objective = none, scale_constraints = none
   !> solver settings (default: Clarabel's defaults with tol_gap_abs = tol_gap_rel = 1e-9)
   type(clarabel_settings), allocatable :: solver_params
   !> linear expected-return coefficients replacing mu (overwrite_expected_return)
   real(kind=dp), allocatable :: overwrite_expected_return(:)
   ! fitted attributes
   type(return_distribution) :: distribution   !< prior distribution restricted to investables
   real(kind=dp), allocatable :: problem_expected_return(:) !< expected return of each solve
   integer, allocatable :: solver_status(:)    !< Clarabel status of each solve
   ! internal
   logical :: use_given_distribution = .false.
   type(return_distribution) :: given_distribution
   logical :: frozen = .false.     !< reuse the fitted distribution and uncertainty sets
contains
   procedure :: fit_distribution => cvx_fit_distribution
   procedure :: prepare_distribution => cvx_prepare_distribution
   procedure :: validate_convex => cvx_validate
   procedure :: scales => cvx_scales
   procedure :: default_risk_measure => cvx_default_risk_measure
end type convex_optimization

!> a risk expression: lin + sum(qcoef * x(qidx)^2)
type :: risk_term
   type(affine) :: lin
   integer, allocatable :: qidx(:)
   real(kind=dp), allocatable :: qcoef(:)
end type risk_term

!> state of one conic problem being assembled
type :: convex_context
   type(conic_builder) :: b
   integer :: n = 0, nobs = 0
   type(affine) :: w, f
   logical :: f_var = .false.
   real(kind=dp) :: sc = 1.0_dp, so = 1.0_dp
   type(return_distribution) :: rd
   real(kind=dp), allocatable :: prev(:), tc(:), fees(:)
   real(kind=dp) :: liquidation = 0.0_dp
   logical :: has_costs = .false., costs_affine = .true.
   type(affine) :: costs
   logical :: has_dd = .false.
   type(affine) :: dd
   logical :: has_short = .false.
   type(affine) :: shortfalls, deviations
end type convex_context

contains

logical elemental function is_none(x)
real(kind=dp), intent(in) :: x
is_none = is_nan(x)
end function is_none

!> fit on a return distribution directly (in place of the prior estimator); y holds the
!> optional benchmark returns
subroutine cvx_fit_distribution(self, rd, y, stat)
class(convex_optimization), intent(inout) :: self
type(return_distribution), intent(in) :: rd
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out), optional :: stat
self%given_distribution = rd
self%use_given_distribution = .true.
call self%fit(rd%returns, y, stat)
self%use_given_distribution = .false.
end subroutine cvx_fit_distribution

!> fit the prior (default EmpiricalPrior) and keep the investable assets
subroutine cvx_prepare_distribution(self, x, y, rd, stat, errmsg)
class(convex_optimization), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
type(return_distribution), intent(out) :: rd
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
type(return_distribution) :: full
stat = 0
if (self%frozen) then
   rd = self%distribution
   return
end if
if (self%use_given_distribution) then
   full = self%given_distribution
else
   if (.not. allocated(self%prior_estimator)) allocate (empirical_prior :: self%prior_estimator)
   call self%prior_estimator%fit(x, y, stat)
   if (stat /= 0) then
      errmsg = 'prior estimator fit failed'
      return
   end if
   full = self%prior_estimator%return_distribution
end if
self%investable_mask = full%investable_mask()
rd = full%investable_subset()
self%distribution = rd
end subroutine cvx_prepare_distribution

!> ConvexOptimization._validate_params and the rejection of untranslated features
subroutine cvx_validate(self, stat, errmsg)
class(convex_optimization), intent(inout) :: self
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
stat = 0
if (self%risk_measure == 0) self%risk_measure = self%default_risk_measure()
if (is_annualized(self%risk_measure)) then
   call skf_warn('The annualized risk measure will be converted to its non-annualized version')
   self%risk_measure = non_annualized_measure(self%risk_measure)
end if
if (any([self%cvar_beta, self%evar_beta, self%cdar_beta, self%edar_beta] < 0.0_dp) .or. &
   any([self%cvar_beta, self%evar_beta, self%cdar_beta, self%edar_beta] > 1.0_dp)) then
   call fail('cvar_beta, evar_beta, cdar_beta and edar_beta must be in [0, 1]')
   return
end if
if (.not. is_none(self%scale_objective)) then
   if (self%scale_objective <= 0.0_dp) call fail('scale_objective must be strictly positive')
end if
if (.not. is_none(self%scale_constraints)) then
   if (self%scale_constraints <= 0.0_dp) call fail('scale_constraints must be strictly positive')
end if
if (allocated(self%transaction_costs)) then
   if (any(.not. is_finite(self%transaction_costs)) .or. any(self%transaction_costs < 0.0_dp)) &
      call fail('transaction_costs must be finite and non-negative.')
end if
if (stat /= 0) return
if (self%cardinality > 0 .or. allocated(self%threshold_long) .or. &
   allocated(self%threshold_short)) then
   stat = skf_not_implemented
   errmsg = 'Cardinality and threshold constraints require a mixed-integer solver, which '// &
      'is not available (Clarabel is a continuous conic solver).'
end if
contains
   subroutine fail(msg)
   character(len=*), intent(in) :: msg
   if (stat /= 0) return
   stat = skf_value_error
   errmsg = msg
   end subroutine fail
end subroutine cvx_validate

integer function cvx_default_risk_measure(self) result(m)
class(convex_optimization), intent(in) :: self
m = risk_variance
end function cvx_default_risk_measure

!> the scales (given or defaults)
subroutine cvx_scales(self, default_objective, default_constraints, so, sc)
class(convex_optimization), intent(in) :: self
real(kind=dp), intent(in) :: default_objective, default_constraints
real(kind=dp), intent(out) :: so, sc
so = default_objective
sc = default_constraints
if (.not. is_none(self%scale_objective)) so = self%scale_objective
if (.not. is_none(self%scale_constraints)) sc = self%scale_constraints
end subroutine cvx_scales

!> Clarabel settings: solver_params or skfolio's defaults for CLARABEL
function default_solver_settings(self) result(s)
class(convex_optimization), intent(in) :: self
type(clarabel_settings) :: s
if (allocated(self%solver_params)) then
   s = self%solver_params
else
   s%tol_gap_abs = 1.0e-9_dp
   s%tol_gap_rel = 1.0e-9_dp
   s%verbose = .false.
end if
end function default_solver_settings

!> an asset array restricted to the investable assets (when given on the full universe)
function masked_input(self, a) result(b)
class(convex_optimization), intent(in) :: self
real(kind=dp), intent(in) :: a(:)
real(kind=dp), allocatable :: b(:)
b = a
if (allocated(self%investable_mask)) then
   if (size(a) == size(self%investable_mask) .and. .not. all(self%investable_mask)) &
      b = pack(a, self%investable_mask)
end if
end function masked_input

!> min(1e3, max(1e-3, mean |mu|))
real(kind=dp) function ratio_normalization_target(mu) result(t)
real(kind=dp), intent(in) :: mu(:)
t = min(1.0e3_dp, max(1.0e-3_dp, sum(abs(mu))/size(mu)))
end function ratio_normalization_target

! ---------------------------------------------------------------- context

!> start a problem: weights w (variables 1..n) and the homogenization factor f (a variable
!> when factor_var, else the constant 1)
subroutine ctx_init(self, ctx, rd, factor_var, so, sc)
class(convex_optimization), intent(in) :: self
type(convex_context), intent(out) :: ctx
type(return_distribution), intent(in) :: rd
logical, intent(in) :: factor_var
real(kind=dp), intent(in) :: so, sc
real(kind=dp), allocatable :: pf(:), tf(:)
integer :: n, i
n = size(rd%mu)
ctx%rd = rd
ctx%n = n
ctx%nobs = size(rd%returns, 1)
ctx%so = so
ctx%sc = sc
ctx%w = ctx%b%new_var(n)
ctx%f_var = factor_var
if (factor_var) then
   ctx%f = ctx%b%new_var(1)
else
   ctx%f = aff_const([1.0_dp])
end if
allocate (ctx%prev(n), ctx%tc(n), ctx%fees(n))
ctx%prev = 0.0_dp
ctx%tc = 0.0_dp
ctx%fees = 0.0_dp
if (allocated(self%previous_weights)) ctx%prev = masked_input(self, self%previous_weights)
if (allocated(self%transaction_costs)) then
   if (size(self%transaction_costs) == 1) then
      ctx%tc = self%transaction_costs(1)
   else
      ctx%tc = masked_input(self, self%transaction_costs)
   end if
end if
if (allocated(self%management_fees)) then
   if (size(self%management_fees) == 1) then
      ctx%fees = self%management_fees(1)
   else
      ctx%fees = masked_input(self, self%management_fees)
   end if
end if
! liquidation of the previous positions in non-investable assets
ctx%liquidation = 0.0_dp
if (allocated(self%investable_mask) .and. allocated(self%previous_weights)) then
   if (size(self%previous_weights) == size(self%investable_mask)) then
      pf = self%previous_weights
      allocate (tf(size(pf)))
      tf = 0.0_dp
      if (allocated(self%transaction_costs)) then
         if (size(self%transaction_costs) == 1) then
            tf = self%transaction_costs(1)
         else if (size(self%transaction_costs) == size(pf)) then
            tf = self%transaction_costs
         end if
      end if
      do i = 1, size(pf)
         if (.not. self%investable_mask(i)) ctx%liquidation = ctx%liquidation + abs(pf(i))*tf(i)
      end do
   end if
end if
end subroutine ctx_init

!> transaction costs + management fees (one row; cached); costs_affine tells if no epigraph
!> variable was needed
function cvx_costs_and_fees(ctx) result(c)
type(convex_context), intent(inout) :: ctx
type(affine) :: c
type(affine) :: t
if (ctx%has_costs) then
   c = ctx%costs
   return
end if
c = aff_zero(1)
ctx%costs_affine = .true.
if (any(ctx%tc /= 0.0_dp)) then
   ! || tc * (prev f - w) ||_1
   t = ctx%b%abs_epi(aff_scale_rows(aff_sub(mul_f(ctx, ctx%prev), ctx%w), ctx%tc))
   c = aff_sum(t)
   ctx%costs_affine = .false.
end if
if (ctx%liquidation /= 0.0_dp) c = aff_add(c, aff_scale(ctx%f, ctx%liquidation))
if (any(ctx%fees /= 0.0_dp)) c = aff_add(c, aff_dot(ctx%fees, ctx%w))
ctx%costs = c
ctx%has_costs = .true.
end function cvx_costs_and_fees

!> v * f (a vector times the homogenization factor)
function mul_f(ctx, v) result(e)
type(convex_context), intent(in) :: ctx
real(kind=dp), intent(in) :: v(:)
type(affine) :: e
e = aff_matmul(reshape(v, [size(v), 1]), ctx%f)
end function mul_f

!> w - target_weights * f
function cvx_active_weights(self, ctx) result(aw)
class(convex_optimization), intent(in) :: self
type(convex_context), intent(in) :: ctx
type(affine) :: aw
aw = ctx%w
if (allocated(self%target_weights)) aw = aff_sub(ctx%w, mul_f(ctx, masked_input(self, &
   self%target_weights)))
end function cvx_active_weights

!> the gross expected return (mu or overwrite coefficients) @ w and its coefficients
function cvx_expected_return(self, ctx, coefficients) result(e)
class(convex_optimization), intent(in) :: self
type(convex_context), intent(in) :: ctx
real(kind=dp), intent(in), optional :: coefficients(:)
type(affine) :: e
if (present(coefficients)) then
   e = aff_dot(coefficients, ctx%w)
else if (allocated(self%overwrite_expected_return)) then
   e = aff_dot(masked_input(self, self%overwrite_expected_return), ctx%w)
else
   e = aff_dot(ctx%rd%mu, ctx%w)
end if
end function cvx_expected_return

!> radius * ||geometry' w||_dual (one row, epigraph)
function cvx_mu_uncertainty(ctx, us) result(e)
type(convex_context), intent(inout) :: ctx
type(uncertainty_set), intent(in) :: us
type(affine) :: e
type(affine) :: g, t
real(kind=dp) :: dn
g = aff_matmul(transpose(us%geometry), ctx%w)
dn = us%dual_norm()
e = aff_scale(dual_norm_epi(ctx, g, dn), us%radius)
end function cvx_mu_uncertainty

function dual_norm_epi(ctx, g, dn) result(t)
type(convex_context), intent(inout) :: ctx
type(affine), intent(in) :: g
real(kind=dp), intent(in) :: dn
type(affine) :: t
if (dn == 2.0_dp) then
   t = ctx%b%norm2_epi(g)
else if (dn == 1.0_dp) then
   t = aff_sum(ctx%b%abs_epi(g))
else if (dn >= huge(1.0_dp)) then
   t = ctx%b%max_epi(ctx%b%abs_epi(g))
else
   error stop 'uncertainty sets support the norms 1, 2 and infinity only'
end if
end function dual_norm_epi

!> l1_coef ||w||_1 + l2_coef ||w||^2
function cvx_regularization(self, ctx) result(r)
class(convex_optimization), intent(in) :: self
type(convex_context), intent(inout) :: ctx
type(risk_term) :: r
integer :: i
r%lin = aff_zero(1)
allocate (r%qidx(0), r%qcoef(0))
if (self%l1_coef /= 0.0_dp) r%lin = aff_scale(aff_sum(ctx%b%abs_epi(ctx%w)), self%l1_coef)
if (self%l2_coef /= 0.0_dp) then
   r%qidx = [(i, i=1, ctx%n)]
   r%qcoef = [(self%l2_coef, i=1, ctx%n)]
end if
end function cvx_regularization

!> ||returns @ w - y f||_2 / sqrt(n_obs - 1) <= max_te * f (scaled)
subroutine cvx_tracking_error(ctx, y, max_te)
type(convex_context), intent(inout) :: ctx
real(kind=dp), intent(in) :: y(:), max_te
type(affine) :: e, t
e = aff_sub(aff_matmul(ctx%rd%returns, ctx%w), mul_f(ctx, y))
t = ctx%b%norm2_epi(e)
call ctx%b%add_ge(aff_scale(aff_sub(aff_scale(ctx%f, max_te), &
   aff_scale(t, 1.0_dp/sqrt(real(ctx%nobs - 1, dp)))), ctx%sc))
end subroutine cvx_tracking_error

!> |w - prev f| <= max_turnover f elementwise (scaled)
subroutine cvx_turnover(ctx, max_turnover)
type(convex_context), intent(inout) :: ctx
real(kind=dp), intent(in) :: max_turnover
type(affine) :: d, mf
d = aff_sub(ctx%w, mul_f(ctx, ctx%prev))
mf = aff_broadcast(aff_scale(ctx%f, max_turnover), ctx%n)
call ctx%b%add_ge(aff_scale(aff_sub(mf, d), ctx%sc))
call ctx%b%add_ge(aff_scale(aff_add(mf, d), ctx%sc))
end subroutine cvx_turnover

! ---------------------------------------------------------------- weight constraints

!> weight bounds, exposures, budget and linear constraints
subroutine cvx_weight_constraints(self, ctx, allow_negative_weights, stat, errmsg)
class(convex_optimization), intent(inout) :: self
type(convex_context), intent(inout) :: ctx
logical, intent(in) :: allow_negative_weights
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
real(kind=dp), allocatable :: lo(:), hi(:), a_eq(:, :), b_eq(:), a_in(:, :), b_in(:)
character(len=label_len), allocatable :: grp(:, :)
type(affine) :: e, t
integer :: n, i
real(kind=dp) :: s
logical :: has_lo, has_hi
stat = 0
n = ctx%n
s = ctx%sc
allocate (lo(n), hi(n))
has_lo = .true.
has_hi = .true.
if (allocated(self%min_weights)) then
   lo = masked_input(self, self%min_weights)
else
   lo = self%min_weight
   has_lo = .not. is_none(self%min_weight)
end if
if (allocated(self%max_weights)) then
   hi = masked_input(self, self%max_weights)
else
   hi = self%max_weight
   has_hi = .not. is_none(self%max_weight)
end if
if (size(lo) /= n .or. size(hi) /= n) then
   call fail('min_weights and max_weights must have one value per asset')
   return
end if
if (has_lo) then
   if (.not. allow_negative_weights .and. any(lo < 0.0_dp)) then
      call fail(self%class_name()//' must have non negative `min_weights` constraint '// &
         'otherwise the problem becomes non-convex.')
      return
   end if
   do i = 1, n
      if (is_finite(lo(i))) call ctx%b%add_ge(aff_scale(aff_sub(aff_row(ctx%w, i), &
         aff_scale(ctx%f, lo(i))), s))
   end do
end if
if (has_hi) then
   do i = 1, n
      if (is_finite(hi(i))) call ctx%b%add_ge(aff_scale(aff_sub(aff_scale(ctx%f, hi(i)), &
         aff_row(ctx%w, i)), s))
   end do
end if
if (.not. is_none(self%max_long)) then
   if (self%max_long <= 0.0_dp) then
      call fail('`max_long` must be strictly positive')
      return
   end if
   t = ctx%b%pos_epi(ctx%w)
   call ctx%b%add_ge(aff_scale(aff_sub(aff_scale(ctx%f, self%max_long), aff_sum(t)), s))
end if
if (.not. is_none(self%max_short)) then
   if (self%max_short <= 0.0_dp) then
      call fail('`max_short` must be strictly positive')
      return
   end if
   t = ctx%b%pos_epi(aff_scale(ctx%w, -1.0_dp))
   call ctx%b%add_ge(aff_scale(aff_sub(aff_scale(ctx%f, self%max_short), aff_sum(t)), s))
end if
! budget
e = aff_sum(ctx%w)
if (.not. is_none(self%min_budget)) &
   call ctx%b%add_ge(aff_scale(aff_sub(e, aff_scale(ctx%f, self%min_budget)), s))
if (.not. is_none(self%max_budget)) &
   call ctx%b%add_ge(aff_scale(aff_sub(aff_scale(ctx%f, self%max_budget), e), s))
if (.not. is_none(self%budget)) then
   if (.not. is_none(self%max_budget)) then
      call fail('`max_budget`and `budget` cannot be provided at the same time')
      return
   end if
   if (.not. is_none(self%min_budget)) then
      call fail('`min_budget`and `budget` cannot be provided at the same time')
      return
   end if
   call ctx%b%add_eq(aff_scale(aff_sub(e, aff_scale(ctx%f, self%budget)), s))
end if
! linear constraints (equations on groups)
if (allocated(self%linear_constraints)) then
   if (.not. allocated(self%groups)) then
      if (.not. allocated(self%feature_names_in)) then
         call fail('If `linear_constraints` is provided you must provide either `groups` '// &
            'or `X` as a DataFrame with asset names in columns')
         return
      end if
      grp = reshape(self%feature_names_in, [1, size(self%feature_names_in)])
   else
      grp = self%groups
      if (allocated(self%feature_names_in)) then
         if (size(self%feature_names_in) == size(grp, 2)) then
            if (.not. any([(all(grp(i, :) == self%feature_names_in), i=1, size(grp, 1))])) then
               deallocate (grp)
               allocate (grp(size(self%groups, 1) + 1, size(self%groups, 2)))
               grp(1, :) = self%feature_names_in
               grp(2:, :) = self%groups
            end if
         end if
      end if
   end if
   if (allocated(self%investable_mask)) then
      if (.not. all(self%investable_mask)) grp = grp(:, pack([(i, i=1, size(grp, 2))], &
         self%investable_mask))
   end if
   call equations_to_matrix(grp, self%linear_constraints, a_eq, b_eq, a_in, b_in, &
      raise_if_group_missing=.false., stat=stat, errmsg=errmsg)
   if (stat /= 0) return
   call add_matrix_constraints(a_eq, b_eq, .true.)
   call add_matrix_constraints(a_in, b_in, .false.)
end if
if (allocated(self%left_inequality) .and. allocated(self%right_inequality)) then
   if (.not. matrix_ok(self%left_inequality, self%right_inequality, 'inequality')) return
   call add_matrix_constraints(masked_cols(self%left_inequality), self%right_inequality, .false.)
end if
if (allocated(self%left_equality) .and. allocated(self%right_equality)) then
   if (.not. matrix_ok(self%left_equality, self%right_equality, 'equality')) return
   call add_matrix_constraints(masked_cols(self%left_equality), self%right_equality, .true.)
end if
contains
   subroutine fail(msg)
   character(len=*), intent(in) :: msg
   stat = skf_value_error
   errmsg = msg
   end subroutine fail
   logical function matrix_ok(a, b, nm)
   real(kind=dp), intent(in) :: a(:, :), b(:)
   character(len=*), intent(in) :: nm
   integer :: nc
   nc = size(masked_cols(a), 2)
   matrix_ok = .true.
   if (nc /= n) then
      call fail('`left_'//nm//'` must be of shape (n_'//nm//'s, n_assets)')
      matrix_ok = .false.
   else if (size(a, 1) /= size(b)) then
      call fail('`left_'//nm//'` and `right_'//nm//'` must have same number of rows')
      matrix_ok = .false.
   end if
   end function matrix_ok
   function masked_cols(a) result(c)
   real(kind=dp), intent(in) :: a(:, :)
   real(kind=dp), allocatable :: c(:, :)
   integer :: j
   c = a
   if (allocated(self%investable_mask)) then
      if (size(a, 2) == size(self%investable_mask) .and. .not. all(self%investable_mask)) &
         c = a(:, pack([(j, j=1, size(a, 2))], self%investable_mask))
   end if
   end function masked_cols
   subroutine add_matrix_constraints(a, b, eq)
   real(kind=dp), intent(in) :: a(:, :), b(:)
   logical, intent(in) :: eq
   type(affine) :: r
   if (size(a, 1) == 0) return
   ! a w s - b f s (== 0 or <= 0)
   r = aff_scale(aff_sub(aff_matmul(a, ctx%w), mul_f(ctx, b)), s)
   if (eq) then
      call ctx%b%add_eq(r)
   else
      call ctx%b%add_le(r)
   end if
   end subroutine add_matrix_constraints
end subroutine cvx_weight_constraints

! ---------------------------------------------------------------- risk measures

logical function has_quadratic(r)
type(risk_term), intent(in) :: r
has_quadratic = .false.
if (allocated(r%qidx)) has_quadratic = size(r%qidx) > 0
end function has_quadratic

!> a risk term with only a linear part
function lin_risk(e) result(r)
type(affine), intent(in) :: e
type(risk_term) :: r
r%lin = e
allocate (r%qidx(0), r%qcoef(0))
end function lin_risk

!> c * r
function risk_scaled(r, c) result(s)
type(risk_term), intent(in) :: r
real(kind=dp), intent(in) :: c
type(risk_term) :: s
s%lin = aff_scale(r%lin, c)
s%qidx = r%qidx
s%qcoef = c*r%qcoef
end function risk_scaled

!> add c * r to the objective
subroutine cvx_add_to_objective(ctx, r, c)
type(convex_context), intent(inout) :: ctx
type(risk_term), intent(in) :: r
real(kind=dp), intent(in) :: c
call ctx%b%add_objective(aff_scale(r%lin, c))
if (has_quadratic(r)) call ctx%b%add_quadratic(r%qidx, c*r%qcoef)
end subroutine cvx_add_to_objective

!> risk <= limit * f (scaled); a squared risk (quadratic part, factor constant) becomes a
!> second-order cone constraint
subroutine cvx_add_risk_limit(ctx, r, limit)
type(convex_context), intent(inout) :: ctx
type(risk_term), intent(in) :: r
real(kind=dp), intent(in) :: limit
type(affine) :: e
integer :: k
if (.not. has_quadratic(r)) then
   call ctx%b%add_ge(aff_scale(aff_sub(aff_scale(ctx%f, limit), r%lin), ctx%sc))
   return
end if
if (ctx%f_var .or. .not. aff_is_constant(r%lin)) &
   error stop 'quadratic risk limits need a constant factor and no linear part'
e = aff_const([sqrt(max(limit - r%lin%cst(1), 0.0_dp))])
do k = 1, size(r%qidx)
   e = aff_vstack(e, aff_scale(aff_var(r%qidx(k), 1), sqrt(r%qcoef(k))))
end do
call ctx%b%add_soc(aff_scale(e, ctx%sc))
end subroutine cvx_add_risk_limit

!> returns @ active weights
function active_returns(self, ctx) result(e)
class(convex_optimization), intent(in) :: self
type(convex_context), intent(in) :: ctx
type(affine) :: e
e = aff_matmul(ctx%rd%returns, cvx_active_weights(self, ctx))
end function active_returns

!> deviations (returns - mu) @ aw, or returns @ aw - min_acceptable_return f
function return_deviations(self, ctx) result(e)
class(convex_optimization), intent(in) :: self
type(convex_context), intent(in) :: ctx
type(affine) :: e
real(kind=dp), allocatable :: r(:, :)
integer :: j
if (is_none(self%min_acceptable_return)) then
   r = ctx%rd%returns
   do j = 1, ctx%n
      r(:, j) = r(:, j) - ctx%rd%mu(j)
   end do
   e = aff_matmul(r, cvx_active_weights(self, ctx))
else
   e = aff_matmul(ctx%rd%returns, cvx_active_weights(self, ctx))
   if (self%min_acceptable_return /= 0.0_dp) e = aff_sub(e, &
      aff_broadcast(aff_scale(ctx%f, self%min_acceptable_return), ctx%nobs))
end if
end function return_deviations

!> shortfalls v >= 0 with deviations >= -v (cached)
subroutine shortfalls(self, ctx, v, dev)
class(convex_optimization), intent(in) :: self
type(convex_context), intent(inout) :: ctx
type(affine), intent(out) :: v, dev
if (.not. ctx%has_short) then
   ctx%deviations = return_deviations(self, ctx)
   ctx%shortfalls = ctx%b%new_nonneg_var(ctx%nobs)
   call ctx%b%add_ge(aff_scale(aff_add(ctx%deviations, ctx%shortfalls), ctx%sc))
   ctx%has_short = .true.
end if
v = ctx%shortfalls
dev = ctx%deviations
end subroutine shortfalls

!> mean of the rows of e (or sample-weighted)
function mean_rows(ctx, e) result(m)
type(convex_context), intent(in) :: ctx
type(affine), intent(in) :: e
type(affine) :: m
if (allocated(ctx%rd%sample_weight)) then
   m = aff_dot(ctx%rd%sample_weight, e)
else
   m = aff_scale(aff_sum(e), 1.0_dp/e%m)
end if
end function mean_rows

!> drawdown variables d(0:n_obs) with d(t) >= d(t-1) - net_return(t), d(t) >= 0, d(0) = 0
function drawdown(self, ctx) result(d)
class(convex_optimization), intent(in) :: self
type(convex_context), intent(inout) :: ctx
type(affine) :: d
type(affine) :: net, c
integer :: n, k
if (ctx%has_dd) then
   d = ctx%dd
   return
end if
n = ctx%nobs
c = cvx_costs_and_fees(ctx)
net = aff_sub(active_returns(self, ctx), aff_broadcast(c, n))
d = ctx%b%new_var(n + 1)
call ctx%b%add_ge(aff_scale(aff_add(aff_sub(aff_select(d, [(k, k=2, n + 1)]), &
   aff_select(d, [(k, k=1, n)])), net), ctx%sc))
call ctx%b%add_ge(aff_scale(aff_select(d, [(k, k=2, n + 1)]), ctx%sc))
call ctx%b%add_eq(aff_scale(aff_row(d, 1), ctx%sc))
ctx%dd = d
ctx%has_dd = .true.
end function drawdown

!> max of the losses over the observations with positive sample weight
function worst_loss(ctx, losses) result(t)
type(convex_context), intent(inout) :: ctx
type(affine), intent(in) :: losses
type(affine) :: t
integer :: i
if (allocated(ctx%rd%sample_weight)) then
   if (.not. all(ctx%rd%sample_weight > 0.0_dp)) then
      t = ctx%b%max_epi(aff_select(losses, pack([(i, i=1, losses%m)], &
         ctx%rd%sample_weight > 0.0_dp)))
      return
   end if
end if
t = ctx%b%max_epi(losses)
end function worst_loss

!> entropic risk (EVaR / EdaR) of the losses with exponential cones
function entropic_risk(ctx, losses_in, beta) result(r)
type(convex_context), intent(inout) :: ctx
type(affine), intent(in) :: losses_in
real(kind=dp), intent(in) :: beta
type(affine) :: r
type(affine) :: losses, loc, temp, ex, cl
real(kind=dp), allocatable :: sw(:)
logical :: has_sw
integer :: i, n
real(kind=dp) :: log_tail
if (beta == 1.0_dp) then
   r = worst_loss(ctx, losses_in)
   return
end if
losses = losses_in
has_sw = allocated(ctx%rd%sample_weight)
if (has_sw) then
   sw = ctx%rd%sample_weight
   if (.not. all(sw > 0.0_dp)) then
      losses = aff_select(losses, pack([(i, i=1, size(sw))], sw > 0.0_dp))
      sw = pack(sw, sw > 0.0_dp)
   end if
   if (all(sw == sw(1))) has_sw = .false.
end if
n = losses%m
if (beta == 0.0_dp) then
   if (has_sw) then
      r = aff_dot(sw, losses)
   else
      r = aff_scale(aff_sum(losses), 1.0_dp/n)
   end if
   return
end if
loc = ctx%b%new_var(1)
temp = ctx%b%new_nonneg_var(1)
ex = ctx%b%new_var(n)
cl = aff_sub(losses, aff_broadcast(loc, n))
if (has_sw) then
   cl = aff_add(cl, aff_matmul(reshape(log(sw), [n, 1]), temp))
   log_tail = log(1.0_dp - beta)
else
   log_tail = log(n*(1.0_dp - beta))
end if
r = aff_sub(loc, aff_scale(temp, log_tail))
call ctx%b%add_ge(aff_scale(aff_sub(temp, aff_sum(ex)), ctx%sc))
call ctx%b%add_exp(aff_scale(cl, ctx%sc), aff_scale(aff_broadcast(temp, n), ctx%sc), &
   aff_scale(ex, ctx%sc))
end function entropic_risk

!> standard deviation: t >= ||L' aw|| (with the compact covariance uncertainty set terms)
function cvx_standard_deviation_risk(self, ctx, cs) result(r)
class(convex_optimization), intent(in) :: self
type(convex_context), intent(inout) :: ctx
type(compact_covariance_uncertainty_set), intent(in), optional :: cs
type(risk_term) :: r
type(affine) :: aw, terms, t
real(kind=dp), allocatable :: l(:, :)
aw = cvx_active_weights(self, ctx)
l = ctx%rd%covariance_sqrt()
terms = aff_matmul(transpose(l), aw)
if (present(cs)) then
   if (cs%radius > 0.0_dp) terms = aff_vstack(terms, aff_scale(cov_residual(ctx, cs, aw), &
      sqrt(cs%radius)))
end if
t = ctx%b%new_nonneg_var(1)
call ctx%b%add_soc(aff_scale(aff_vstack(t, terms), ctx%sc))
r = lin_risk(t)
end function cvx_standard_deviation_risk

!> metric_sqrt * aw - basis @ p (p free)
function cov_residual(ctx, cs, aw) result(e)
type(convex_context), intent(inout) :: ctx
type(compact_covariance_uncertainty_set), intent(in) :: cs
type(affine), intent(in) :: aw
type(affine) :: e
type(affine) :: p
e = aff_scale_rows(aw, cs%metric_sqrt)
if (size(cs%basis, 2) > 0) then
   p = ctx%b%new_var(size(cs%basis, 2))
   e = aff_sub(e, aff_matmul(cs%basis, p))
end if
end function cov_residual

!> semi-deviation ||shortfalls|| / sqrt(n - 1) (or sample-weighted)
function cvx_semi_deviation_risk(self, ctx, stat, errmsg) result(r)
class(convex_optimization), intent(in) :: self
type(convex_context), intent(inout) :: ctx
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
type(risk_term) :: r
type(affine) :: v, dev
real(kind=dp) :: corr
stat = 0
call shortfalls(self, ctx, v, dev)
if (allocated(ctx%rd%sample_weight)) then
   corr = 1.0_dp - sum(ctx%rd%sample_weight**2)
   if (corr <= 0.0_dp) then
      stat = skf_value_error
      errmsg = 'semi-deviation correction 1 - sum(sample_weight**2) must be strictly positive'
      return
   end if
   r = lin_risk(ctx%b%norm2_epi(aff_scale_rows(v, sqrt(ctx%rd%sample_weight)/sqrt(corr))))
else
   r = lin_risk(aff_scale(ctx%b%norm2_epi(v), 1.0_dp/sqrt(real(ctx%nobs - 1, dp))))
end if
end function cvx_semi_deviation_risk

!> worst-case variance over a covariance uncertainty set: compact set (variance plus radius
!> times the squared residual) or ellipsoidal set (PSD lifting); lifted_one uses 1 in place of
!> the factor in the lifted matrix (lifted ratio problems)
function cvx_worst_case_variance_risk(self, ctx, us, cs, lifted_one) result(r)
class(convex_optimization), intent(in) :: self
type(convex_context), intent(inout) :: ctx
type(uncertainty_set), intent(in), optional :: us
type(compact_covariance_uncertainty_set), intent(in), optional :: cs
logical, intent(in), optional :: lifted_one
type(risk_term) :: r
type(affine) :: aw, xv, yv, vecs, m, ym, lf, tr
integer, allocatable :: idx(:, :), uidx(:)
integer :: n, i, j, k, x0, y0, nt
aw = cvx_active_weights(self, ctx)
if (present(cs)) then
   r = cvx_standard_deviation_risk(self, ctx)
   r%qidx = [r%lin%col(1)]
   r%qcoef = [1.0_dp]
   r%lin = aff_zero(1)
   if (cs%radius > 0.0_dp) then
      uidx = aux_vars(ctx, cov_residual(ctx, cs, aw))
      r%qidx = [r%qidx, uidx]
      r%qcoef = [r%qcoef, [(cs%radius, i=1, size(uidx))]]
   end if
   return
end if
n = ctx%n
nt = n*(n + 1)/2
! symmetric X and Y: variables of the upper triangles; idx(i, j) = position in the triangle
allocate (idx(n, n))
k = 0
do j = 1, n
   do i = 1, j
      k = k + 1
      idx(i, j) = k
      idx(j, i) = k
   end do
end do
xv = ctx%b%new_var(nt, x0)
yv = ctx%b%new_var(nt, y0)
! vec(X) + vec(Y) in column-major order (n^2 rows)
vecs = aff_zero(n*n)
deallocate (vecs%row, vecs%col, vecs%val)
allocate (vecs%row(2*n*n), vecs%col(2*n*n), vecs%val(2*n*n))
vecs%nnz = 2*n*n
k = 0
do j = 1, n
   do i = 1, n
      vecs%row(2*k + 1:2*k + 2) = k + 1
      vecs%col(2*k + 1) = x0 + idx(i, j) - 1
      vecs%col(2*k + 2) = y0 + idx(i, j) - 1
      vecs%val(2*k + 1:2*k + 2) = 1.0_dp
      k = k + 1
   end do
end do
! trace(cov (X + Y)) = sum_ij cov_ij (X_ij + Y_ij)
tr = aff_dot(reshape(ctx%rd%covariance, [n*n]), vecs)
r = lin_risk(aff_add(aff_scale(dual_norm_epi(ctx, aff_matmul(transpose(us%geometry), vecs), &
   us%dual_norm()), us%radius), tr))
! [[X, aw], [aw', f]] >> 0 and Y >> 0 (scaled)
lf = ctx%f
if (present(lifted_one)) then
   if (lifted_one) lf = aff_const([1.0_dp])
end if
m = aff_zero(0)
ym = aff_zero(0)
do j = 1, n + 1
   do i = 1, j
      if (j <= n) then
         m = aff_vstack(m, aff_var(x0 + idx(i, j) - 1, 1))
         ym = aff_vstack(ym, aff_var(y0 + idx(i, j) - 1, 1))
      else if (i <= n) then
         m = aff_vstack(m, aff_row(aw, i))
      else
         m = aff_vstack(m, lf)
      end if
   end do
end do
call ctx%b%add_psd(aff_scale(m, ctx%sc), n + 1)
call ctx%b%add_psd(aff_scale(ym, ctx%sc), n)
end function cvx_worst_case_variance_risk

!> auxiliary variables u = e; returns their indices
function aux_vars(ctx, e) result(idx)
type(convex_context), intent(inout) :: ctx
type(affine), intent(in) :: e
integer, allocatable :: idx(:)
type(affine) :: u
integer :: first, i
u = ctx%b%new_var(e%m, first)
call ctx%b%add_eq(aff_sub(u, e))
idx = [(first + i - 1, i=1, e%m)]
end function aux_vars

!> the risk term of a measure (skfolio's _<measure>_risk), with the uncertainty sets for the
!> variance
function cvx_risk(self, ctx, measure, stat, errmsg, us, cs, lifted_one) result(r)
class(convex_optimization), intent(in) :: self
type(convex_context), intent(inout) :: ctx
integer, intent(in) :: measure
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
type(uncertainty_set), intent(in), optional :: us
type(compact_covariance_uncertainty_set), intent(in), optional :: cs
logical, intent(in), optional :: lifted_one
type(risk_term) :: r
type(affine) :: v, dev, c, ar, alpha, d, dd1, thr, ex, e
real(kind=dp) :: corr
real(kind=dp), allocatable :: sw(:)
integer :: n, i
stat = 0
n = ctx%nobs
select case (measure)
case (risk_variance)
   if (present(us) .or. present(cs)) then
      r = cvx_worst_case_variance_risk(self, ctx, us, cs, lifted_one)
   else
      r = cvx_standard_deviation_risk(self, ctx)
      r%qidx = [r%lin%col(1)]
      r%qcoef = [1.0_dp]
      r%lin = aff_zero(1)
   end if
case (risk_standard_deviation)
   r = cvx_standard_deviation_risk(self, ctx)
case (risk_semi_variance)
   if (allocated(ctx%rd%sample_weight)) then
      sw = ctx%rd%sample_weight
      corr = 1.0_dp - sum(sw**2)
      if (corr <= 0.0_dp) then
         stat = skf_value_error
         errmsg = 'semi-variance correction 1 - sum(sample_weight**2) must be strictly positive'
         return
      end if
      if (corr < sqrt(epsilon(1.0_dp))) then
         r = cvx_semi_deviation_risk(self, ctx, stat, errmsg)
         r%qidx = aux_vars(ctx, r%lin)
         r%qcoef = [1.0_dp]
         r%lin = aff_zero(1)
         return
      end if
   end if
   dev = return_deviations(self, ctx)
   v = ctx%b%new_nonneg_var(n)
   call ctx%b%add_ge(aff_scale(aff_add(dev, v), ctx%sc))
   r%lin = aff_zero(1)
   r%qidx = [(v%col(i), i=1, n)]
   if (allocated(ctx%rd%sample_weight)) then
      r%qcoef = sw/corr
   else
      r%qcoef = [(1.0_dp/(n - 1), i=1, n)]
   end if
case (risk_semi_deviation)
   r = cvx_semi_deviation_risk(self, ctx, stat, errmsg)
case (risk_mean_absolute_deviation)
   call shortfalls(self, ctx, v, dev)
   r = lin_risk(mean_rows(ctx, aff_add(aff_scale(v, 2.0_dp), dev)))
case (risk_first_lower_partial_moment)
   call shortfalls(self, ctx, v, dev)
   r = lin_risk(mean_rows(ctx, v))
case (risk_worst_realization)
   ar = active_returns(self, ctx)
   c = cvx_costs_and_fees(ctx)
   v = ctx%b%new_var(1)
   call ctx%b%add_ge(aff_scale(aff_add(ar, aff_broadcast(v, n)), ctx%sc))
   r = lin_risk(aff_add(v, c))
case (risk_cvar)
   ar = active_returns(self, ctx)
   c = cvx_costs_and_fees(ctx)
   if (self%cvar_beta == 1.0_dp) then
      e = worst_loss(ctx, aff_scale(ar, -1.0_dp))
   else
      alpha = ctx%b%new_var(1)
      v = ctx%b%new_nonneg_var(n)
      e = aff_add(alpha, aff_scale(mean_rows(ctx, v), 1.0_dp/(1.0_dp - self%cvar_beta)))
      call ctx%b%add_ge(aff_scale(aff_add(aff_add(ar, aff_broadcast(alpha, n)), v), ctx%sc))
   end if
   r = lin_risk(aff_add(e, c))
case (risk_evar)
   ar = active_returns(self, ctx)
   c = cvx_costs_and_fees(ctx)
   r = lin_risk(aff_add(entropic_risk(ctx, aff_scale(ar, -1.0_dp), self%evar_beta), c))
case (risk_max_drawdown)
   d = drawdown(self, ctx)
   dd1 = aff_select(d, [(i, i=2, n + 1)])
   v = ctx%b%new_var(1)
   call ctx%b%add_ge(aff_scale(aff_sub(aff_broadcast(v, n), dd1), ctx%sc))
   r = lin_risk(v)
case (risk_average_drawdown)
   d = drawdown(self, ctx)
   r = lin_risk(mean_rows(ctx, aff_select(d, [(i, i=2, n + 1)])))
case (risk_cdar)
   d = drawdown(self, ctx)
   dd1 = aff_select(d, [(i, i=2, n + 1)])
   if (self%cdar_beta == 1.0_dp) then
      r = lin_risk(worst_loss(ctx, dd1))
   else
      thr = ctx%b%new_var(1)
      ex = ctx%b%new_nonneg_var(n)
      call ctx%b%add_ge(aff_scale(aff_add(aff_sub(ex, dd1), aff_broadcast(thr, n)), ctx%sc))
      r = lin_risk(aff_add(thr, aff_scale(mean_rows(ctx, ex), 1.0_dp/(1.0_dp - &
         self%cdar_beta))))
   end if
case (risk_edar)
   d = drawdown(self, ctx)
   r = lin_risk(entropic_risk(ctx, aff_select(d, [(i, i=2, n + 1)]), self%edar_beta))
case (risk_ulcer_index)
   d = drawdown(self, ctx)
   dd1 = aff_select(d, [(i, i=2, n + 1)])
   if (allocated(ctx%rd%sample_weight)) then
      r = lin_risk(ctx%b%norm2_epi(aff_scale_rows(dd1, sqrt(ctx%rd%sample_weight))))
   else
      r = lin_risk(aff_scale(ctx%b%norm2_epi(dd1), 1.0_dp/sqrt(real(n, dp))))
   end if
case (risk_gini_mean_difference)
   r = gmd_risk(self, ctx, stat, errmsg)
case default
   stat = skf_value_error
   errmsg = 'unsupported risk measure'
end select
end function cvx_risk

!> comparators of Batcher's odd-even merge sort (0-based pairs)
subroutine odd_even_merge_sort_comparators(n, ci, cj, nc)
integer, intent(in) :: n
integer, allocatable, intent(out) :: ci(:), cj(:)
integer, intent(out) :: nc
integer :: p, k, j, i, cap
cap = 64
allocate (ci(cap), cj(cap))
nc = 0
p = 1
do while (p < n)
   k = p
   do while (k >= 1)
      do j = mod(k, p), n - k - 1, 2*k
         do i = 0, min(k, n - j - k) - 1
            if ((i + j)/(2*p) == (i + j + k)/(2*p)) then
               if (nc == cap) then
                  call grow(ci)
                  call grow(cj)
                  cap = 2*cap
               end if
               nc = nc + 1
               ci(nc) = i + j
               cj(nc) = i + j + k
            end if
         end do
      end do
      k = k/2
   end do
   p = 2*p
end do
contains
   subroutine grow(a)
   integer, allocatable, intent(inout) :: a(:)
   integer, allocatable :: t(:)
   allocate (t(2*size(a)))
   t(1:size(a)) = a
   call move_alloc(t, a)
   end subroutine grow
end subroutine odd_even_merge_sort_comparators

!> Gini mean difference through a sorting network (OWA of the sorted portfolio returns)
function gmd_risk(self, ctx, stat, errmsg) result(r)
class(convex_optimization), intent(in) :: self
type(convex_context), intent(inout) :: ctx
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
type(risk_term) :: r
integer, allocatable :: ci(:), cj(:), source(:), u(:), v(:)
real(kind=dp), allocatable :: centered(:, :), coef(:)
type(affine) :: z, e
real(kind=dp) :: rs
integer :: n, nc, nv, k, lo, hi, j, z0
stat = 0
n = ctx%nobs
if (n < 2) then
   stat = skf_value_error
   errmsg = 'GMD requires at least two observations'
   return
end if
if (allocated(ctx%rd%sample_weight)) then
   if (any(abs(ctx%rd%sample_weight - 1.0_dp/n) > 1.0e-9_dp/n)) then
      stat = skf_value_error
      errmsg = 'The Gini mean difference risk measure does not support non-uniform '// &
         'sample weights in convex optimization.'
      return
   end if
end if
call odd_even_merge_sort_comparators(n, ci, cj, nc)
nv = n + 2*nc
allocate (source(0:n - 1), u(nc), v(nc))
source = [(k, k=0, n - 1)]
do k = 1, nc
   lo = n + 2*(k - 1)
   hi = lo + 1
   u(k) = source(ci(k))
   v(k) = source(cj(k))
   source(ci(k)) = lo
   source(cj(k)) = hi
end do
z = ctx%b%new_var(nv, z0)
centered = ctx%rd%returns
do j = 1, ctx%n
   centered(:, j) = centered(:, j) - sum(centered(:, j))/n
end do
rs = maxval(abs(centered))
if (rs == 0.0_dp) rs = 1.0_dp
! z(1:n) = (centered / rs) @ aw
call ctx%b%add_eq(aff_scale(aff_sub(aff_select(z, [(k, k=1, n)]), &
   aff_matmul(centered/rs, cvx_active_weights(self, ctx))), ctx%sc))
! equality: z[lo] + z[hi] - z[u] - z[v] = 0 ; inequality: z[u] <= z[hi], z[v] <= z[hi]
e = aff_zero(nc)
deallocate (e%row, e%col, e%val)
allocate (e%row(4*nc), e%col(4*nc), e%val(4*nc))
e%nnz = 4*nc
do k = 1, nc
   lo = n + 2*(k - 1)
   e%row(4*k - 3:4*k) = k
   e%col(4*k - 3:4*k) = z0 + [lo, lo + 1, u(k), v(k)]
   e%val(4*k - 3:4*k) = [1.0_dp, 1.0_dp, -1.0_dp, -1.0_dp]
end do
call ctx%b%add_eq(aff_scale(e, ctx%sc))
e = aff_zero(2*nc)
deallocate (e%row, e%col, e%val)
allocate (e%row(4*nc), e%col(4*nc), e%val(4*nc))
e%nnz = 4*nc
do k = 1, nc
   hi = n + 2*(k - 1) + 1
   e%row(4*k - 3:4*k) = [2*k - 1, 2*k - 1, 2*k, 2*k]
   e%col(4*k - 3:4*k) = z0 + [hi, u(k), hi, v(k)]
   e%val(4*k - 3:4*k) = [1.0_dp, -1.0_dp, 1.0_dp, -1.0_dp]
end do
call ctx%b%add_ge(aff_scale(e, ctx%sc))
allocate (coef(nv))
coef = 0.0_dp
coef(source + 1) = owa_gmd_weights(n)
r = lin_risk(aff_scale(aff_dot(coef, z), rs))
end function gmd_risk

! ---------------------------------------------------------------- solve

!> solve the problem; weights = w / f. stat /= 0 with skfolio's messages on failure
subroutine cvx_solve(self, ctx, weights, factor, status, stat, errmsg)
class(convex_optimization), intent(in) :: self
type(convex_context), intent(inout) :: ctx
real(kind=dp), allocatable, intent(out) :: weights(:)
real(kind=dp), intent(out) :: factor
integer, intent(out) :: status, stat
character(len=:), allocatable, intent(out) :: errmsg
real(kind=dp), allocatable :: x(:), fv(:)
stat = 0
call ctx%b%solve(default_solver_settings(self), x, status)
select case (status)
case (status_solved)
case (status_almost_solved, status_max_iterations, status_max_time)
   call skf_warn('Solution may be inaccurate. Try changing the solver params or the scale.')
case (status_primal_infeasible)
   call fail("Solver 'CLARABEL' reports that the optimization problem is infeasible: no "// &
      'solution satisfies all constraints. Review the constraints and input data')
case (status_dual_infeasible)
   call fail("Solver 'CLARABEL' reports that the optimization problem is unbounded: the "// &
      'objective can improve without limit. Review the objective and constraints')
case (status_almost_primal_infeasible)
   call fail("Solver 'CLARABEL' reports infeasibility at reduced numerical accuracy. "// &
      'Check solver settings and problem scaling, or try another solver')
case (status_almost_dual_infeasible)
   call fail("Solver 'CLARABEL' reports unboundedness at reduced numerical accuracy. "// &
      'Check solver settings and problem scaling, or try another solver')
case default
   call fail("Solver 'CLARABEL' failed ("//status_name(status)//'). Try another solver, '// &
      'or change the solver settings')
end select
if (stat /= 0) return
fv = aff_eval(ctx%f, x)
factor = fv(1)
if (.not. is_finite(factor) .or. factor <= 1.0e-12_dp) then
   call fail('The optimization returned an invalid homogenization factor.')
   return
end if
weights = x(1:ctx%n)/factor
if (.not. all(is_finite(weights))) call fail('Allocation produced non-finite weights.')
contains
   subroutine fail(msg)
   character(len=*), intent(in) :: msg
   stat = skf_optimization_error
   errmsg = msg
   end subroutine fail
end subroutine cvx_solve

!> expected return of weights w (investable assets) net of costs, fees and the mu
!> uncertainty penalty
real(kind=dp) function expected_return_value(self, ctx, w, coefficients, us) result(er)
class(convex_optimization), intent(in) :: self
type(convex_context), intent(in) :: ctx
real(kind=dp), intent(in) :: w(:)
real(kind=dp), intent(in), optional :: coefficients(:)
type(uncertainty_set), intent(in), optional :: us
real(kind=dp), allocatable :: g(:)
real(kind=dp) :: dn
if (present(coefficients)) then
   er = dot_product(coefficients, w)
else if (allocated(self%overwrite_expected_return)) then
   er = dot_product(masked_input(self, self%overwrite_expected_return), w)
else
   er = dot_product(ctx%rd%mu, w)
end if
er = er - sum(ctx%tc*abs(ctx%prev - w)) - ctx%liquidation - dot_product(ctx%fees, w)
if (present(us)) then
   g = matmul(transpose(us%geometry), w)
   dn = us%dual_norm()
   if (dn == 2.0_dp) then
      er = er - us%radius*norm2(g)
   else if (dn == 1.0_dp) then
      er = er - us%radius*sum(abs(g))
   else
      er = er - us%radius*maxval(abs(g))
   end if
end if
end function expected_return_value

end module skf_convex_base

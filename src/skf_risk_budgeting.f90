!> Translation of skfolio/optimization/convex/_risk_budgeting.py: RiskBudgeting, the portfolio
!> whose risk contributions match the risk budgets, from
!> minimize risk(w)  s.t.  sum_i b_i log(w_i) >= 0  (and the weight constraints, budget = f),
!> solved with exponential cones and rescaled by the homogenization factor f.
module skf_risk_budgeting
use skf_kinds, only: dp, nan, is_finite, skf_value_error, skf_optimization_error, skf_warn
use skf_prior_base, only: return_distribution
use skf_conic_builder, only: affine, aff_const, aff_dot, aff_sub, aff_scale, aff_select
use skf_convex_base
implicit none
private
public :: risk_budgeting

!> RiskBudgeting (budget fixed to 1, long-only)
type, extends(convex_optimization) :: risk_budgeting
   real(kind=dp), allocatable :: risk_budget(:)   !< default: ones (equal risk contributions)
   real(kind=dp), allocatable :: min_return(:)    !< size k: k optimizations
contains
   procedure :: fit_impl => rb_fit_impl
   procedure :: class_name => rb_class_name
end type risk_budgeting

contains

function rb_class_name(self) result(s)
class(risk_budgeting), intent(in) :: self
character(len=:), allocatable :: s
s = 'RiskBudgeting'
end function rb_class_name

subroutine rb_fit_impl(self, x, y, stat, errmsg)
class(risk_budgeting), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
type(return_distribution) :: rd
real(kind=dp), allocatable :: b(:), w(:), wall(:, :)
integer :: n, n_opt, k, nfail
character(len=:), allocatable :: last
self%budget = 1.0_dp
self%min_budget = none
self%max_budget = none
self%max_short = none
self%max_long = none
call self%validate_convex(stat, errmsg)
if (stat /= 0) return
call self%prepare_distribution(x, y, rd, stat, errmsg)
if (stat /= 0) return
n = size(rd%mu)
if (allocated(self%risk_budget)) then
   b = masked_input(self, self%risk_budget)
   if (size(b) /= n) then
      stat = skf_value_error
      errmsg = 'risk_budget must have one value per asset'
      return
   end if
   where (b == 0.0_dp) b = 1.0e-10_dp
else
   allocate (b(n))
   b = 1.0_dp
end if
n_opt = 1
if (allocated(self%min_return)) n_opt = size(self%min_return)
allocate (wall(n_opt, n))
nfail = 0
do k = 1, n_opt
   call solve_one(k, w, stat, errmsg)
   if (stat /= 0) then
      if (n_opt == 1 .or. self%raise_on_failure) return
      call skf_warn(errmsg)
      last = errmsg
      nfail = nfail + 1
      wall(k, :) = nan()
      stat = 0
   else
      wall(k, :) = w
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

   subroutine solve_one(k, wk, st, em)
   integer, intent(in) :: k
   real(kind=dp), allocatable, intent(out) :: wk(:)
   integer, intent(out) :: st
   character(len=:), allocatable, intent(out) :: em
   type(convex_context) :: ctx
   type(affine) :: er, t, ones
   type(risk_term) :: risk
   real(kind=dp) :: so, sc, factor, v
   integer :: status, i
   call self%scales(1.0_dp, 1.0_dp, so, sc)
   call ctx_init(self, ctx, rd, .true., so, sc)
   er = aff_sub(cvx_expected_return(self, ctx), cvx_costs_and_fees(ctx))
   ! b' log(w) >= 0: t_i <= log(w_i), i.e. (t_i, 1, w_i) in the exponential cone
   t = ctx%b%new_var(n)
   ones = aff_const([(1.0_dp, i=1, n)])
   call ctx%b%add_exp(t, ones, ctx%w)
   call ctx%b%add_ge(aff_scale(aff_dot(b, t), sc))
   call cvx_weight_constraints(self, ctx, .false., st, em)
   if (st /= 0) return
   if (allocated(self%min_return)) then
      v = self%min_return(k)
      call ctx%b%add_ge(aff_scale(aff_sub(er, aff_scale(ctx%f, v)), sc))
   end if
   risk = cvx_risk(self, ctx, self%risk_measure, st, em)
   if (st /= 0) return
   call cvx_add_to_objective(ctx, risk, so)
   call cvx_solve(self, ctx, wk, factor, status, st, em)
   end subroutine solve_one

end subroutine rb_fit_impl

end module skf_risk_budgeting

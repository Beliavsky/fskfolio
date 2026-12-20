!> Translation of skfolio/optimization/convex/_distributionally_robust.py:
!> DistributionallyRobustCVaR, the portfolio maximizing the worst-case expected utility
!> (mean - risk_aversion * CVaR) over a Wasserstein ball around the empirical distribution
!> (Esfahani & Kuhn), with returns bounded below by -1, as the linear program of skfolio.
module skf_distributionally_robust
use skf_kinds, only: dp, is_finite, skf_value_error
use skf_measures, only: risk_cvar
use skf_prior_base, only: return_distribution
use skf_conic_builder, only: affine, aff_add, aff_sub, aff_scale, aff_sum, aff_dot, &
   aff_matmul, aff_broadcast
use skf_convex_base
implicit none
private
public :: distributionally_robust_cvar

!> DistributionallyRobustCVaR
type, extends(convex_optimization) :: distributionally_robust_cvar
   real(kind=dp) :: risk_aversion = 1.0_dp
   real(kind=dp) :: wasserstein_ball_radius = 0.02_dp
contains
   procedure :: fit_impl => dro_fit_impl
   procedure :: class_name => dro_class_name
   procedure :: default_risk_measure => dro_default_risk_measure
end type distributionally_robust_cvar

contains

function dro_class_name(self) result(s)
class(distributionally_robust_cvar), intent(in) :: self
character(len=:), allocatable :: s
s = 'DistributionallyRobustCVaR'
end function dro_class_name

integer function dro_default_risk_measure(self) result(m)
class(distributionally_robust_cvar), intent(in) :: self
m = risk_cvar
end function dro_default_risk_measure

subroutine dro_fit_impl(self, x, y, stat, errmsg)
class(distributionally_robust_cvar), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
type(return_distribution) :: rd
type(convex_context) :: ctx
type(affine) :: sm, mult, corr, tcorr, ed, thr, excess, mean_excess, mean_loss, wcl, costs
type(risk_term) :: reg
real(kind=dp), allocatable :: rets(:, :), proj(:, :), dist(:), mr(:)
real(kind=dp) :: radius, tail_p, tail_m, slope, so, sc, factor
integer :: n, nobs, status
self%risk_measure = risk_cvar
call self%validate_convex(stat, errmsg)
if (stat /= 0) return
if (.not. is_finite(self%risk_aversion) .or. self%risk_aversion < 0.0_dp) then
   call fail('risk_aversion must be a non-negative real number')
   return
end if
if (self%cvar_beta >= 1.0_dp) then
   call fail('cvar_beta must be strictly less than 1.')
   return
end if
if (.not. is_finite(self%wasserstein_ball_radius) .or. self%wasserstein_ball_radius < 0.0_dp) &
   then
   call fail('wasserstein_ball_radius must be a non-negative real number')
   return
end if
call self%prepare_distribution(x, y, rd, stat, errmsg)
if (stat /= 0) return
rets = rd%returns
nobs = size(rets, 1)
n = size(rets, 2)
call self%scales(1.0_dp, 1.0_dp, so, sc)
radius = self%wasserstein_ball_radius
if (minval(rets) < -1.0_dp) then
   proj = max(rets, -1.0_dp)
   dist = sum(proj - rets, dim=2)
   if (allocated(rd%sample_weight)) then
      radius = radius - sum(rd%sample_weight*dist)/sum(rd%sample_weight)
   else
      radius = radius - sum(dist)/nobs
   end if
   rets = proj
end if
tail_p = 1.0_dp - self%cvar_beta
tail_m = self%risk_aversion/tail_p
slope = 1.0_dp + tail_m
rd%returns = rets
call ctx_init(self, ctx, rd, .false., so, sc)
sm = ctx%b%new_var(1)
mult = aff_scale(sm, slope)
corr = aff_scale(ctx%b%new_var(n), 1.0_dp/n)
tcorr = aff_scale(ctx%b%new_var(n), 1.0_dp/n)
ed = ctx%b%new_var(n)
thr = ctx%b%new_var(1)
excess = ctx%b%new_var(nobs)
call cvx_weight_constraints(self, ctx, .true., stat, errmsg)
if (stat /= 0) return
call ctx%b%add_ge(aff_scale(sm, sc))
call ctx%b%add_ge(aff_scale(corr, sc))
call ctx%b%add_ge(aff_scale(aff_add(aff_sub(corr, ctx%w), aff_broadcast(mult, n)), sc))
call ctx%b%add_ge(aff_scale(tcorr, sc))
call ctx%b%add_ge(aff_scale(aff_add(aff_sub(tcorr, ctx%w), aff_broadcast(sm, n)), sc))
call ctx%b%add_ge(aff_scale(aff_add(aff_broadcast(sm, n), ctx%w), sc))
call ctx%b%add_eq(aff_scale(aff_sub(ed, aff_add(aff_add(aff_scale(ctx%w, tail_m/slope), &
   aff_scale(corr, 1.0_dp/slope)), aff_scale(tcorr, -1.0_dp))), sc))
call ctx%b%add_ge(aff_scale(excess, sc))
call ctx%b%add_ge(aff_scale(aff_add(aff_add(excess, aff_scale(aff_matmul(rets, ed), slope)), &
   aff_broadcast(thr, nobs)), sc))
if (allocated(rd%sample_weight)) then
   mr = matmul(rd%sample_weight, rets)
   mean_excess = aff_dot(rd%sample_weight, excess)
else
   mr = sum(rets, dim=1)/nobs
   mean_excess = aff_scale(aff_sum(excess), 1.0_dp/nobs)
end if
mean_loss = aff_add(aff_add(aff_add(aff_add(aff_scale(aff_dot(mr, ctx%w), -1.0_dp), &
   aff_dot(mr + self%cvar_beta, corr)), aff_scale(aff_sum(tcorr), tail_p*slope)), &
   aff_scale(thr, tail_p)), mean_excess)
costs = cvx_costs_and_fees(ctx)
wcl = aff_add(aff_add(aff_scale(mult, radius), mean_loss), &
   aff_scale(costs, 1.0_dp + self%risk_aversion))
reg = cvx_regularization(self, ctx)
call ctx%b%add_objective(aff_scale(wcl, so))
call cvx_add_to_objective(ctx, reg, so)
call cvx_solve(self, ctx, self%weights, factor, status, stat, errmsg)
if (stat /= 0) return
self%weights = self%expand_weights(self%weights)
contains
   subroutine fail(m)
   character(len=*), intent(in) :: m
   stat = skf_value_error
   errmsg = m
   end subroutine fail
end subroutine dro_fit_impl

end module skf_distributionally_robust

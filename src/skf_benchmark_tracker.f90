!> Translation of skfolio/optimization/convex/_benchmark_tracker.py: BenchmarkTracker, the
!> portfolio minimizing the risk (default: standard deviation) of its excess returns over a
!> benchmark y, i.e. MeanRisk(MINIMIZE_RISK, budget=1) fitted on X - y.
module skf_benchmark_tracker
use skf_kinds, only: dp, skf_value_error
use skf_measures, only: risk_standard_deviation
use skf_convex_base, only: objective_minimize_risk, none, is_none
use skf_mean_risk, only: mean_risk, mean_risk_fit
implicit none
private
public :: benchmark_tracker

!> BenchmarkTracker: fit(x, y) with y(n_observations, 1) the benchmark returns
type, extends(mean_risk) :: benchmark_tracker
contains
   procedure :: fit_impl => bt_fit_impl
   procedure :: class_name => bt_class_name
   procedure :: default_risk_measure => bt_default_risk_measure
end type benchmark_tracker

contains

function bt_class_name(self) result(s)
class(benchmark_tracker), intent(in) :: self
character(len=:), allocatable :: s
s = 'BenchmarkTracker'
end function bt_class_name

integer function bt_default_risk_measure(self) result(m)
class(benchmark_tracker), intent(in) :: self
m = risk_standard_deviation
end function bt_default_risk_measure

recursive subroutine bt_fit_impl(self, x, y, stat, errmsg)
class(benchmark_tracker), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
real(kind=dp), allocatable :: xe(:, :)
integer :: j
stat = 0
if (.not. present(y)) then
   stat = skf_value_error
   errmsg = 'y (benchmark returns) must be provided for BenchmarkTracker'
   return
end if
if (size(y, 2) /= 1 .or. size(y, 1) /= size(x, 1)) then
   stat = skf_value_error
   errmsg = 'y (benchmark returns) must be 1-dimensional or a single-column array'
   return
end if
if (is_none(self%budget) .or. self%budget /= 1.0_dp) then
   stat = skf_value_error
   errmsg = 'Budget must be 1.0 for BenchmarkTracker'
   return
end if
self%objective_function = objective_minimize_risk
self%min_budget = none
self%max_budget = none
xe = x
do j = 1, size(x, 2)
   xe(:, j) = x(:, j) - y(:, 1)
end do
call mean_risk_fit(self, xe, stat=stat, errmsg=errmsg)
end subroutine bt_fit_impl

end module skf_benchmark_tracker

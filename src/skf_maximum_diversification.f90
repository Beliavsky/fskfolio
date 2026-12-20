!> Translation of skfolio/optimization/convex/_maximum_diversification.py:
!> MaximumDiversification, the portfolio maximizing the diversification ratio
!> (weighted average of the asset volatilities over the portfolio volatility), solved as a
!> MeanRisk maximum ratio problem with the standard deviation as risk measure and the asset
!> volatilities as expected-return coefficients.
module skf_maximum_diversification
use skf_kinds, only: dp
use skf_measures, only: risk_standard_deviation
use skf_prior_base, only: return_distribution
use skf_convex_base, only: objective_maximize_ratio
use skf_mean_risk, only: mean_risk, mean_risk_fit
implicit none
private
public :: maximum_diversification

!> MaximumDiversification (objective and risk measure are fixed)
type, extends(mean_risk) :: maximum_diversification
contains
   procedure :: fit_impl => md_fit_impl
   procedure :: class_name => md_class_name
   procedure :: return_coefficients => md_return_coefficients
end type maximum_diversification

contains

function md_class_name(self) result(s)
class(maximum_diversification), intent(in) :: self
character(len=:), allocatable :: s
s = 'MaximumDiversification'
end function md_class_name

!> the asset volatilities
subroutine md_return_coefficients(self, rd, c)
class(maximum_diversification), intent(in) :: self
type(return_distribution), intent(in) :: rd
real(kind=dp), allocatable, intent(out) :: c(:)
integer :: i
c = [(sqrt(rd%covariance(i, i)), i=1, size(rd%mu))]
end subroutine md_return_coefficients

recursive subroutine md_fit_impl(self, x, y, stat, errmsg)
class(maximum_diversification), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
self%objective_function = objective_maximize_ratio
self%risk_measure = risk_standard_deviation
call mean_risk_fit(self, x, y, stat, errmsg)
end subroutine md_fit_impl

end module skf_maximum_diversification

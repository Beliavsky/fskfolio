!> Translation of skfolio/optimization/hierarchical/_seriation/_hrp.py:
!> HierarchicalRiskParity. The seriated assets are recursively bisected; each split gives the
!> left cluster 1 - risk_left/(risk_left + risk_right) of the weight, the cluster risks being
!> those of their inverse-risk portfolios for the chosen risk measure, adjusted to the weight
!> bounds.
module skf_hrp
use skf_kinds, only: dp, is_finite, skf_value_error, skf_optimization_error
use skf_measures, only: risk_variance, extra_skew, extra_kurtosis, is_risk, is_extra_risk
use skf_prior_base, only: return_distribution
use skf_hierarchical_base, only: base_seriated_optimization, portfolio_risk, unitary_risks, &
   apply_weight_constraints_to_split_factor, investable_costs, index_list, bisect_items
implicit none
private
public :: hierarchical_risk_parity

type, extends(base_seriated_optimization) :: hierarchical_risk_parity
   integer :: risk_measure = risk_variance   !< RiskMeasure or ExtraRiskMeasure (skf_measures)
contains
   procedure :: compute_weights => hrp_compute_weights
   procedure :: validate_params => hrp_validate_params
   procedure :: class_name => hrp_class_name
end type hierarchical_risk_parity


contains

function hrp_class_name(self) result(s)
class(hierarchical_risk_parity), intent(in) :: self
character(len=:), allocatable :: s
s = 'HierarchicalRiskParity'
end function hrp_class_name

subroutine hrp_validate_params(self, stat, errmsg)
class(hierarchical_risk_parity), intent(inout) :: self
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
stat = 0
if (.not. (is_risk(self%risk_measure) .or. is_extra_risk(self%risk_measure))) then
   stat = skf_value_error
   errmsg = '`risk_measure` must be of type `RiskMeasure` or `ExtraRiskMeasure`'
else if (self%risk_measure == extra_skew .or. self%risk_measure == extra_kurtosis) then
   stat = skf_value_error
   errmsg = 'risk_measure currently not supported in HRP'
end if
end subroutine hrp_validate_params


subroutine hrp_compute_weights(self, rd, ordering, min_weights, max_weights, weights, stat, &
   errmsg)
class(hierarchical_risk_parity), intent(inout) :: self
type(return_distribution), intent(in) :: rd
integer, intent(in) :: ordering(:)
real(kind=dp), intent(in) :: min_weights(:), max_weights(:)
real(kind=dp), allocatable, intent(out) :: weights(:)
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
type(index_list), allocatable :: items(:), pairs(:)
real(kind=dp), allocatable :: risks(:), tc(:), fees(:), prev(:), w(:)
real(kind=dp) :: r(2), alpha
integer :: n, k, s
stat = 0
n = size(ordering)
call investable_costs(self, self%investable_mask, self%n_features_in, tc, fees, prev)
risks = unitary_risks(self%risk_measure, rd, tc, fees, prev)
if (.not. all(is_finite(risks)) .or. any(risks == 0.0_dp)) then
   stat = skf_optimization_error
   errmsg = 'HRP cannot split assets with zero or nonfinite risk.'
   return
end if
allocate (weights(n), w(n))
weights = 1.0_dp
allocate (items(1))
items(1)%ids = ordering
do while (size(items) > 0)
   call bisect_items(items, pairs)
   do k = 1, size(pairs), 2
      do s = 1, 2
         w = 0.0_dp
         w(pairs(k + s - 1)%ids) = 1.0_dp/risks(pairs(k + s - 1)%ids)
         w = w/sum(w)
         r(s) = portfolio_risk(self%risk_measure, w, rd, tc, fees, prev)
      end do
      if (.not. all(is_finite(r)) .or. r(1) + r(2) == 0.0_dp) then
         stat = skf_optimization_error
         errmsg = 'HRP cannot split clusters with zero total or nonfinite risk.'
         return
      end if
      alpha = 1.0_dp - r(1)/(r(1) + r(2))
      alpha = apply_weight_constraints_to_split_factor(alpha, max_weights, min_weights, &
         weights, pairs(k)%ids, pairs(k + 1)%ids)
      weights(pairs(k)%ids) = weights(pairs(k)%ids)*alpha
      weights(pairs(k + 1)%ids) = weights(pairs(k + 1)%ids)*(1.0_dp - alpha)
   end do
   call move_alloc(pairs, items)
end do
end subroutine hrp_compute_weights

end module skf_hrp

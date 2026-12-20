!> Translation of skfolio/optimization/hierarchical/_utils.py and
!> skfolio/optimization/hierarchical/_seriation/_base.py: helpers shared by the hierarchical
!> allocations (portfolio risk of a weight vector, weight-bound handling of the bisection
!> split factor, distance from the prior) and the abstract seriated optimization
!> (prior -> distance -> seriation -> recursive bisection) extended by
!> HierarchicalRiskParity and SchurComplementary.
!> Batch fit only (partial_fit is not translated).
module skf_hierarchical_base
use skf_kinds, only: dp, nan, is_nan, is_finite, raise_error, skf_value_error, &
   skf_optimization_error
use skf_measures, only: risk_variance, risk_standard_deviation
use skf_portfolio, only: portfolio, make_portfolio
use skf_prior_base, only: base_prior, return_distribution
use skf_empirical_prior, only: empirical_prior
use skf_optimization_base, only: base_optimization
use skf_distance, only: base_distance, pearson_distance
use skf_cluster, only: hierarchical_clustering
use skf_seriation, only: base_seriation, hierarchical_seriation
use skf_stats, only: assert_is_symmetric, failed
implicit none
private
public :: base_seriated_optimization, bso_fit_impl, portfolio_risk, unitary_risks, &
   convert_weight_bounds, &
   apply_weight_constraints_to_split_factor, check_investable_weight_bounds, &
   check_investable_distances, fit_distance_from_prior, prepare_investable, &
   investable_costs, weight_bounds_tol, index_list, bisect_items

real(kind=dp), parameter :: weight_bounds_tol = 1.0e-8_dp

!> a cluster of 1-based positions
type :: index_list
   integer, allocatable :: ids(:)
end type index_list

!> base of the seriated hierarchical optimizations (skfolio _BaseSeriatedOptimization)
type, extends(base_optimization), abstract :: base_seriated_optimization
   class(base_prior), allocatable :: prior_estimator        !< default EmpiricalPrior()
   class(base_distance), allocatable :: distance_estimator  !< default PearsonDistance()
   class(base_seriation), allocatable :: seriation_estimator !< default HierarchicalSeriation()
   !> deprecated in skfolio: clustering of the default HierarchicalSeriation
   type(hierarchical_clustering), allocatable :: hierarchical_clustering_estimator
   logical :: distance_from_prior = .true.
   real(kind=dp) :: min_weight = 0.0_dp      !< scalar lower bound (used when min_weights unset)
   real(kind=dp) :: max_weight = 1.0_dp      !< scalar upper bound (used when max_weights unset)
   real(kind=dp), allocatable :: min_weights(:), max_weights(:)
contains
   procedure :: fit_impl => bso_fit_impl
   procedure(compute_weights_iface), deferred :: compute_weights
   procedure :: validate_params => bso_validate_params
end type base_seriated_optimization

abstract interface
   !> weights of the investable assets from the return distribution restricted to them,
   !> the 1-based seriation ordering within them and their weight bounds
   subroutine compute_weights_iface(self, rd, ordering, min_weights, max_weights, weights, &
      stat, errmsg)
      import :: base_seriated_optimization, return_distribution, dp
      class(base_seriated_optimization), intent(inout) :: self
      type(return_distribution), intent(in) :: rd
      integer, intent(in) :: ordering(:)
      real(kind=dp), intent(in) :: min_weights(:), max_weights(:)
      real(kind=dp), allocatable, intent(out) :: weights(:)
      integer, intent(out) :: stat
      character(len=:), allocatable, intent(out) :: errmsg
   end subroutine compute_weights_iface
end interface

contains

!> skfolio's bisection of a list of clusters: each cluster of more than one element is split
!> into its first half and the rest; returns the pairs as consecutive items
subroutine bisect_items(items, pairs)
type(index_list), intent(in) :: items(:)
type(index_list), allocatable, intent(out) :: pairs(:)
integer :: i, k, m, h
m = count([(size(items(i)%ids) > 1, i=1, size(items))])
allocate (pairs(2*m))
k = 0
do i = 1, size(items)
   if (size(items(i)%ids) <= 1) cycle
   h = size(items(i)%ids)/2
   pairs(k + 1)%ids = items(i)%ids(1:h)
   pairs(k + 2)%ids = items(i)%ids(h + 1:)
   k = k + 2
end do
end subroutine bisect_items

!> parameter validation hook (called at the start of fit)
subroutine bso_validate_params(self, stat, errmsg)
class(base_seriated_optimization), intent(inout) :: self
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
stat = 0
end subroutine bso_validate_params

!> transaction costs, management fees and previous weights restricted to the investable
!> assets (mask unallocated: all assets)
subroutine investable_costs(self, mask, n_full, tc, fees, prev)
class(base_optimization), intent(in) :: self
logical, intent(in), allocatable :: mask(:)
integer, intent(in) :: n_full
real(kind=dp), allocatable, intent(out) :: tc(:), fees(:), prev(:)
allocate (tc(n_full), fees(n_full))
tc = 0.0_dp
fees = 0.0_dp
if (allocated(self%transaction_costs)) tc = self%transaction_costs
if (allocated(self%management_fees)) fees = self%management_fees
prev = self%clean_previous_weights(n_full)
if (allocated(mask)) then
   tc = pack(tc, mask)
   fees = pack(fees, mask)
   prev = pack(prev, mask)
end if
end subroutine investable_costs

!> skfolio _PortfolioRiskMixin._risk: the risk measure of the portfolio with weights w on
!> the return distribution (variance and standard deviation from its covariance)
real(kind=dp) function portfolio_risk(risk_measure, w, rd, tc, fees, prev) result(risk)
integer, intent(in) :: risk_measure
real(kind=dp), intent(in) :: w(:)
type(return_distribution), intent(in) :: rd
real(kind=dp), intent(in) :: tc(:), fees(:), prev(:)
type(portfolio) :: p
if (risk_measure == risk_variance .or. risk_measure == risk_standard_deviation) then
   risk = dot_product(w, matmul(rd%covariance, w))
   if (risk_measure == risk_standard_deviation) risk = sqrt(risk)
   return
end if
if (allocated(rd%sample_weight)) then
   p = make_portfolio(rd%returns, w, prev, tc, fees, sample_weight=rd%sample_weight)
else
   p = make_portfolio(rd%returns, w, prev, tc, fees)
end if
risk = p%measure(risk_measure)
end function portfolio_risk

!> risks of the single-asset portfolios
function unitary_risks(risk_measure, rd, tc, fees, prev) result(r)
integer, intent(in) :: risk_measure
type(return_distribution), intent(in) :: rd
real(kind=dp), intent(in) :: tc(:), fees(:), prev(:)
real(kind=dp), allocatable :: r(:)
real(kind=dp), allocatable :: w(:)
integer :: n, i
n = size(rd%returns, 2)
allocate (r(n), w(n))
do i = 1, n
   w = 0.0_dp
   w(i) = 1.0_dp
   r(i) = portfolio_risk(risk_measure, w, rd, tc, fees, prev)
end do
end function unitary_risks

!> full-universe weight bounds from scalars or arrays, validated (skfolio
!> _convert_weight_bounds)
subroutine convert_weight_bounds(min_weight, max_weight, min_weights, max_weights, n, lo, hi, &
   stat, errmsg)
real(kind=dp), intent(in) :: min_weight, max_weight
real(kind=dp), intent(in), allocatable :: min_weights(:), max_weights(:)
integer, intent(in) :: n
real(kind=dp), allocatable, intent(out) :: lo(:), hi(:)
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
character(len=32) :: buf
stat = 0
allocate (lo(n), hi(n))
lo = min_weight
hi = max_weight
if (allocated(min_weights)) lo = min_weights
if (allocated(max_weights)) hi = max_weights
if (any(lo < 0.0_dp)) then
   stat = skf_value_error
   errmsg = '`min_weights` must be strictly positive'
else if (any(hi > 1.0_dp)) then
   stat = skf_value_error
   errmsg = '`max_weights` must be less than or equal to 1.0'
else if (sum(hi) < 1.0_dp - weight_bounds_tol) then
   write (buf, '(f0.4)') sum(hi)
   stat = skf_value_error
   errmsg = 'Invalid `max_weights`: sum is '//trim(buf)//', but it must be at least 1.0.'
else if (.not. all(is_finite(lo)) .or. .not. all(is_finite(hi))) then
   stat = skf_value_error
   errmsg = 'Weight bounds must be finite.'
else if (any(lo > hi)) then
   stat = skf_value_error
   errmsg = 'Items of `min_weights` must be less than or equal to items of `max_weights`'
end if
end subroutine convert_weight_bounds

!> skfolio _check_investable_weight_bounds
subroutine check_investable_weight_bounds(lo, hi, stat, errmsg)
real(kind=dp), intent(in) :: lo(:), hi(:)
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
stat = 0
if (sum(lo) > 1.0_dp + weight_bounds_tol .or. sum(hi) < 1.0_dp - weight_bounds_tol) then
   stat = skf_optimization_error
   errmsg = 'Weight bounds are infeasible for the investable assets.'
end if
end subroutine check_investable_weight_bounds

!> split factor alpha of a bisection adjusted to the weight bounds (1-based clusters)
real(kind=dp) function apply_weight_constraints_to_split_factor(alpha, max_weights, &
   min_weights, weights, left, right) result(a)
real(kind=dp), intent(in) :: alpha, max_weights(:), min_weights(:), weights(:)
integer, intent(in) :: left(:), right(:)
a = min(sum(max_weights(left))/weights(left(1)), max(sum(min_weights(left))/weights(left(1)), &
   alpha))
a = 1.0_dp - min(sum(max_weights(right))/weights(right(1)), &
   max(sum(min_weights(right))/weights(right(1)), 1.0_dp - a))
end function apply_weight_constraints_to_split_factor

!> error if the distances of the investable assets are not all finite
subroutine check_investable_distances(distance, n, stat, errmsg)
real(kind=dp), intent(in) :: distance(:, :)
integer, intent(in) :: n
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
stat = 0
if (size(distance, 1) /= n .or. size(distance, 2) /= n) then
   stat = skf_value_error
   errmsg = 'The distance output does not match its input asset schema.'
else if (.not. all(is_finite(distance))) then
   stat = skf_value_error
   errmsg = 'Distances are unavailable for prior-investable assets. Check the distance '// &
      "estimator's data coverage and minimum-observation requirements."
end if
end subroutine check_investable_distances

!> fit the distance estimator on the prior's return scenarios (or its covariance when the
!> estimator requires a covariance input) and return its distance matrix
subroutine fit_distance_from_prior(estimator, rd, distance, stat, errmsg)
class(base_distance), intent(inout) :: estimator
type(return_distribution), intent(in) :: rd
real(kind=dp), allocatable, intent(out) :: distance(:, :)
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
if (estimator%requires_covariance_input()) then
   call estimator%fit(rd%covariance, stat)
else if (allocated(rd%sample_weight)) then
   call estimator%fit(rd%returns, stat, sample_weight=rd%sample_weight)
else
   call estimator%fit(rd%returns, stat)
end if
if (stat /= 0) then
   errmsg = 'distance estimator fit failed'
   return
end if
distance = estimator%distance
end subroutine fit_distance_from_prior

!> the prior's return distribution restricted to the investable assets; sets the
!> optimizer's investable_mask when some assets are not investable
subroutine prepare_investable(self, full, sub)
class(base_optimization), intent(inout) :: self
type(return_distribution), intent(in) :: full
type(return_distribution), intent(out) :: sub
logical, allocatable :: mask(:)
mask = full%investable_mask()
if (allocated(self%investable_mask)) deallocate (self%investable_mask)
if (.not. all(mask)) self%investable_mask = mask
sub = full%investable_subset()
end subroutine prepare_investable

!> skfolio _BaseSeriatedOptimization._fit (method='fit')
subroutine bso_fit_impl(self, x, y, stat, errmsg)
class(base_seriated_optimization), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
real(kind=dp), allocatable :: lo(:), hi(:), full_lo(:), full_hi(:), dist(:, :), inv_dist(:, :), &
   w(:)
type(return_distribution) :: rd
logical, allocatable :: mask(:)
integer, allocatable :: inv_idx(:), sub_order(:), sorted(:)
type(hierarchical_seriation) :: hs
integer :: n, ni, i
stat = 0
call self%validate_params(stat, errmsg)
if (stat /= 0) return
n = size(x, 2)
if (.not. allocated(self%distance_estimator)) &
   allocate (self%distance_estimator, source=pearson_distance())
if (self%distance_estimator%requires_covariance_input() .and. .not. self%distance_from_prior) &
   then
   stat = skf_value_error
   errmsg = 'Precomputed covariance requires distance_from_prior=True.'
   return
end if
if (.not. allocated(self%prior_estimator)) allocate (self%prior_estimator, &
   source=empirical_prior())
if (.not. allocated(self%seriation_estimator)) then
   if (allocated(self%hierarchical_clustering_estimator)) &
      hs%hierarchical_clustering_estimator = self%hierarchical_clustering_estimator
   allocate (self%seriation_estimator, source=hs)
else if (allocated(self%hierarchical_clustering_estimator)) then
   stat = skf_value_error
   errmsg = 'Use either seriation_estimator or hierarchical_clustering_estimator, not both.'
   return
end if
call convert_weight_bounds(self%min_weight, self%max_weight, self%min_weights, &
   self%max_weights, n, full_lo, full_hi, stat, errmsg)
if (stat /= 0) return
call self%prior_estimator%fit(x, y, stat)
if (stat /= 0) then
   errmsg = 'prior estimator fit failed'
   return
end if
if (.not. self%distance_from_prior) then
   call self%distance_estimator%fit(x, stat)
   if (stat /= 0) then
      errmsg = 'distance estimator fit failed'
      return
   end if
end if
call prepare_investable(self, self%prior_estimator%return_distribution, rd)
allocate (mask(n))
mask = .true.
if (allocated(self%investable_mask)) mask = self%investable_mask
inv_idx = pack([(i, i=1, n)], mask)
ni = size(inv_idx)
! distance matrix on the full universe, NaN for non-investable assets
allocate (dist(n, n))
dist = nan()
if (ni == 1) then
   allocate (inv_dist(1, 1))
   inv_dist = 0.0_dp
else if (self%distance_from_prior) then
   call fit_distance_from_prior(self%distance_estimator, rd, inv_dist, stat, errmsg)
   if (stat /= 0) return
else
   if (size(self%distance_estimator%distance, 1) /= n) then
      stat = skf_value_error
      errmsg = 'The distance output does not match its input asset schema.'
      return
   end if
   inv_dist = self%distance_estimator%distance(inv_idx, inv_idx)
end if
call check_investable_distances(inv_dist, ni, stat, errmsg)
if (stat /= 0) return
dist(inv_idx, inv_idx) = inv_dist
call self%seriation_estimator%fit(dist, stat)
if (stat /= 0) then
   errmsg = 'seriation estimator fit failed'
   return
end if
sorted = self%seriation_estimator%ordering
if (size(sorted) /= ni) then
   stat = skf_value_error
   errmsg = 'Seriation ordering must contain every investable asset exactly once.'
   return
end if
if (any(sorted(argsort_int(sorted)) /= inv_idx)) then
   stat = skf_value_error
   errmsg = 'Seriation ordering must contain every investable asset exactly once.'
   return
end if
lo = full_lo(inv_idx)
hi = full_hi(inv_idx)
call check_investable_weight_bounds(lo, hi, stat, errmsg)
if (stat /= 0) return
if (.not. all(is_finite(rd%covariance))) then
   stat = skf_value_error
   errmsg = 'The investable covariance must be finite with positive variances.'
   return
end if
do i = 1, ni
   if (rd%covariance(i, i) <= 0.0_dp) then
      stat = skf_value_error
      errmsg = 'The investable covariance must be finite with positive variances.'
      return
   end if
end do
call assert_is_symmetric(rd%covariance, stat=stat)
if (stat /= 0) then
   errmsg = 'The matrix must be symmetric'
   return
end if
if (ni == 1) then
   w = [1.0_dp]
else
   allocate (sub_order(ni))
   do i = 1, ni
      sub_order(i) = findloc(inv_idx, sorted(i), dim=1)
   end do
   call self%compute_weights(rd, sub_order, lo, hi, w, stat, errmsg)
   if (stat /= 0) return
end if
if (.not. all(is_finite(w))) then
   stat = skf_optimization_error
   errmsg = 'Allocation produced non-finite weights.'
   return
end if
if (abs(sum(w) - 1.0_dp) > 1.0e-8_dp + 1.0e-5_dp .or. any(w < lo - weight_bounds_tol) .or. &
   any(w > hi + weight_bounds_tol)) then
   stat = skf_optimization_error
   errmsg = 'The allocation could not satisfy the weight bounds.'
   return
end if
self%weights = self%expand_weights(w)
contains
function argsort_int(v) result(idx)
integer, intent(in) :: v(:)
integer, allocatable :: idx(:)
integer :: a, b, t
idx = [(a, a=1, size(v))]
do a = 2, size(v)
   t = idx(a)
   b = a - 1
   do while (b >= 1)
      if (v(idx(b)) <= v(t)) exit
      idx(b + 1) = idx(b)
      b = b - 1
   end do
   idx(b + 1) = t
end do
end function argsort_int
end subroutine bso_fit_impl

end module skf_hierarchical_base

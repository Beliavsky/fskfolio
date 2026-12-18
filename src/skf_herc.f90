!> Translation of skfolio/optimization/hierarchical/_clustering/_herc.py:
!> HierarchicalEqualRiskContribution. Assets are clustered (HierarchicalClustering on the
!> distance of the prior's returns); weights are inverse-risk within each cluster and split
!> between clusters by naive risk parity down the dendrogram, then projected onto the weight
!> bounds by minimize_relative_weight_deviation (solved exactly instead of with CVXPY).
module skf_herc
use skf_kinds, only: dp, is_finite, skf_value_error, skf_optimization_error
use skf_measures, only: risk_variance, extra_skew, extra_kurtosis, is_risk, is_extra_risk
use skf_prior_base, only: base_prior, return_distribution
use skf_empirical_prior, only: empirical_prior
use skf_optimization_base, only: base_optimization
use skf_distance, only: base_distance, pearson_distance
use skf_cluster, only: hierarchical_clustering, cluster_leaves
use skf_stats, only: minimize_relative_weight_deviation
use skf_hierarchical_base, only: portfolio_risk, unitary_risks, convert_weight_bounds, &
   check_investable_weight_bounds, check_investable_distances, fit_distance_from_prior, &
   prepare_investable, investable_costs
implicit none
private
public :: hierarchical_equal_risk_contribution

type, extends(base_optimization) :: hierarchical_equal_risk_contribution
   integer :: risk_measure = risk_variance
   class(base_prior), allocatable :: prior_estimator          !< default EmpiricalPrior()
   class(base_distance), allocatable :: distance_estimator    !< default PearsonDistance()
   !> default HierarchicalClustering(); fitted in place
   type(hierarchical_clustering), allocatable :: hierarchical_clustering_estimator
   real(kind=dp) :: min_weight = 0.0_dp
   real(kind=dp) :: max_weight = 1.0_dp
   real(kind=dp), allocatable :: min_weights(:), max_weights(:)
   logical :: single_asset = .false.  !< fitted on one investable asset (no clustering)
contains
   procedure :: fit_impl => herc_fit_impl
   procedure :: class_name => herc_class_name
end type hierarchical_equal_risk_contribution

contains

function herc_class_name(self) result(s)
class(hierarchical_equal_risk_contribution), intent(in) :: self
character(len=:), allocatable :: s
s = 'HierarchicalEqualRiskContribution'
end function herc_class_name

subroutine herc_fit_impl(self, x, y, stat, errmsg)
class(hierarchical_equal_risk_contribution), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
real(kind=dp), allocatable :: lo(:), hi(:), dist(:, :), risks(:), tc(:), fees(:), prev(:), &
   w(:), cw(:), crisk(:), inv(:), z(:, :)
logical, allocatable :: mask(:)
integer, allocatable :: labels(:)
type(return_distribution) :: rd
integer :: n, ni, nc, c, i
stat = 0
if (.not. (is_risk(self%risk_measure) .or. is_extra_risk(self%risk_measure))) then
   stat = skf_value_error
   errmsg = '`risk_measure` must be of type `RiskMeasure` or `ExtraRiskMeasure`'
   return
end if
if (self%risk_measure == extra_skew .or. self%risk_measure == extra_kurtosis) then
   stat = skf_value_error
   errmsg = 'risk_measure currently not supported in HERC'
   return
end if
if (.not. allocated(self%prior_estimator)) allocate (self%prior_estimator, &
   source=empirical_prior())
if (.not. allocated(self%distance_estimator)) &
   allocate (self%distance_estimator, source=pearson_distance())
if (.not. allocated(self%hierarchical_clustering_estimator)) &
   allocate (self%hierarchical_clustering_estimator)
n = size(x, 2)
call convert_weight_bounds(self%min_weight, self%max_weight, self%min_weights, &
   self%max_weights, n, lo, hi, stat, errmsg)
if (stat /= 0) return
call self%prior_estimator%fit(x, y, stat)
if (stat /= 0) then
   errmsg = 'prior estimator fit failed'
   return
end if
call prepare_investable(self, self%prior_estimator%return_distribution, rd)
if (allocated(self%investable_mask)) then
   lo = pack(lo, self%investable_mask)
   hi = pack(hi, self%investable_mask)
end if
call check_investable_weight_bounds(lo, hi, stat, errmsg)
if (stat /= 0) return
ni = size(rd%mu)
self%single_asset = ni == 1
if (ni == 1) then
   self%weights = self%expand_weights([1.0_dp])
   return
end if
call fit_distance_from_prior(self%distance_estimator, rd, dist, stat, errmsg)
if (stat /= 0) return
call check_investable_distances(dist, ni, stat, errmsg)
if (stat /= 0) return
call self%hierarchical_clustering_estimator%fit(dist, stat)
if (stat /= 0) then
   errmsg = 'hierarchical clustering fit failed'
   return
end if
nc = self%hierarchical_clustering_estimator%n_clusters
labels = self%hierarchical_clustering_estimator%labels
z = self%hierarchical_clustering_estimator%linkage_matrix
call investable_costs(self, self%investable_mask, n, tc, fees, prev)
risks = unitary_risks(self%risk_measure, rd, tc, fees, prev)
allocate (w(ni), cw(nc), crisk(nc), inv(ni))
w = 1.0_dp
cw = 1.0_dp
do c = 1, nc
   inv = 0.0_dp
   where (labels == c - 1) inv = 1.0_dp/risks
   inv = inv/sum(inv)
   crisk(c) = portfolio_risk(self%risk_measure, inv, rd, tc, fees, prev)
   where (labels == c - 1) w = inv
end do
call recurse(2*ni - 2)
if (stat /= 0) return
do i = 1, ni
   w(i) = w(i)*cw(labels(i) + 1)
end do
if (.not. all(is_finite(w))) then
   stat = skf_optimization_error
   errmsg = 'Allocation produced non-finite weights.'
   return
end if
w = minimize_relative_weight_deviation(w, lo, hi, stat)
if (stat /= 0) then
   errmsg = 'minimize_relative_weight_deviation failed'
   return
end if
self%weights = self%expand_weights(w)
contains
!> the 0-based cluster labels of the leaves of a node, or -1 if they span several
!> clusters / -2 if the node is exactly one cluster
recursive subroutine recurse(node)
integer, intent(in) :: node
integer, allocatable :: lv(:), lt(:), rt(:)
logical, allocatable :: in_left(:), in_right(:), left_c(:), right_c(:)
real(kind=dp) :: lr, rr, alpha
integer :: k, left, right
if (stat /= 0) return
lv = cluster_leaves(z, node)
if (is_cluster(lv)) return
left = nint(z(node - ni + 1, 1))
right = nint(z(node - ni + 1, 2))
lt = cluster_leaves(z, left)
rt = cluster_leaves(z, right)
allocate (in_left(ni), in_right(ni), left_c(nc), right_c(nc))
in_left = .false.
in_right = .false.
in_left(lt + 1) = .true.
in_right(rt + 1) = .true.
do k = 1, nc
   left_c(k) = all(pack(in_left, labels == k - 1))
   right_c(k) = .not. left_c(k) .and. all(pack(in_right, labels == k - 1))
end do
if (.not. any(left_c) .or. .not. any(right_c)) then
   stat = skf_value_error
   errmsg = 'Corrupted'
   return
end if
lr = sum(crisk, mask=left_c)
rr = sum(crisk, mask=right_c)
alpha = 1.0_dp - lr/(lr + rr)
where (left_c) cw = cw*alpha
where (right_c) cw = cw*(1.0_dp - alpha)
call recurse(left)
call recurse(right)
end subroutine recurse

!> true if the leaves (0-based) form exactly one of the clusters
logical function is_cluster(lv)
integer, intent(in) :: lv(:)
integer :: lab
lab = labels(lv(1) + 1)
is_cluster = all(labels(lv + 1) == lab) .and. count(labels == lab) == size(lv)
end function is_cluster
end subroutine herc_fit_impl

end module skf_herc

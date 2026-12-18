!> Translation of skfolio/optimization/hierarchical/_clustering/_nco.py:
!> NestedClustersOptimization. Assets are clustered (distance estimator on the returns, then
!> HierarchicalClustering); an inner optimization is fitted within each cluster and an outer
!> optimization allocates between the clusters, using the out-of-sample returns of the
!> cluster portfolios obtained by K-fold cross-validation (cv_folds, default 5 as skfolio's
!> cv=None) or their in-sample returns (cv_ignore, skfolio's cv="ignore").
!> skfolio's default inner and outer estimator is MeanRisk; here both must be given
!> (any class(base_optimization) estimator). Combinatorial cross-validation (quantile,
!> quantile_measure) and parallelism (n_jobs) are not translated.
module skf_nco
use skf_kinds, only: dp, is_finite, skf_value_error, skf_optimization_error
use skf_optimization_base, only: base_optimization
use skf_portfolio, only: portfolio
use skf_distance, only: base_distance, pearson_distance
use skf_cluster, only: hierarchical_clustering
use skf_cross_validation, only: cross_val_predict_returns
implicit none
private
public :: nested_clusters_optimization, optimization_holder

!> holder of a fitted optimization estimator
type :: optimization_holder
   class(base_optimization), allocatable :: estimator
end type optimization_holder

type, extends(base_optimization) :: nested_clusters_optimization
   class(base_optimization), allocatable :: inner_estimator  !< required (MeanRisk in skfolio)
   class(base_optimization), allocatable :: outer_estimator  !< required; fitted in place
   class(base_distance), allocatable :: distance_estimator   !< default PearsonDistance()
   !> default HierarchicalClustering(); fitted in place
   type(hierarchical_clustering), allocatable :: clustering_estimator
   integer :: cv_folds = 5            !< number of KFold splits
   logical :: cv_ignore = .false.     !< skfolio cv="ignore"
   ! fitted
   type(optimization_holder), allocatable :: inner_estimators(:) !< one per multi-asset cluster
   real(kind=dp), allocatable :: inner_weights(:, :)  !< (n_clusters, n_assets)
contains
   procedure :: fit_impl => nco_fit_impl
   procedure :: class_name => nco_class_name
end type nested_clusters_optimization

contains

function nco_class_name(self) result(s)
class(nested_clusters_optimization), intent(in) :: self
character(len=:), allocatable :: s
s = 'NestedClustersOptimization'
end function nco_class_name

subroutine nco_fit_impl(self, x, y, stat, errmsg)
class(nested_clusters_optimization), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
integer, allocatable :: labels(:), ids(:)
real(kind=dp), allocatable :: xpred(:, :), r(:), w(:)
type(portfolio) :: p
integer :: n, nobs, nc, c, k, nmulti, i
stat = 0
if (.not. allocated(self%inner_estimator) .or. .not. allocated(self%outer_estimator)) then
   stat = skf_value_error
   errmsg = 'NestedClustersOptimization requires inner_estimator and outer_estimator '// &
      '(MeanRisk, the default in skfolio, is not available).'
   return
end if
if (.not. allocated(self%distance_estimator)) &
   allocate (self%distance_estimator, source=pearson_distance())
if (.not. allocated(self%clustering_estimator)) allocate (self%clustering_estimator)
n = size(x, 2)
nobs = size(x, 1)
call self%distance_estimator%fit(x, stat)
if (stat /= 0) then
   errmsg = 'distance estimator fit failed'
   return
end if
call self%clustering_estimator%fit(self%distance_estimator%distance, stat)
if (stat /= 0) then
   errmsg = 'clustering estimator fit failed'
   return
end if
labels = self%clustering_estimator%labels
nc = maxval(labels) + 1
nmulti = 0
do c = 1, nc
   if (count(labels == c - 1) > 1) nmulti = nmulti + 1
end do
if (allocated(self%inner_estimators)) deallocate (self%inner_estimators)
allocate (self%inner_estimators(nmulti), self%inner_weights(nc, n))
self%inner_weights = 0.0_dp
k = 0
do c = 1, nc
   ids = pack([(i, i=1, n)], labels == c - 1)
   if (size(ids) == 1) then
      self%inner_weights(c, ids(1)) = 1.0_dp
      cycle
   end if
   k = k + 1
   allocate (self%inner_estimators(k)%estimator, source=self%inner_estimator)
   if (present(y)) then
      call self%inner_estimators(k)%estimator%fit(x(:, ids), y)
   else
      call self%inner_estimators(k)%estimator%fit(x(:, ids))
   end if
   if (.not. allocated(self%inner_estimators(k)%estimator%weights)) then
      stat = skf_optimization_error
      errmsg = 'An inner estimator returned no allocation weights.'
      return
   end if
   self%inner_weights(c, ids) = self%inner_estimators(k)%estimator%weights
end do
! outer estimator on the (out-of-sample) returns of the cluster portfolios
allocate (xpred(nobs, nc))
k = 0
do c = 1, nc
   ids = pack([(i, i=1, n)], labels == c - 1)
   if (size(ids) == 1) then
      xpred(:, c) = x(:, ids(1))
      cycle
   end if
   k = k + 1
   if (self%cv_ignore) then
      p = self%inner_estimators(k)%estimator%predict(x(:, ids))
      xpred(:, c) = p%returns
   else
      call cross_val_predict_returns(self%inner_estimator, x(:, ids), y, self%cv_folds, r, &
         stat, errmsg)
      if (stat /= 0) return
      xpred(:, c) = r
   end if
end do
if (present(y)) then
   call self%outer_estimator%fit(xpred, y)
else
   call self%outer_estimator%fit(xpred)
end if
if (.not. allocated(self%outer_estimator%weights)) then
   stat = skf_optimization_error
   errmsg = 'The outer estimator returned no allocation weights.'
   return
end if
w = matmul(self%outer_estimator%weights, self%inner_weights)
if (.not. all(is_finite(w))) then
   stat = skf_optimization_error
   errmsg = 'Allocation produced non-finite weights.'
   return
end if
self%weights = w
end subroutine nco_fit_impl

end module skf_nco

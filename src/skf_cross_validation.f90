!> The parts of sklearn.model_selection.KFold and skfolio/model_selection/_validation.py
!> (cross_val_predict) needed by NestedClustersOptimization and StackingOptimization:
!> unshuffled K-fold splits of the observations and the out-of-sample returns of an
!> optimization estimator fitted on each training set and predicted on its test fold.
module skf_cross_validation
use skf_kinds, only: dp, raise_error, skf_value_error
use skf_optimization_base, only: base_optimization
use skf_portfolio, only: portfolio
implicit none
private
public :: kfold_split, cross_val_predict_returns

contains

!> sklearn KFold(n_splits) without shuffling: test fold k is observations
!> first(k):last(k) (1-based), the first n_obs mod n_splits folds having one more observation
subroutine kfold_split(n_obs, n_splits, first, last, stat)
integer, intent(in) :: n_obs, n_splits
integer, allocatable, intent(out) :: first(:), last(:)
integer, intent(out), optional :: stat
integer :: k, start, sz
if (present(stat)) stat = 0
if (n_splits < 2) then
   call raise_error(skf_value_error, 'k-fold cross-validation requires at least one '// &
      'train/test split by setting n_splits=2 or more', stat)
   return
end if
if (n_splits > n_obs) then
   call raise_error(skf_value_error, 'Cannot have number of splits n_splits greater than '// &
      'the number of samples.', stat)
   return
end if
allocate (first(n_splits), last(n_splits))
start = 1
do k = 1, n_splits
   sz = n_obs/n_splits
   if (k <= mod(n_obs, n_splits)) sz = sz + 1
   first(k) = start
   last(k) = start + sz - 1
   start = start + sz
end do
end subroutine kfold_split

!> skfolio cross_val_predict(estimator, x, y, cv=KFold(n_splits)) with method 'predict':
!> the returns of the predicted portfolios on the test folds, in observation order.
!> The estimator is copied for each fold (as sklearn.clone) and left unchanged.
subroutine cross_val_predict_returns(estimator, x, y, n_splits, r, stat, errmsg)
class(base_optimization), intent(in) :: estimator
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(in) :: n_splits
real(kind=dp), allocatable, intent(out) :: r(:)
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
class(base_optimization), allocatable :: est
integer, allocatable :: first(:), last(:), train(:)
type(portfolio) :: p
integer :: n, k, i
n = size(x, 1)
call kfold_split(n, n_splits, first, last, stat)
if (stat /= 0) then
   errmsg = 'invalid KFold split'
   return
end if
allocate (r(n))
do k = 1, n_splits
   train = [(i, i=1, first(k) - 1), (i, i=last(k) + 1, n)]
   if (allocated(est)) deallocate (est)
   allocate (est, source=estimator)
   if (present(y)) then
      call est%fit(x(train, :), y(train, :), stat=stat)
   else
      call est%fit(x(train, :), stat=stat)
   end if
   if (.not. allocated(est%weights)) then
      stat = skf_value_error
      errmsg = 'An estimator fitted in cross-validation returned no weights.'
      if (allocated(est%error)) errmsg = errmsg//' '//est%error
      return
   end if
   stat = 0
   p = est%predict(x(first(k):last(k), :))
   r(first(k):last(k)) = p%returns
end do
end subroutine cross_val_predict_returns

end module skf_cross_validation

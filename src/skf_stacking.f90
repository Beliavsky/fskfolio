!> Translation of skfolio/optimization/ensemble/_stacking.py: StackingOptimization. The base
!> estimators are fitted on the whole data (their weights are the inner weights) and the
!> final estimator allocates between them, using their out-of-sample portfolio returns from
!> K-fold cross-validation (cv_folds, default 5 as skfolio's cv=None), or their in-sample
!> returns (cv_ignore, skfolio's cv="ignore"), or already fitted estimators (cv_prefit).
!> skfolio's default final estimator is MeanRisk; here it must be given. Combinatorial
!> cross-validation (quantile, quantile_measure) and n_jobs are not translated.
module skf_stacking
use skf_kinds, only: dp, is_finite, skf_value_error, skf_optimization_error
use skf_optimization_base, only: base_optimization
use skf_portfolio, only: portfolio
use skf_cross_validation, only: cross_val_predict_returns
implicit none
private
public :: stacking_optimization, named_estimator

!> a named optimization estimator (skfolio's (name, estimator) tuples)
type :: named_estimator
   character(len=:), allocatable :: name
   class(base_optimization), allocatable :: estimator
end type named_estimator

type, extends(base_optimization) :: stacking_optimization
   type(named_estimator), allocatable :: estimators(:)        !< fitted in place
   class(base_optimization), allocatable :: final_estimator   !< required; fitted in place
   integer :: cv_folds = 5
   logical :: cv_ignore = .false.
   logical :: cv_prefit = .false.     !< estimators already fitted
   ! fitted
   real(kind=dp), allocatable :: inner_weights(:, :)          !< (n_estimators, n_assets)
contains
   procedure :: fit_impl => stacking_fit_impl
   procedure :: class_name => stacking_class_name
end type stacking_optimization

contains

function stacking_class_name(self) result(s)
class(stacking_optimization), intent(in) :: self
character(len=:), allocatable :: s
s = 'StackingOptimization'
end function stacking_class_name

subroutine stacking_fit_impl(self, x, y, stat, errmsg)
class(stacking_optimization), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
real(kind=dp), allocatable :: xpred(:, :), r(:), w(:)
class(base_optimization), allocatable :: est
type(portfolio) :: p
integer :: m, k, j
stat = 0
if (.not. allocated(self%estimators)) then
   stat = skf_value_error
   errmsg = "Invalid 'estimators' attribute, 'estimators' should be a nonempty sequence of "// &
      '(string, estimator) tuples.'
   return
end if
m = size(self%estimators)
if (m == 0) then
   stat = skf_value_error
   errmsg = "Invalid 'estimators' attribute, 'estimators' should be a nonempty sequence of "// &
      '(string, estimator) tuples.'
   return
end if
do k = 1, m
   do j = 1, k - 1
      if (self%estimators(j)%name == self%estimators(k)%name) then
         stat = skf_value_error
         errmsg = 'Names provided are not unique: '//self%estimators(k)%name
         return
      end if
   end do
end do
if (.not. allocated(self%final_estimator)) then
   stat = skf_value_error
   errmsg = 'StackingOptimization requires final_estimator (MeanRisk, the default in '// &
      'skfolio, is not available).'
   return
end if
allocate (self%inner_weights(m, size(x, 2)), xpred(size(x, 1), m))
do k = 1, m
   if (self%cv_prefit) then
      if (.not. self%estimators(k)%estimator%fitted()) then
         stat = skf_value_error
         errmsg = "Estimator '"//self%estimators(k)%name//"' is not fitted."
         return
      end if
   else
      ! keep an unfitted copy (sklearn.clone) for the cross-validation
      if (.not. self%cv_ignore) then
         if (allocated(est)) deallocate (est)
         allocate (est, source=self%estimators(k)%estimator)
      end if
      if (present(y)) then
         call self%estimators(k)%estimator%fit(x, y)
      else
         call self%estimators(k)%estimator%fit(x)
      end if
   end if
   if (.not. allocated(self%estimators(k)%estimator%weights)) then
      stat = skf_optimization_error
      errmsg = "Estimator '"//self%estimators(k)%name//"' returned no allocation weights."
      return
   end if
   self%inner_weights(k, :) = self%estimators(k)%estimator%weights
   if (self%cv_prefit .or. self%cv_ignore) then
      p = self%estimators(k)%estimator%predict(x)
      xpred(:, k) = p%returns
   else
      call cross_val_predict_returns(est, x, y, self%cv_folds, r, stat, errmsg)
      if (stat /= 0) return
      xpred(:, k) = r
   end if
end do
if (present(y)) then
   call self%final_estimator%fit(xpred, y)
else
   call self%final_estimator%fit(xpred)
end if
if (.not. allocated(self%final_estimator%weights)) then
   stat = skf_optimization_error
   errmsg = 'The final estimator returned no allocation weights.'
   return
end if
w = matmul(self%final_estimator%weights, self%inner_weights)
if (.not. all(is_finite(w))) then
   stat = skf_optimization_error
   errmsg = 'Allocation produced non-finite weights.'
   return
end if
self%weights = w
end subroutine stacking_fit_impl

end module skf_stacking

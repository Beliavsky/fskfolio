!> The equivalent of scikit-learn's GridSearchCV used with skfolio estimators and splitters
!> (as in skfolio's examples): each candidate parameter set (set by a user procedure
!> configure(estimator, i)) is fitted on the training set and scored on the test set of
!> each split; the candidate with the best mean test score is refitted on all observations.
!> The score is estimator%score (Sharpe ratio of the predicted portfolio) or, with scoring
!> set, the measure of the predicted portfolio (skfolio make_scorer(measure): risk measures
!> negated). A failed fit scores error_score (NaN by default), as in scikit-learn.
!> Not translated: parallelism, train scores, multi-metric scoring, callable refit.
module skf_grid_search
use, intrinsic :: iso_fortran_env, only: int64
use skf_kinds, only: dp, nan, is_nan, raise_error, skf_value_error, skf_warn
use skf_metrics, only: measure_score
use skf_portfolio, only: portfolio
use skf_optimization_base, only: base_optimization
use skf_walk_forward, only: cv_split
use skf_online_search, only: configure_optimization_iface, rank_scores
implicit none
private
public :: grid_search_cv

type :: grid_search_cv
   ! parameters
   integer :: scoring = 0                !< measure; 0: estimator%score (Sharpe ratio)
   logical :: refit = .true.
   logical :: has_error_score = .false.  !< error_score used for failed fits (else NaN)
   real(kind=dp) :: error_score = 0.0_dp
   logical :: raise_on_error = .false.   !< error_score='raise'
   ! results (cv_results_)
   character(len=:), allocatable :: params(:)        !< candidate labels (if given)
   real(kind=dp), allocatable :: split_test_score(:, :) !< (n_candidates, n_splits)
   real(kind=dp), allocatable :: mean_test_score(:)
   real(kind=dp), allocatable :: std_test_score(:)   !< population std (ddof=0)
   integer, allocatable :: rank_test_score(:)
   real(kind=dp), allocatable :: mean_fit_time(:)
   integer :: best_index = 0                          !< 1-based
   real(kind=dp) :: best_score = 0.0_dp
   class(base_optimization), allocatable :: best_estimator
contains
   procedure :: fit => gs_fit
   procedure :: predict => gs_predict
   procedure :: score => gs_score
end type grid_search_cv

contains

real(kind=dp) function wall_time()
integer(int64) :: c, rate
call system_clock(c, rate)
wall_time = real(c, dp)/real(rate, dp)
end function wall_time

!> fit every candidate on every split (splits from walk_forward%split, kfold%split, ...)
subroutine gs_fit(self, estimator, configure, n_candidates, x, splits, y, labels, stat, &
   errmsg)
class(grid_search_cv), intent(inout) :: self
class(base_optimization), intent(in) :: estimator
procedure(configure_optimization_iface) :: configure
integer, intent(in) :: n_candidates
real(kind=dp), intent(in) :: x(:, :)
type(cv_split), intent(in) :: splits(:)
real(kind=dp), intent(in), optional :: y(:, :)
character(len=*), intent(in), optional :: labels(:)
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
class(base_optimization), allocatable :: est
type(portfolio) :: p
real(kind=dp) :: t, s
integer :: i, k, st, ns
if (present(stat)) stat = 0
ns = size(splits)
if (ns == 0) then
   call raise_error(skf_value_error, 'The cross-validation strategy produced no splits.', &
      stat, errmsg)
   return
end if
if (allocated(self%params)) deallocate (self%params)
if (present(labels)) then
   allocate (character(len=len(labels)) :: self%params(size(labels)))
   self%params = labels
end if
if (allocated(self%split_test_score)) deallocate (self%split_test_score)
if (allocated(self%mean_test_score)) deallocate (self%mean_test_score)
if (allocated(self%std_test_score)) deallocate (self%std_test_score)
if (allocated(self%rank_test_score)) deallocate (self%rank_test_score)
if (allocated(self%mean_fit_time)) deallocate (self%mean_fit_time)
if (allocated(self%best_estimator)) deallocate (self%best_estimator)
allocate (self%split_test_score(n_candidates, ns), self%mean_test_score(n_candidates), &
   self%std_test_score(n_candidates), self%mean_fit_time(n_candidates))
self%mean_fit_time = 0.0_dp
do i = 1, n_candidates
   do k = 1, ns
      if (allocated(est)) deallocate (est)
      allocate (est, source=estimator)
      call configure(est, i)
      t = wall_time()
      if (present(y)) then
         call est%fit(x(splits(k)%train, :), y(splits(k)%train, :), stat=st)
      else
         call est%fit(x(splits(k)%train, :), stat=st)
      end if
      self%mean_fit_time(i) = self%mean_fit_time(i) + (wall_time() - t)/ns
      if (st /= 0 .and. est%raise_on_failure) then
         if (self%raise_on_error) then
            call raise_error(st, est%class_name()//'.fit failed', stat, errmsg)
            return
         end if
         call skf_warn('Estimator fit failed. The score on this train-test partition '// &
            'will be set to the error score.')
         s = nan()
         if (self%has_error_score) s = self%error_score
      else if (self%scoring == 0) then
         s = est%score(x(splits(k)%test, :))
      else
         p = est%predict(x(splits(k)%test, :))
         s = measure_score(self%scoring, p%measure(self%scoring))
      end if
      self%split_test_score(i, k) = s
   end do
   self%mean_test_score(i) = sum(self%split_test_score(i, :))/ns
   self%std_test_score(i) = sqrt(sum((self%split_test_score(i, :) - &
      self%mean_test_score(i))**2)/ns)
end do
self%rank_test_score = rank_scores(self%mean_test_score)
self%best_index = minloc(self%rank_test_score, dim=1)
self%best_score = self%mean_test_score(self%best_index)
if (self%refit) then
   allocate (self%best_estimator, source=estimator)
   call configure(self%best_estimator, self%best_index)
   if (present(y)) then
      call self%best_estimator%fit(x, y, stat=st)
   else
      call self%best_estimator%fit(x, stat=st)
   end if
   if (st /= 0 .and. self%best_estimator%raise_on_failure) then
      call raise_error(st, 'The refit of the best estimator failed.', stat, errmsg)
      return
   end if
end if
end subroutine gs_fit

!> portfolio of the refitted best estimator on x
function gs_predict(self, x) result(p)
class(grid_search_cv), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
type(portfolio) :: p
if (.not. allocated(self%best_estimator)) call raise_error(skf_value_error, &
   'This GridSearchCV instance was not fitted with refit=True.')
p = self%best_estimator%predict(x)
end function gs_predict

!> score of the refitted best estimator on x (with the search's scoring)
real(kind=dp) function gs_score(self, x) result(s)
class(grid_search_cv), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
type(portfolio) :: p
if (.not. allocated(self%best_estimator)) call raise_error(skf_value_error, &
   'This GridSearchCV instance was not fitted with refit=True.')
if (self%scoring == 0) then
   s = self%best_estimator%score(x)
else
   p = self%best_estimator%predict(x)
   s = measure_score(self%scoring, p%measure(self%scoring))
end if
end function gs_score

end module skf_grid_search

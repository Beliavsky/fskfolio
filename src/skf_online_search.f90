!> Translation of skfolio/model_selection/_online/_search.py: OnlineGridSearch, the online
!> hyperparameter search. Each candidate parameter set is evaluated by a full online
!> walk-forward pass (skf_online_validation) and updated through the end of the data, so
!> the best candidate is available fitted on all observations (best_estimator).
!>
!> The parameter grid is a user procedure configure(estimator, i) setting the parameters of
!> candidate i (1..n_candidates) on a copy of the estimator, with optional labels
!> describing the candidates (skfolio's cv_results_["params"]). OnlineRandomizedSearch is
!> the same search over candidates drawn by the user (scipy distributions and numpy's
!> sampling are not reproduced). Portfolio estimators are scored with measures of
!> skf_measures on the online MultiPeriodPortfolio (default Sharpe ratio, risk measures
!> negated); covariance estimators with estimator%score or a user scorer. Several measures
!> give a multi-metric search, the best candidate being selected on refit_metric. Not
!> translated: parallelism, callable refit, metadata routing.
module skf_online_search
use, intrinsic :: iso_fortran_env, only: int64
use skf_kinds, only: dp, nan, is_nan, raise_error, skf_value_error, skf_warn
use skf_measures, only: ratio_sharpe_ratio
use skf_metrics, only: measure_score
use skf_portfolio, only: multi_period_portfolio, portfolio
use skf_population, only: population
use skf_optimization_base, only: base_optimization, portfolio_params
use skf_moments_base, only: base_covariance_estimator
use skf_walk_forward, only: date_offset
use skf_validation, only: entry_rebalancing_iface
use skf_online_validation, only: online_evaluate_optimization, online_evaluate_covariance, &
   optimization_partial_fit_iface, covariance_scorer_iface
implicit none
private
public :: online_grid_search, configure_optimization_iface, configure_covariance_iface, &
   rank_scores

abstract interface
   !> set the parameters of candidate i on the estimator
   subroutine configure_optimization_iface(estimator, i)
      import :: base_optimization
      class(base_optimization), intent(inout) :: estimator
      integer, intent(in) :: i
   end subroutine configure_optimization_iface
   subroutine configure_covariance_iface(estimator, i)
      import :: base_covariance_estimator
      class(base_covariance_estimator), intent(inout) :: estimator
      integer, intent(in) :: i
   end subroutine configure_covariance_iface
end interface

type :: optimization_holder
   class(base_optimization), allocatable :: e
end type optimization_holder

type :: covariance_holder
   class(base_covariance_estimator), allocatable :: e
end type covariance_holder

!> online exhaustive search over n_candidates parameter sets (skfolio OnlineGridSearch)
type :: online_grid_search
   ! parameters
   integer :: warmup_size = 252
   integer :: test_size = 1
   character(len=:), allocatable :: freq
   logical :: has_freq_offset = .false.
   type(date_offset) :: freq_offset
   logical :: previous = .false.
   integer :: purged_size = 0
   logical :: reduce_test = .false.
   integer, allocatable :: scoring(:)   !< measures (portfolio estimators); default Sharpe
   integer :: refit_metric = 1          !< index in scoring of the selection metric
   logical :: refit = .true.            !< keep the best fitted candidate (best_estimator)
   real(kind=dp) :: error_score = 0.0_dp !< score of a failed candidate (NaN if has_error_score
   logical :: has_error_score = .false.  !< is false); raise_on_error stops instead
   logical :: raise_on_error = .false.
   logical :: return_predictions = .false.
   logical :: has_portfolio_params = .false.
   type(portfolio_params) :: portfolio_params
   ! results
   character(len=:), allocatable :: params(:)     !< candidate labels (if given)
   real(kind=dp), allocatable :: mean_score(:, :) !< (n_candidates, n_metrics)
   integer, allocatable :: rank(:, :)             !< (n_candidates, n_metrics), 1 = best
   real(kind=dp), allocatable :: fit_time(:)
   logical, allocatable :: failed(:)
   type(multi_period_portfolio), allocatable :: predictions(:) !< if return_predictions
   integer :: best_index = 0                     !< 1-based
   real(kind=dp) :: best_score = 0.0_dp
   logical :: multimetric = .false.
   logical :: is_portfolio_estimator = .false.
   class(base_optimization), allocatable :: best_estimator
   class(base_covariance_estimator), allocatable :: best_covariance_estimator
contains
   procedure, private :: fit_optimization => ogs_fit_optimization
   procedure, private :: fit_covariance => ogs_fit_covariance
   generic :: fit => fit_optimization, fit_covariance
   procedure :: predict => ogs_predict
   procedure :: score => ogs_score
end type online_grid_search

contains

!> ranks of scores in descending order (1 = best, ties get the minimum rank); NaN scores
!> are ranked last, all NaN gives all ones (skfolio _rank_scores)
function rank_scores(scores) result(r)
real(kind=dp), intent(in) :: scores(:)
integer, allocatable :: r(:)
real(kind=dp), allocatable :: s(:)
integer :: i, j
allocate (r(size(scores)))
if (size(scores) == 0) return
if (all(is_nan(scores))) then
   r = 1
   return
end if
s = scores
where (is_nan(s)) s = minval(scores, mask=.not. is_nan(scores)) - 1.0_dp
do i = 1, size(s)
   r(i) = 1
   do j = 1, size(s)
      if (s(j) > s(i)) r(i) = r(i) + 1
   end do
end do
end function rank_scores

real(kind=dp) function wall_time()
integer(int64) :: c, rate
call system_clock(c, rate)
wall_time = real(c, dp)/real(rate, dp)
end function wall_time

subroutine prepare_results(self, n_candidates, n_metrics, labels)
class(online_grid_search), intent(inout) :: self
integer, intent(in) :: n_candidates, n_metrics
character(len=*), intent(in), optional :: labels(:)
if (allocated(self%params)) deallocate (self%params)
if (present(labels)) then
   allocate (character(len=len(labels)) :: self%params(size(labels)))
   self%params = labels
end if
if (allocated(self%mean_score)) deallocate (self%mean_score)
if (allocated(self%rank)) deallocate (self%rank)
if (allocated(self%fit_time)) deallocate (self%fit_time)
if (allocated(self%failed)) deallocate (self%failed)
if (allocated(self%predictions)) deallocate (self%predictions)
if (allocated(self%best_estimator)) deallocate (self%best_estimator)
if (allocated(self%best_covariance_estimator)) deallocate (self%best_covariance_estimator)
allocate (self%mean_score(n_candidates, n_metrics), self%rank(n_candidates, n_metrics), &
   self%fit_time(n_candidates), self%failed(n_candidates))
self%failed = .false.
self%best_index = 0
self%best_score = nan()
self%multimetric = n_metrics > 1
end subroutine prepare_results

!> ranks, best candidate and the check that at least one candidate succeeded
subroutine select_best(self, stat, errmsg)
class(online_grid_search), intent(inout) :: self
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
integer :: j, m
stat = 0
do j = 1, size(self%mean_score, 2)
   self%rank(:, j) = rank_scores(self%mean_score(:, j))
end do
if (all(self%failed)) then
   stat = skf_value_error
   errmsg = 'All parameter candidates failed during evaluation. It is very likely that '// &
      'your model is misconfigured. You can try to debug the error by setting '// &
      'raise_on_error.'
   return
end if
if (self%refit .or. .not. self%multimetric) then
   m = 1
   if (self%multimetric) m = self%refit_metric
   if (m < 1 .or. m > size(self%mean_score, 2)) then
      stat = skf_value_error
      errmsg = 'refit_metric must be the index of a scoring measure'
      return
   end if
   self%best_index = minloc(self%rank(:, m), dim=1)
   self%best_score = self%mean_score(self%best_index, m)
end if
end subroutine select_best

real(kind=dp) function failed_score(self)
class(online_grid_search), intent(in) :: self
if (self%has_error_score) then
   failed_score = self%error_score
else
   failed_score = nan()
end if
end function failed_score

!> search over the candidates of a portfolio optimization estimator. y: optional targets;
!> partial_fit, entry_rebalancing, observations and assets as in online_predict.
subroutine ogs_fit_optimization(self, estimator, configure, n_candidates, x, y, labels, &
   partial_fit, entry_rebalancing, observations, assets, stat, errmsg)
class(online_grid_search), intent(inout) :: self
class(base_optimization), intent(in) :: estimator
procedure(configure_optimization_iface) :: configure
integer, intent(in) :: n_candidates
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
character(len=*), intent(in), optional :: labels(:)
procedure(optimization_partial_fit_iface), optional :: partial_fit
procedure(entry_rebalancing_iface), optional :: entry_rebalancing
character(len=*), intent(in), optional :: observations(:), assets(:)
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
class(base_optimization), allocatable :: cand
type(optimization_holder), allocatable :: kept(:)
type(date_offset), allocatable :: off
type(multi_period_portfolio) :: mpp
integer, allocatable :: measures(:)
character(len=:), allocatable :: msg
real(kind=dp) :: t
integer :: i, j, st
if (allocated(self%scoring)) then
   measures = self%scoring
else
   measures = [ratio_sharpe_ratio]
end if
self%is_portfolio_estimator = .true.
call prepare_results(self, n_candidates, size(measures), labels)
if (self%return_predictions) allocate (self%predictions(n_candidates))
allocate (kept(n_candidates))
if (self%has_freq_offset) off = self%freq_offset
do i = 1, n_candidates
   if (allocated(cand)) deallocate (cand)
   allocate (cand, source=estimator)
   call configure(cand, i)
   t = wall_time()
   if (self%has_portfolio_params) then
      call online_evaluate_optimization(cand, x, mpp, y, self%warmup_size, self%test_size, &
         self%purged_size, self%reduce_test, self%freq, off, self%previous, &
         observations, assets, self%portfolio_params, entry_rebalancing, partial_fit, &
         refit_last=.true., stat=st, errmsg=msg)
   else
      call online_evaluate_optimization(cand, x, mpp, y, self%warmup_size, self%test_size, &
         self%purged_size, self%reduce_test, self%freq, off, self%previous, &
         observations, assets, entry_rebalancing=entry_rebalancing, &
         partial_fit=partial_fit, refit_last=.true., stat=st, errmsg=msg)
   end if
   self%fit_time(i) = wall_time() - t
   if (st /= 0) then
      if (self%raise_on_error) then
         call raise_error(st, msg, stat, errmsg)
         return
      end if
      call skf_warn('Estimator fit failed. The score will be set to the error score. '// &
         'Details: '//msg)
      self%failed(i) = .true.
      self%mean_score(i, :) = failed_score(self)
      cycle
   end if
   do j = 1, size(measures)
      self%mean_score(i, j) = measure_score(measures(j), mpp%measure(measures(j)))
   end do
   if (self%return_predictions) self%predictions(i) = mpp
   if (self%refit) allocate (kept(i)%e, source=cand)
end do
call select_best(self, st, msg)
if (st /= 0) then
   call raise_error(st, msg, stat, errmsg)
   return
end if
if (self%refit .and. self%best_index > 0) then
   if (allocated(kept(self%best_index)%e)) &
      allocate (self%best_estimator, source=kept(self%best_index)%e)
end if
if (present(stat)) stat = 0
end subroutine ogs_fit_optimization

!> search over the candidates of a covariance estimator, scored by estimator%score (mean
!> Gaussian log-likelihood of each test window) or by the scorer
subroutine ogs_fit_covariance(self, estimator, configure, n_candidates, x, labels, scorer, &
   observations, stat, errmsg)
class(online_grid_search), intent(inout) :: self
class(base_covariance_estimator), intent(in) :: estimator
procedure(configure_covariance_iface) :: configure
integer, intent(in) :: n_candidates
real(kind=dp), intent(in) :: x(:, :)
character(len=*), intent(in), optional :: labels(:)
procedure(covariance_scorer_iface), optional :: scorer
character(len=*), intent(in), optional :: observations(:)
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
class(base_covariance_estimator), allocatable :: cand
type(covariance_holder), allocatable :: kept(:)
type(date_offset), allocatable :: off
real(kind=dp), allocatable :: scores(:)
character(len=:), allocatable :: msg
real(kind=dp) :: t
integer :: i, st
self%is_portfolio_estimator = .false.
call prepare_results(self, n_candidates, 1, labels)
allocate (kept(n_candidates))
if (self%has_freq_offset) off = self%freq_offset
do i = 1, n_candidates
   if (allocated(cand)) deallocate (cand)
   allocate (cand, source=estimator)
   call configure(cand, i)
   t = wall_time()
   call online_evaluate_covariance(cand, x, scores, self%warmup_size, self%test_size, &
      self%purged_size, self%reduce_test, self%freq, off, self%previous, &
      observations, scorer, refit_last=.true., stat=st, errmsg=msg)
   self%fit_time(i) = wall_time() - t
   if (st /= 0) then
      if (self%raise_on_error) then
         call raise_error(st, msg, stat, errmsg)
         return
      end if
      call skf_warn('Estimator fit failed. The score will be set to the error score. '// &
         'Details: '//msg)
      self%failed(i) = .true.
      self%mean_score(i, 1) = failed_score(self)
      cycle
   end if
   self%mean_score(i, 1) = sum(scores)/size(scores)
   if (self%refit) allocate (kept(i)%e, source=cand)
end do
call select_best(self, st, msg)
if (st /= 0) then
   call raise_error(st, msg, stat, errmsg)
   return
end if
if (self%refit .and. self%best_index > 0) then
   if (allocated(kept(self%best_index)%e)) &
      allocate (self%best_covariance_estimator, source=kept(self%best_index)%e)
end if
if (present(stat)) stat = 0
end subroutine ogs_fit_covariance

!> portfolio of the best estimator on x
function ogs_predict(self, x) result(p)
class(online_grid_search), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
type(portfolio) :: p
if (.not. allocated(self%best_estimator)) call raise_error(skf_value_error, &
   'This OnlineGridSearch instance has no best_estimator: call fit with refit first.')
p = self%best_estimator%predict(x)
end function ogs_predict

!> score of the best estimator on x (Sharpe ratio, or the covariance log-likelihood)
real(kind=dp) function ogs_score(self, x) result(s)
class(online_grid_search), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
if (allocated(self%best_estimator)) then
   s = self%best_estimator%score(x)
else if (allocated(self%best_covariance_estimator)) then
   s = self%best_covariance_estimator%score(x)
else
   s = nan()
   call raise_error(skf_value_error, &
      'This OnlineGridSearch instance has no best estimator: call fit with refit first.')
end if
end function ogs_score

end module skf_online_search

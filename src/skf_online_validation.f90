!> Translation of skfolio/model_selection/_online/_validation.py: online_predict and
!> online_score. A single stateful estimator walks forward through the data: it is fitted on
!> the first warmup_size observations, then at each step it predicts (or is scored) on the
!> next test window and is updated with the newly observed data.
!>
!> Incremental updates (skfolio's partial_fit): portfolio optimization estimators are updated
!> by a user procedure (optimization_partial_fit_iface) receiving the new observations;
!> without one, the estimator is refitted on all the observations seen so far, which is
!> what partial_fit computes for estimators built on exponentially weighted moments (e.g.
!> HierarchicalRiskParity(prior_estimator=EmpiricalPrior(EWMu, EWCovariance))). Covariance
!> estimators with partial_fit (EWCovariance, RegimeAdjustedEWCovariance) are updated
!> incrementally; other covariance estimators are refitted on the history (skfolio raises a
!> TypeError for estimators without partial_fit). The warmup always uses fit, which resets
!> the state of the copy of the estimator (skfolio clones the estimator and calls
!> partial_fit).
!>
!> Not translated: parallelism (n_jobs, verbose, pre_dispatch), metadata routing (params),
!> scikit-learn scorer objects; scoring of portfolio estimators is a measure identifier of
!> skf_measures (risk measures negated), scoring of covariance estimators a user function.
module skf_online_validation
use skf_kinds, only: dp, raise_error, skf_value_error, skf_type_error
use skf_io, only: label_len
use skf_measures, only: ratio_sharpe_ratio
use skf_metrics, only: measure_score
use skf_portfolio, only: portfolio, multi_period_portfolio
use skf_population, only: population
use skf_optimization_base, only: base_optimization, pparams => portfolio_params
use skf_moments_base, only: base_covariance_estimator
use skf_covariance_ew, only: ew_covariance
use skf_covariance_regime, only: regime_adjusted_ew_covariance
use skf_walk_forward, only: walk_forward, cv_split, date_offset
use skf_validation, only: named_estimator, entry_rebalancing_iface, &
   propagate_previous_weights, build_multi_period_portfolio, resolve_evaluation_params, &
   observation_labels
implicit none
private
public :: online_predict, online_score, online_score_per_step, online_windows, &
   online_evaluate_optimization, online_evaluate_covariance, update_covariance, &
   optimization_partial_fit_iface, covariance_scorer_iface

abstract interface
   !> incremental update of an optimization estimator with the new observations x (and y)
   subroutine optimization_partial_fit_iface(estimator, x, y, stat)
      import :: base_optimization, dp
      class(base_optimization), intent(inout) :: estimator
      real(kind=dp), intent(in) :: x(:, :)
      real(kind=dp), intent(in), optional :: y(:, :)
      integer, intent(out) :: stat
   end subroutine optimization_partial_fit_iface
   !> score of a fitted covariance estimator on the test returns (greater is better)
   real(kind=dp) function covariance_scorer_iface(estimator, x_test)
      import :: base_covariance_estimator, dp
      class(base_covariance_estimator), intent(in) :: estimator
      real(kind=dp), intent(in) :: x_test(:, :)
   end function covariance_scorer_iface
end interface

!> online_predict(estimator, x, pred, ...): a MultiPeriodPortfolio (a Population for a
!> collection of named estimators)
interface online_predict
   module procedure op_single, op_collection
end interface online_predict

!> online_score(estimator, x, ...): the measure of the online MultiPeriodPortfolio of an
!> optimization estimator, or the mean per-step score of a covariance estimator
interface online_score
   module procedure os_optimization, os_covariance
end interface online_score

contains

!> The online walk-forward windows (WalkForward with train_size=warmup_size and
!> expand_train): the training end train_end(k) and the test window
!> test_first(k):test_last(k) of each step (1-based). With freq, warmup_size and test_size
!> count periods and observations holds the dates ('YYYY-MM-DD').
subroutine online_windows(n, train_end, test_first, test_last, warmup_size, test_size, &
   purged_size, reduce_test, freq, freq_offset, previous, observations, stat, errmsg)
integer, intent(in) :: n
integer, allocatable, intent(out) :: train_end(:), test_first(:), test_last(:)
integer, intent(in), optional :: warmup_size, test_size, purged_size
logical, intent(in), optional :: reduce_test, previous
character(len=*), intent(in), optional :: freq
type(date_offset), intent(in), optional :: freq_offset
character(len=*), intent(in), optional :: observations(:)
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(walk_forward) :: wf
type(cv_split), allocatable :: splits(:)
character(len=:), allocatable :: msg
integer :: st, k
allocate (train_end(0), test_first(0), test_last(0))
wf%train_size = 252
wf%test_size = 1
if (present(warmup_size)) wf%train_size = warmup_size
if (present(test_size)) wf%test_size = test_size
if (present(purged_size)) wf%purged_size = purged_size
if (present(reduce_test)) wf%reduce_test = reduce_test
if (present(previous)) wf%previous = previous
if (present(freq)) wf%freq = freq
if (present(freq_offset)) then
   wf%has_freq_offset = .true.
   wf%freq_offset = freq_offset
end if
wf%expand_train = .true.
if (wf%train_size < 1) then
   call raise_error(skf_value_error, 'warmup_size must be >= 1, got '//itoa(wf%train_size)// &
      '.', stat, errmsg)
   return
end if
if (wf%test_size < 1) then
   call raise_error(skf_value_error, 'test_size must be >= 1, got '//itoa(wf%test_size)//'.', &
      stat, errmsg)
   return
end if
if (present(observations)) then
   call wf%split(n, splits, observations, st, msg)
else
   call wf%split(n, splits, stat=st, errmsg=msg)
end if
if (st == 0 .and. size(splits) == 0) then
   st = skf_value_error
   msg = 'Not enough observations for at least one test window with warmup_size='// &
      itoa(wf%train_size)//', test_size='//itoa(wf%test_size)//', purged_size='// &
      itoa(wf%purged_size)//'.'
end if
if (st /= 0) then
   call raise_error(st, msg, stat, errmsg)
   return
end if
if (present(stat)) stat = 0
deallocate (train_end, test_first, test_last)
allocate (train_end(size(splits)), test_first(size(splits)), test_last(size(splits)))
do k = 1, size(splits)
   train_end(k) = splits(k)%train(size(splits(k)%train))
   test_first(k) = splits(k)%test(1)
   test_last(k) = splits(k)%test(size(splits(k)%test))
end do
end subroutine online_windows

function itoa(i) result(s)
integer, intent(in) :: i
character(len=:), allocatable :: s
character(len=24) :: buf
write (buf, '(i0)') i
s = trim(buf)
end function itoa

!> fit (first = .true., on x(1:i1)) or update the optimization estimator with x(i0:i1)
subroutine update_optimization(est, x, y, i0, i1, first, partial_fit, st, msg)
class(base_optimization), intent(inout) :: est
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(in) :: i0, i1
logical, intent(in) :: first
procedure(optimization_partial_fit_iface), optional :: partial_fit
integer, intent(out) :: st
character(len=:), allocatable, intent(out) :: msg
if (present(partial_fit) .and. .not. first) then
   if (present(y)) then
      call partial_fit(est, x(i0:i1, :), y(i0:i1, :), st)
   else
      call partial_fit(est, x(i0:i1, :), stat=st)
   end if
else
   if (present(y)) then
      call est%fit(x(1:i1, :), y(1:i1, :), stat=st)
   else
      call est%fit(x(1:i1, :), stat=st)
   end if
end if
if (st /= 0) then
   if (est%raise_on_failure) then
      msg = est%class_name()//'.partial_fit failed'
      if (allocated(est%error)) msg = msg//': '//est%error
   else
      st = 0
   end if
end if
end subroutine update_optimization

!> fit (first) or incrementally update a covariance estimator: partial_fit on x(i0:i1) for
!> the EW estimators, otherwise a refit on x(1:i1)
subroutine update_covariance(est, x, i0, i1, first, stat)
class(base_covariance_estimator), intent(inout) :: est
real(kind=dp), intent(in) :: x(:, :)
integer, intent(in) :: i0, i1
logical, intent(in) :: first
integer, intent(out) :: stat
if (first) then
   call est%fit(x(1:i1, :), stat)
   return
end if
select type (est)
type is (ew_covariance)
   call est%partial_fit(x(i0:i1, :), stat)
type is (regime_adjusted_ew_covariance)
   call est%partial_fit(x(i0:i1, :), stat)
class default
   call est%fit(x(1:i1, :), stat)
end select
end subroutine update_covariance

!> The online evaluation of an optimization estimator, updated in place (skfolio
!> _online_predict on an already cloned estimator): the MultiPeriodPortfolio of the
!> predicted test windows. With refit_last, the estimator is finally updated with the
!> observations after the last training window (as the online searches do).
subroutine online_evaluate_optimization(est, x, mpp, y, warmup_size, test_size, &
   purged_size, reduce_test, freq, freq_offset, previous, observations, assets, &
   portfolio_params, entry_rebalancing, partial_fit, refit_last, name, tag, stat, errmsg)
class(base_optimization), intent(inout) :: est
real(kind=dp), intent(in) :: x(:, :)
type(multi_period_portfolio), intent(out) :: mpp
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(in), optional :: warmup_size, test_size, purged_size
logical, intent(in), optional :: reduce_test, previous, refit_last
character(len=*), intent(in), optional :: freq, name, tag
type(date_offset), intent(in), optional :: freq_offset
character(len=*), intent(in), optional :: observations(:), assets(:)
type(pparams), intent(in), optional :: portfolio_params
procedure(entry_rebalancing_iface), optional :: entry_rebalancing
procedure(optimization_partial_fit_iface), optional :: partial_fit
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
integer, allocatable :: train_end(:), t0(:), t1(:)
character(len=label_len), allocatable :: obs(:)
type(portfolio), allocatable :: ports(:)
type(pparams) :: mp
character(len=:), allocatable :: msg, nm, tg
logical :: explicit, needs, pending
integer :: st, k, last, n
n = size(x, 1)
pending = .false.
obs = observation_labels(n, observations)
call resolve_evaluation_params(est, portfolio_params, mp, explicit)
needs = est%needs_previous_weights()
call online_windows(n, train_end, t0, t1, warmup_size, test_size, purged_size, reduce_test, &
   freq, freq_offset, previous, observations, st, msg)
if (st /= 0) go to 900
pending = present(entry_rebalancing)
if (pending) call entry_rebalancing(est, .true.)
call update_optimization(est, x, y, 1, train_end(1), .true., partial_fit, st, msg)
if (st /= 0) go to 900
last = train_end(1)
allocate (ports(size(train_end)))
do k = 1, size(train_end)
   if (train_end(k) > last) then
      call update_optimization(est, x, y, last + 1, train_end(k), .false., partial_fit, st, &
         msg)
      if (st /= 0) go to 900
      last = train_end(k)
   end if
   if (allocated(est%weights_2d)) then
      st = skf_value_error
      msg = 'online_predict requires one Portfolio per step. The estimator returned a '// &
         'Population.'
      go to 900
   end if
   ports(k) = est%predict(x(t0(k):t1(k), :), observations=obs(t0(k):t1(k)))
   if (present(assets)) ports(k)%assets = assets
   if (pending) then
      call entry_rebalancing(est, .false.)
      pending = .false.
   end if
   if (needs .and. .not. ports(k)%failed .and. ports(k)%n_observations() > 0) &
      est%previous_weights = ports(k)%ending_weights
end do
if (present(refit_last)) then
   if (refit_last .and. t1(size(t1)) > last) then
      call update_optimization(est, x, y, last + 1, n, .false., partial_fit, st, msg)
      if (st /= 0) go to 900
   end if
end if
if (.not. needs) call propagate_previous_weights(ports)
if (present(name)) then
   nm = name
else if (allocated(mp%name)) then
   nm = mp%name
end if
if (present(tag)) then
   tg = tag
else if (allocated(mp%tag)) then
   tg = mp%tag
end if
mpp = build_multi_period_portfolio(ports, mp, explicit, nm, tg)
if (present(stat)) stat = 0
return
900 if (pending) call entry_rebalancing(est, .false.)
call raise_error(st, msg, stat, errmsg)
end subroutine online_evaluate_optimization

!> online_predict of one optimization estimator (a copy is updated; estimator is unchanged)
subroutine op_single(estimator, x, pred, y, warmup_size, test_size, purged_size, &
   reduce_test, freq, freq_offset, previous, observations, assets, portfolio_params, &
   entry_rebalancing, partial_fit, stat, errmsg)
class(base_optimization), intent(in) :: estimator
real(kind=dp), intent(in) :: x(:, :)
type(multi_period_portfolio), intent(out) :: pred
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(in), optional :: warmup_size, test_size, purged_size
logical, intent(in), optional :: reduce_test, previous
character(len=*), intent(in), optional :: freq
type(date_offset), intent(in), optional :: freq_offset
character(len=*), intent(in), optional :: observations(:), assets(:)
type(pparams), intent(in), optional :: portfolio_params
procedure(entry_rebalancing_iface), optional :: entry_rebalancing
procedure(optimization_partial_fit_iface), optional :: partial_fit
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
class(base_optimization), allocatable :: est
allocate (est, source=estimator)
call online_evaluate_optimization(est, x, pred, y, warmup_size, test_size, purged_size, &
   reduce_test, freq, freq_offset, previous, observations, assets, portfolio_params, &
   entry_rebalancing, partial_fit, stat=stat, errmsg=errmsg)
end subroutine op_single

!> online_predict of a collection of named estimators: one MultiPeriodPortfolio per
!> estimator (name and tag = the estimator's name)
subroutine op_collection(estimators, x, pred, y, warmup_size, test_size, purged_size, &
   reduce_test, freq, freq_offset, previous, observations, assets, portfolio_params, &
   entry_rebalancing, partial_fit, stat, errmsg)
type(named_estimator), intent(in) :: estimators(:)
real(kind=dp), intent(in) :: x(:, :)
type(population), intent(out) :: pred
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(in), optional :: warmup_size, test_size, purged_size
logical, intent(in), optional :: reduce_test, previous
character(len=*), intent(in), optional :: freq
type(date_offset), intent(in), optional :: freq_offset
character(len=*), intent(in), optional :: observations(:), assets(:)
type(pparams), intent(in), optional :: portfolio_params
procedure(entry_rebalancing_iface), optional :: entry_rebalancing
procedure(optimization_partial_fit_iface), optional :: partial_fit
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
class(base_optimization), allocatable :: est
type(multi_period_portfolio) :: mpp
integer :: i, j, st
character(len=:), allocatable :: msg
if (present(stat)) stat = 0
allocate (pred%items(0))
if (size(estimators) == 0) then
   call raise_error(skf_value_error, 'Received an empty collection of estimators.', stat, &
      errmsg)
   return
end if
do i = 1, size(estimators)
   do j = 1, i - 1
      if (estimators(j)%name == estimators(i)%name) then
         call raise_error(skf_value_error, 'Estimator names must be unique, got '// &
            "duplicated names: ['"//estimators(i)%name//"'].", stat, errmsg)
         return
      end if
   end do
end do
if (present(portfolio_params)) then
   if (allocated(portfolio_params%name) .or. allocated(portfolio_params%tag)) then
      call raise_error(skf_value_error, "['name', 'tag'] cannot be set in "// &
         '`portfolio_params` when `online_predict` receives a collection of '// &
         '`(name, estimator)` pairs.', stat, errmsg)
      return
   end if
end if
do i = 1, size(estimators)
   if (allocated(est)) deallocate (est)
   allocate (est, source=estimators(i)%estimator)
   call online_evaluate_optimization(est, x, mpp, y, warmup_size, test_size, purged_size, &
      reduce_test, freq, freq_offset, previous, observations, assets, portfolio_params, &
      entry_rebalancing, partial_fit, name=estimators(i)%name, tag=estimators(i)%name, &
      stat=st, errmsg=msg)
   if (st /= 0) then
      call raise_error(st, msg, stat, errmsg)
      return
   end if
   call pred%append(mpp)
end do
end subroutine op_collection

!> online_score of an optimization estimator: the score of the online MultiPeriodPortfolio
!> for the measure scoring (default Sharpe ratio; risk measures are negated)
real(kind=dp) function os_optimization(estimator, x, y, warmup_size, test_size, purged_size, &
   reduce_test, freq, freq_offset, previous, observations, scoring, portfolio_params, &
   entry_rebalancing, partial_fit, stat, errmsg) result(s)
class(base_optimization), intent(in) :: estimator
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(in), optional :: warmup_size, test_size, purged_size
logical, intent(in), optional :: reduce_test, previous
character(len=*), intent(in), optional :: freq
type(date_offset), intent(in), optional :: freq_offset
character(len=*), intent(in), optional :: observations(:)
integer, intent(in), optional :: scoring
type(pparams), intent(in), optional :: portfolio_params
procedure(entry_rebalancing_iface), optional :: entry_rebalancing
procedure(optimization_partial_fit_iface), optional :: partial_fit
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(multi_period_portfolio) :: mpp
integer :: m, st
s = 0.0_dp
m = ratio_sharpe_ratio
if (present(scoring)) m = scoring
call op_single(estimator, x, mpp, y, warmup_size, test_size, purged_size, reduce_test, &
   freq, freq_offset, previous, observations, portfolio_params=portfolio_params, &
   entry_rebalancing=entry_rebalancing, partial_fit=partial_fit, stat=st, errmsg=errmsg)
if (present(stat)) stat = st
if (st /= 0) then
   if (.not. present(stat)) call raise_error(st, 'online_score failed')
   return
end if
s = measure_score(m, mpp%measure(m))
end function os_optimization

!> The online evaluation of a covariance estimator, updated in place: the score of each
!> test window (estimator%score, the Gaussian log-likelihood, or the scorer). With
!> refit_last, the estimator is finally updated through the last observation.
subroutine online_evaluate_covariance(est, x, scores, warmup_size, test_size, purged_size, &
   reduce_test, freq, freq_offset, previous, observations, scorer, refit_last, stat, errmsg)
class(base_covariance_estimator), intent(inout) :: est
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), allocatable, intent(out) :: scores(:)
integer, intent(in), optional :: warmup_size, test_size, purged_size
logical, intent(in), optional :: reduce_test, previous, refit_last
character(len=*), intent(in), optional :: freq
type(date_offset), intent(in), optional :: freq_offset
character(len=*), intent(in), optional :: observations(:)
procedure(covariance_scorer_iface), optional :: scorer
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
integer, allocatable :: train_end(:), t0(:), t1(:)
character(len=:), allocatable :: msg
integer :: st, k, last, n
n = size(x, 1)
allocate (scores(0))
call online_windows(n, train_end, t0, t1, warmup_size, test_size, purged_size, reduce_test, &
   freq, freq_offset, previous, observations, st, msg)
if (st /= 0) go to 900
call update_covariance(est, x, 1, train_end(1), .true., st)
if (st /= 0) go to 800
last = train_end(1)
deallocate (scores)
allocate (scores(size(train_end)))
do k = 1, size(train_end)
   if (train_end(k) > last) then
      call update_covariance(est, x, last + 1, train_end(k), .false., st)
      if (st /= 0) go to 800
      last = train_end(k)
   end if
   if (present(scorer)) then
      scores(k) = scorer(est, x(t0(k):t1(k), :))
   else
      scores(k) = est%score(x(t0(k):t1(k), :), st)
      if (st /= 0) go to 800
   end if
end do
if (present(refit_last)) then
   if (refit_last .and. t1(size(t1)) > last) then
      call update_covariance(est, x, last + 1, n, .false., st)
      if (st /= 0) go to 800
   end if
end if
if (present(stat)) stat = 0
return
800 msg = 'The covariance estimator failed during the online evaluation.'
900 call raise_error(st, msg, stat, errmsg)
end subroutine online_evaluate_covariance

!> online_score(per_step=True) of a covariance estimator: the score of each test window
function online_score_per_step(estimator, x, warmup_size, test_size, purged_size, &
   reduce_test, freq, freq_offset, previous, observations, scorer, stat, errmsg) result(s)
class(base_covariance_estimator), intent(in) :: estimator
real(kind=dp), intent(in) :: x(:, :)
integer, intent(in), optional :: warmup_size, test_size, purged_size
logical, intent(in), optional :: reduce_test, previous
character(len=*), intent(in), optional :: freq
type(date_offset), intent(in), optional :: freq_offset
character(len=*), intent(in), optional :: observations(:)
procedure(covariance_scorer_iface), optional :: scorer
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
real(kind=dp), allocatable :: s(:)
class(base_covariance_estimator), allocatable :: est
allocate (est, source=estimator)
call online_evaluate_covariance(est, x, s, warmup_size, test_size, purged_size, &
   reduce_test, freq, freq_offset, previous, observations, scorer, stat=stat, errmsg=errmsg)
end function online_score_per_step

!> online_score of a covariance estimator: the mean of the per-step scores
real(kind=dp) function os_covariance(estimator, x, warmup_size, test_size, purged_size, &
   reduce_test, freq, freq_offset, previous, observations, scorer, stat, errmsg) result(s)
class(base_covariance_estimator), intent(in) :: estimator
real(kind=dp), intent(in) :: x(:, :)
integer, intent(in), optional :: warmup_size, test_size, purged_size
logical, intent(in), optional :: reduce_test, previous
character(len=*), intent(in), optional :: freq
type(date_offset), intent(in), optional :: freq_offset
character(len=*), intent(in), optional :: observations(:)
procedure(covariance_scorer_iface), optional :: scorer
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
real(kind=dp), allocatable :: v(:)
class(base_covariance_estimator), allocatable :: est
allocate (est, source=estimator)
call online_evaluate_covariance(est, x, v, warmup_size, test_size, purged_size, &
   reduce_test, freq, freq_offset, previous, observations, scorer, stat=stat, errmsg=errmsg)
s = 0.0_dp
if (size(v) > 0) s = sum(v)/size(v)
end function os_covariance

end module skf_online_validation

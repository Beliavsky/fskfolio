!> Translation of skfolio/model_selection/_validation.py: cross_val_predict, the
!> out-of-sample portfolios of an optimization estimator fitted on the training sets and
!> predicted on the test sets of a cross-validator. Single-path splitters (WalkForward,
!> KFold, an explicit list of splits) give a MultiPeriodPortfolio; multi-path splitters
!> (CombinatorialPurgedCV, MultipleRandomizedCV) give a Population of MultiPeriodPortfolios,
!> one per path. A collection of named estimators gives a Population, ordered by estimator
!> then path.
!>
!> As in skfolio, when the estimator needs previous weights (weight drift, transaction
!> costs, previous-weights fallback) and the splitter is sequential (WalkForward,
!> MultipleRandomizedCV, or explicit splits flagged sequential), the folds of each path are
!> run in order and the ending weights of each portfolio become the previous weights of the
!> next fit; otherwise the folds are fitted independently and, for sequential splitters,
!> the previous weights are assigned afterwards (for turnover and costs).
!>
!> Differences from skfolio: parallelism (n_jobs, pre_dispatch, verbose), metadata routing
!> (params), Pipelines, FrozenEstimator and the `method` argument are not translated.
!> portfolio_params is a portfolio_params value (skf_optimization_base): when given, all its
!> measure parameters and weight_drift override the estimator's (a Python dict may give a
!> subset). entry_rebalancing_params is a user procedure that changes the estimator for the
!> first portfolio of each sequential path. Observations are labelled by the observations
!> argument (default: 0-based observation numbers, as with a numpy array).
module skf_validation
use skf_kinds, only: dp, raise_error, skf_value_error, skf_type_error
use skf_io, only: label_len
use skf_portfolio, only: portfolio, multi_period_portfolio, make_portfolio, &
   make_multi_period_portfolio
use skf_population, only: population
use skf_optimization_base, only: base_optimization, portfolio_params
use skf_walk_forward, only: walk_forward, cv_split
use skf_combinatorial, only: combinatorial_purged_cv, combinatorial_split, index_array
use skf_randomized_cv, only: multiple_randomized_cv, randomized_split
use skf_cross_validation, only: kfold_split
implicit none
private
public :: kfold, named_estimator, cross_val_predict, entry_rebalancing_iface, &
   propagate_previous_weights, with_previous_weights, build_multi_period_portfolio, &
   resolve_evaluation_params, observation_labels, make_named_estimator

!> sklearn KFold without shuffling (contiguous test folds, the first n mod n_splits folds
!> having one more observation)
type :: kfold
   integer :: n_splits = 5
contains
   procedure :: split => kf_split
   procedure :: get_n_splits => kf_get_n_splits
end type kfold

!> one element of a collection of (name, estimator) pairs
type :: named_estimator
   character(len=:), allocatable :: name
   class(base_optimization), allocatable :: estimator
end type named_estimator

abstract interface
   !> change the estimator for the first portfolio of a path (entry = .true.) and restore
   !> its regular parameters (entry = .false.; used by the online validation only)
   subroutine entry_rebalancing_iface(estimator, entry)
      import :: base_optimization
      class(base_optimization), intent(inout) :: estimator
      logical, intent(in) :: entry
   end subroutine entry_rebalancing_iface
end interface

!> one fit: training observations, one or more test sets, optional asset subset and the
!> path (1-based) of each test set
type :: cv_task
   integer, allocatable :: train(:)
   type(index_array), allocatable :: tests(:)
   integer, allocatable :: cols(:)
   integer, allocatable :: path(:)
end type cv_task

!> cross_val_predict(estimator, x, cv, pred, ...): see the module documentation
interface cross_val_predict
   module procedure cvp_walk_forward, cvp_kfold, cvp_splits, cvp_combinatorial, &
      cvp_randomized, cvpc_walk_forward, cvpc_kfold, cvpc_splits, cvpc_combinatorial, &
      cvpc_randomized
end interface cross_val_predict

contains

! ================================================================ KFold

subroutine kf_split(self, n_samples, splits, stat, errmsg)
class(kfold), intent(in) :: self
integer, intent(in) :: n_samples
type(cv_split), allocatable, intent(out) :: splits(:)
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
integer, allocatable :: first(:), last(:)
integer :: k, i, st
allocate (splits(0))
call kfold_split(n_samples, self%n_splits, first, last, st)
if (st /= 0) then
   call raise_error(skf_value_error, 'Cannot have number of splits n_splits='// &
      itoa(self%n_splits)//' greater than the number of samples or smaller than 2.', &
      stat, errmsg)
   return
end if
if (present(stat)) stat = 0
deallocate (splits)
allocate (splits(self%n_splits))
do k = 1, self%n_splits
   splits(k)%train = [(i, i=1, first(k) - 1), (i, i=last(k) + 1, n_samples)]
   splits(k)%test = [(i, i=first(k), last(k))]
end do
end subroutine kf_split

integer function kf_get_n_splits(self) result(n)
class(kfold), intent(in) :: self
n = self%n_splits
end function kf_get_n_splits

! ================================================================ helpers

function itoa(i) result(s)
integer, intent(in) :: i
character(len=:), allocatable :: s
character(len=24) :: buf
write (buf, '(i0)') i
s = trim(buf)
end function itoa

!> a named estimator (copy of estimator)
function make_named_estimator(name, estimator) result(ne)
character(len=*), intent(in) :: name
class(base_optimization), intent(in) :: estimator
type(named_estimator) :: ne
ne%name = name
allocate (ne%estimator, source=estimator)
end function make_named_estimator

!> observation labels: the given ones, otherwise 0-based observation numbers
function observation_labels(n, observations) result(obs)
integer, intent(in) :: n
character(len=*), intent(in), optional :: observations(:)
character(len=label_len), allocatable :: obs(:)
integer :: i
allocate (obs(n))
if (present(observations)) then
   obs = observations(1:n)
else
   do i = 1, n
      write (obs(i), '(i0)') i - 1
   end do
end if
end function observation_labels

!> skfolio _resolve_evaluation_portfolio_params: the parameters of the resulting
!> multi-period portfolios (the evaluation ones when given, else the estimator's measure
!> parameters, without name and tag) and the estimator carrying the evaluation weight_drift
subroutine resolve_evaluation_params(estimator, pp, mp, explicit)
class(base_optimization), intent(inout) :: estimator
type(portfolio_params), intent(in), optional :: pp
type(portfolio_params), intent(out) :: mp
logical, intent(out) :: explicit
explicit = present(pp)
if (present(pp)) then
   mp = pp
   estimator%portfolio_params%weight_drift = pp%weight_drift
else
   mp = estimator%portfolio_params
   if (allocated(mp%name)) deallocate (mp%name)
   if (allocated(mp%tag)) deallocate (mp%tag)
end if
end subroutine resolve_evaluation_params

!> a multi-period portfolio of the portfolios with the measure parameters of mp; with
!> sync, the parameters are copied to each portfolio (skfolio
!> _sync_measure_params_to_portfolios)
function build_multi_period_portfolio(portfolios, mp, sync, name, tag) result(mpp)
type(portfolio), intent(in) :: portfolios(:)
type(portfolio_params), intent(in) :: mp
logical, intent(in) :: sync
character(len=*), intent(in), optional :: name, tag
type(multi_period_portfolio) :: mpp
integer :: k
mpp = make_multi_period_portfolio(name=name, tag=tag, &
   annualization_factor=mp%annualization_factor, compounded=mp%compounded, &
   value_at_risk_beta=mp%value_at_risk_beta, cvar_beta=mp%cvar_beta, &
   evar_beta=mp%evar_beta, cdar_beta=mp%cdar_beta, edar_beta=mp%edar_beta, &
   drawdown_at_risk_beta=mp%drawdown_at_risk_beta, &
   entropic_risk_measure_theta=mp%entropic_risk_measure_theta, &
   entropic_risk_measure_beta=mp%entropic_risk_measure_beta)
if (mp%has_risk_free_rate) mpp%risk_free_rate = mp%risk_free_rate
if (mp%has_min_acceptable_return) then
   mpp%has_min_acceptable_return = .true.
   mpp%min_acceptable_return = mp%min_acceptable_return
end if
if (allocated(mp%fitness_measures)) mpp%fitness_measures = mp%fitness_measures
call mpp%append(portfolios)
if (sync) then
   do k = 1, size(mpp%portfolios)
      call mpp%portfolios(k)%copy_params_from(mpp)
   end do
end if
end function build_multi_period_portfolio

!> the portfolio rebuilt with other previous weights (same weights, data and parameters)
function with_previous_weights(p, previous_weights) result(q)
type(portfolio), intent(in) :: p
real(kind=dp), intent(in) :: previous_weights(:)
type(portfolio) :: q
q = make_portfolio(p%x, p%weights, previous_weights, p%transaction_costs, &
   p%management_fees, name=p%name, tag=p%tag, weight_drift=p%weight_drift, &
   sample_weight=p%sample_weight, assets=p%assets, observations=p%observations)
call q%copy_params_from(p)
if (allocated(p%fallback_chain)) q%fallback_chain = p%fallback_chain
end function with_previous_weights

!> skfolio _propagate_previous_weights: along a path of independently fitted portfolios,
!> each portfolio gets the ending weights of the last successful non-empty one as previous
!> weights (the first keeps its own)
subroutine propagate_previous_weights(ports)
type(portfolio), intent(inout) :: ports(:)
real(kind=dp), allocatable :: prev(:)
integer :: k
do k = 1, size(ports)
   if (ports(k)%failed .or. ports(k)%n_observations() == 0) cycle
   if (allocated(prev)) then
      if (size(prev) == size(ports(k)%previous_weights)) then
         if (any(prev /= ports(k)%previous_weights)) &
            ports(k) = with_previous_weights(ports(k), prev)
      end if
   end if
   prev = ports(k)%ending_weights
end do
end subroutine propagate_previous_weights

!> skfolio fit_and_predict: fit a copy of the estimator on the training set (asset subset
!> cols) and predict a portfolio on each test set
subroutine fit_and_predict(est, x, y, task, obs, assets, ports, stat, errmsg)
class(base_optimization), intent(inout) :: est
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
type(cv_task), intent(in) :: task
character(len=*), intent(in) :: obs(:)
character(len=*), intent(in), optional :: assets(:)
type(portfolio), allocatable, intent(out) :: ports(:)
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
real(kind=dp), allocatable :: xa(:, :)
integer :: k, st
stat = 0
if (allocated(task%cols)) then
   xa = x(:, task%cols)
else
   xa = x
end if
if (present(y)) then
   call est%fit(xa(task%train, :), y(task%train, :), stat=st)
else
   call est%fit(xa(task%train, :), stat=st)
end if
if (st /= 0 .and. est%raise_on_failure) then
   stat = st
   errmsg = est%class_name()//'.fit failed'
   if (allocated(est%error)) errmsg = errmsg//': '//est%error
   return
end if
if (allocated(est%weights_2d)) then
   stat = skf_value_error
   errmsg = 'cross_val_predict requires one Portfolio per fold. The estimator returned '// &
      'a Population.'
   return
end if
allocate (ports(size(task%tests)))
do k = 1, size(task%tests)
   associate (t => task%tests(k)%idx)
      ports(k) = est%predict(xa(t, :), observations=obs(t))
   end associate
   if (present(assets)) then
      if (allocated(task%cols)) then
         ports(k)%assets = assets(task%cols)
      else
         ports(k)%assets = assets
      end if
   end if
end do
end subroutine fit_and_predict

! ================================================================ core

!> run the tasks for each estimator and assemble the paths into a population
subroutine run_cv(ests, is_collection, x, y, obs, assets, tasks, n_paths, single_path, &
   sequential_cv, pp, entry_rebalancing, pop, stat, errmsg)
type(named_estimator), intent(in) :: ests(:)
logical, intent(in) :: is_collection
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
character(len=*), intent(in) :: obs(:)
character(len=*), intent(in), optional :: assets(:)
type(cv_task), intent(in) :: tasks(:)
integer, intent(in) :: n_paths
logical, intent(in) :: single_path, sequential_cv
type(portfolio_params), intent(in), optional :: pp
procedure(entry_rebalancing_iface), optional :: entry_rebalancing
type(population), intent(out) :: pop
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
class(base_optimization), allocatable :: base, est
type(portfolio_params) :: mp
type(portfolio), allocatable :: ports(:)
type(portfolio), allocatable :: path_ports(:, :)
integer, allocatable :: counts(:), order(:), firsts(:)
real(kind=dp), allocatable :: prev(:)
logical :: explicit, sequential
character(len=:), allocatable :: name, tag
integer :: ie, it, k, p, i, j, n_tests, tmp
stat = 0
allocate (pop%items(0))
if (size(tasks) == 0) then
   stat = skf_value_error
   errmsg = 'The cross-validation strategy produced no splits. Check the number of '// &
      'observations and cross-validation parameters.'
   return
end if
! test order of a single path: sorted by first test index (folds may come in any order)
allocate (order(size(tasks)))
order = [(i, i=1, size(tasks))]
if (single_path) then
   firsts = [(tasks(i)%tests(1)%idx(1), i=1, size(tasks))]
   do i = 2, size(order)
      j = i
      do while (j > 1)
         if (firsts(order(j - 1)) <= firsts(order(j))) exit
         tmp = order(j); order(j) = order(j - 1); order(j - 1) = tmp
         j = j - 1
      end do
   end do
end if
n_tests = 0
do it = 1, size(tasks)
   n_tests = n_tests + size(tasks(it)%tests)
end do
do ie = 1, size(ests)
   allocate (base, source=ests(ie)%estimator)
   call resolve_evaluation_params(base, pp, mp, explicit)
   sequential = sequential_cv .and. (base%needs_previous_weights() .or. &
      present(entry_rebalancing))
   allocate (counts(n_paths))
   counts = 0
   if (allocated(path_ports)) deallocate (path_ports)
   allocate (path_ports(n_tests, n_paths))
   if (sequential) then
      ! each path in order, propagating the ending weights as previous weights
      do p = 1, n_paths
         if (allocated(prev)) deallocate (prev)
         if (allocated(base%previous_weights)) prev = base%previous_weights
         k = 0
         do i = 1, size(tasks)
            it = order(i)
            if (tasks(it)%path(1) /= p) cycle
            k = k + 1
            if (allocated(est)) deallocate (est)
            allocate (est, source=base)
            if (allocated(prev)) est%previous_weights = prev
            if (k == 1 .and. present(entry_rebalancing)) call entry_rebalancing(est, .true.)
            call fit_and_predict(est, x, y, tasks(it), obs, assets, ports, stat, errmsg)
            if (stat /= 0) return
            counts(p) = counts(p) + 1
            path_ports(counts(p), p) = ports(1)
            if (.not. ports(1)%failed .and. ports(1)%n_observations() > 0) &
               prev = ports(1)%ending_weights
         end do
      end do
   else
      do i = 1, size(tasks)
         it = order(i)
         if (allocated(est)) deallocate (est)
         allocate (est, source=base)
         call fit_and_predict(est, x, y, tasks(it), obs, assets, ports, stat, errmsg)
         if (stat /= 0) return
         do k = 1, size(ports)
            p = tasks(it)%path(k)
            counts(p) = counts(p) + 1
            path_ports(counts(p), p) = ports(k)
         end do
      end do
      if (sequential_cv) then
         do p = 1, n_paths
            call propagate_previous_weights(path_ports(1:counts(p), p))
         end do
      end if
   end if
   if (allocated(name)) deallocate (name)
   if (allocated(tag)) deallocate (tag)
   if (is_collection) then
      name = ests(ie)%name
      tag = ests(ie)%name
   else
      if (allocated(mp%name)) name = mp%name
      if (allocated(mp%tag)) tag = mp%tag
   end if
   do p = 1, n_paths
      if (single_path) then
         call pop%append(build_multi_period_portfolio(path_ports(1:counts(p), p), mp, &
            explicit, name, tag))
      else
         if (.not. allocated(name)) name = 'path'
         call pop%append(build_multi_period_portfolio(path_ports(1:counts(p), p), mp, &
            explicit, name//'_'//itoa(p - 1), tag))
      end if
   end do
   deallocate (base, counts)
end do
end subroutine run_cv

!> single-path tasks from train/test splits (checking unshuffled, non-duplicated tests)
subroutine tasks_from_splits(splits, n, tasks, stat, errmsg)
type(cv_split), intent(in) :: splits(:)
integer, intent(in) :: n
type(cv_task), allocatable, intent(out) :: tasks(:)
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
logical, allocatable :: seen(:)
integer :: k, i
stat = 0
allocate (tasks(size(splits)), seen(n))
seen = .false.
do k = 1, size(splits)
   associate (t => splits(k)%test)
      if (size(t) == 0) then
         stat = skf_value_error
         errmsg = '`cross_val_predict` requires non-empty test sets'
         return
      end if
      if (size(t) > 1) then
         if (any(t(2:) - t(:size(t) - 1) <= 0)) then
            stat = skf_value_error
            errmsg = '`cross_val_predict` only works with un-shuffled folds'
            return
         end if
      end if
      do i = 1, size(t)
         if (seen(t(i))) then
            stat = skf_value_error
            errmsg = '`cross_val_predict` only works with non-duplicated test indices'
            return
         end if
         seen(t(i)) = .true.
      end do
   end associate
   tasks(k)%train = splits(k)%train
   allocate (tasks(k)%tests(1))
   tasks(k)%tests(1)%idx = splits(k)%test
   tasks(k)%path = [1]
end do
end subroutine tasks_from_splits

subroutine prepare(x, column_indices, observations, assets, xa, obs, asub)
real(kind=dp), intent(in) :: x(:, :)
integer, intent(in), optional :: column_indices(:)
character(len=*), intent(in), optional :: observations(:), assets(:)
real(kind=dp), allocatable, intent(out) :: xa(:, :)
character(len=label_len), allocatable, intent(out) :: obs(:), asub(:)
if (present(column_indices)) then
   xa = x(:, column_indices)
   if (present(assets)) asub = assets(column_indices)
else
   xa = x
   if (present(assets)) then
      allocate (asub(size(assets)))
      asub = assets
   end if
end if
obs = observation_labels(size(x, 1), observations)
end subroutine prepare

subroutine single_estimator(estimator, ests)
class(base_optimization), intent(in) :: estimator
type(named_estimator), allocatable, intent(out) :: ests(:)
allocate (ests(1))
ests(1)%name = ''
allocate (ests(1)%estimator, source=estimator)
end subroutine single_estimator

subroutine check_collection(estimators, pp, stat, errmsg)
type(named_estimator), intent(in) :: estimators(:)
type(portfolio_params), intent(in), optional :: pp
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
integer :: i, j
stat = 0
if (size(estimators) == 0) then
   stat = skf_value_error
   errmsg = 'Received an empty collection of estimators.'
   return
end if
do i = 1, size(estimators)
   if (.not. allocated(estimators(i)%estimator)) then
      stat = skf_type_error
      errmsg = 'Each element must be a `(name, estimator)` pair.'
      return
   end if
   if (.not. allocated(estimators(i)%name)) then
      stat = skf_value_error
      errmsg = 'Estimator names must be non-empty strings.'
      return
   end if
   if (len_trim(estimators(i)%name) == 0) then
      stat = skf_value_error
      errmsg = 'Estimator names must be non-empty strings.'
      return
   end if
   do j = 1, i - 1
      if (estimators(j)%name == estimators(i)%name) then
         stat = skf_value_error
         errmsg = "Estimator names must be unique, got duplicated names: ['"// &
            estimators(i)%name//"']."
         return
      end if
   end do
end do
if (present(pp)) then
   if (allocated(pp%name) .or. allocated(pp%tag)) then
      stat = skf_value_error
      errmsg = "['name', 'tag'] cannot be set in `portfolio_params` when "// &
         '`cross_val_predict` receives a collection of `(name, estimator)` pairs: the '// &
         'names determine the portfolio names and tags.'
   end if
end if
end subroutine check_collection

!> first element of a population as a multi-period portfolio
subroutine first_mpp(pop, pred)
type(population), intent(in) :: pop
type(multi_period_portfolio), intent(out) :: pred
if (pop%size() == 0) return
select type (q => pop%items(1)%p)
type is (multi_period_portfolio)
   pred = q
end select
end subroutine first_mpp

subroutine finish(st, msg, stat, errmsg)
integer, intent(in) :: st
character(len=:), allocatable, intent(inout) :: msg
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
if (present(stat)) stat = 0
if (st /= 0) then
   if (.not. allocated(msg)) msg = 'cross_val_predict failed'
   call raise_error(st, msg, stat, errmsg)
end if
end subroutine finish

! ---------------------------------------------------------------- task builders

subroutine wf_tasks(cv, n, obs, has_obs, tasks, st, msg)
type(walk_forward), intent(in) :: cv
integer, intent(in) :: n
character(len=*), intent(in) :: obs(:)
logical, intent(in) :: has_obs
type(cv_task), allocatable, intent(out) :: tasks(:)
integer, intent(out) :: st
character(len=:), allocatable, intent(out) :: msg
type(cv_split), allocatable :: splits(:)
if (has_obs) then
   call cv%split(n, splits, obs, st, msg)
else
   call cv%split(n, splits, stat=st, errmsg=msg)
end if
if (st /= 0) return
call tasks_from_splits(splits, n, tasks, st, msg)
end subroutine wf_tasks

subroutine kf_tasks(cv, n, tasks, st, msg)
type(kfold), intent(in) :: cv
integer, intent(in) :: n
type(cv_task), allocatable, intent(out) :: tasks(:)
integer, intent(out) :: st
character(len=:), allocatable, intent(out) :: msg
type(cv_split), allocatable :: splits(:)
call cv%split(n, splits, st, msg)
if (st /= 0) return
call tasks_from_splits(splits, n, tasks, st, msg)
end subroutine kf_tasks

subroutine cp_tasks(cv, n, tasks, n_paths, st, msg)
type(combinatorial_purged_cv), intent(inout) :: cv
integer, intent(in) :: n
type(cv_task), allocatable, intent(out) :: tasks(:)
integer, intent(out) :: n_paths, st
character(len=:), allocatable, intent(out) :: msg
type(combinatorial_split), allocatable :: splits(:)
integer, allocatable :: path_ids(:, :)
integer :: k
n_paths = 0
call cv%split(n, splits, st, msg)
if (st /= 0) return
path_ids = cv%get_path_ids()
n_paths = maxval(path_ids)
allocate (tasks(size(splits)))
do k = 1, size(splits)
   tasks(k)%train = splits(k)%train
   tasks(k)%tests = splits(k)%tests
   tasks(k)%path = path_ids(k, :)
end do
end subroutine cp_tasks

subroutine mr_tasks(cv, n, n_assets, obs, has_obs, tasks, n_paths, st, msg, asset_subsets, &
   window_starts)
type(multiple_randomized_cv), intent(inout) :: cv
integer, intent(in) :: n, n_assets
character(len=*), intent(in) :: obs(:)
logical, intent(in) :: has_obs
type(cv_task), allocatable, intent(out) :: tasks(:)
integer, intent(out) :: n_paths, st
character(len=:), allocatable, intent(out) :: msg
integer, intent(in), optional :: asset_subsets(:, :), window_starts(:)
type(randomized_split), allocatable :: splits(:)
integer :: k
n_paths = 0
if (has_obs) then
   call cv%split(n, n_assets, splits, obs, asset_subsets, window_starts, st, msg)
else
   call cv%split(n, n_assets, splits, asset_subsets=asset_subsets, &
      window_starts=window_starts, stat=st, errmsg=msg)
end if
if (st /= 0) return
n_paths = maxval(cv%path_ids)
allocate (tasks(size(splits)))
do k = 1, size(splits)
   tasks(k)%train = splits(k)%train
   allocate (tasks(k)%tests(1))
   tasks(k)%tests(1)%idx = splits(k)%test
   tasks(k)%cols = splits(k)%assets
   tasks(k)%path = [cv%path_ids(k)]
end do
end subroutine mr_tasks

! ---------------------------------------------------------------- single estimator

!> cross_val_predict with WalkForward: a MultiPeriodPortfolio. observations are the labels
!> of the observations (the dates 'YYYY-MM-DD' when cv uses a calendar frequency); assets
!> are the names of the columns of x.
subroutine cvp_walk_forward(estimator, x, cv, pred, y, observations, column_indices, &
   assets, portfolio_params, entry_rebalancing, stat, errmsg)
class(base_optimization), intent(in) :: estimator
real(kind=dp), intent(in) :: x(:, :)
type(walk_forward), intent(in) :: cv
type(multi_period_portfolio), intent(out) :: pred
real(kind=dp), intent(in), optional :: y(:, :)
character(len=*), intent(in), optional :: observations(:), assets(:)
integer, intent(in), optional :: column_indices(:)
type(portfolio_params), intent(in), optional :: portfolio_params
procedure(entry_rebalancing_iface), optional :: entry_rebalancing
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(named_estimator), allocatable :: ests(:)
type(cv_task), allocatable :: tasks(:)
type(population) :: pop
real(kind=dp), allocatable :: xa(:, :)
character(len=label_len), allocatable :: obs(:), asub(:)
character(len=:), allocatable :: msg
integer :: st
call prepare(x, column_indices, observations, assets, xa, obs, asub)
call single_estimator(estimator, ests)
call wf_tasks(cv, size(x, 1), obs, present(observations), tasks, st, msg)
if (st == 0) call run_cv(ests, .false., xa, y, obs, asub, tasks, 1, .true., .true., &
   portfolio_params, entry_rebalancing, pop, st, msg)
if (st == 0) call first_mpp(pop, pred)
call finish(st, msg, stat, errmsg)
end subroutine cvp_walk_forward

!> cross_val_predict with KFold (not sequential): a MultiPeriodPortfolio
subroutine cvp_kfold(estimator, x, cv, pred, y, observations, column_indices, assets, &
   portfolio_params, stat, errmsg)
class(base_optimization), intent(in) :: estimator
real(kind=dp), intent(in) :: x(:, :)
type(kfold), intent(in) :: cv
type(multi_period_portfolio), intent(out) :: pred
real(kind=dp), intent(in), optional :: y(:, :)
character(len=*), intent(in), optional :: observations(:), assets(:)
integer, intent(in), optional :: column_indices(:)
type(portfolio_params), intent(in), optional :: portfolio_params
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(named_estimator), allocatable :: ests(:)
type(cv_task), allocatable :: tasks(:)
type(population) :: pop
real(kind=dp), allocatable :: xa(:, :)
character(len=label_len), allocatable :: obs(:), asub(:)
character(len=:), allocatable :: msg
integer :: st
call prepare(x, column_indices, observations, assets, xa, obs, asub)
call single_estimator(estimator, ests)
call kf_tasks(cv, size(x, 1), tasks, st, msg)
if (st == 0) call run_cv(ests, .false., xa, y, obs, asub, tasks, 1, .true., .false., &
   portfolio_params, pop=pop, stat=st, errmsg=msg)
if (st == 0) call first_mpp(pop, pred)
call finish(st, msg, stat, errmsg)
end subroutine cvp_kfold

!> cross_val_predict with explicit train/test splits (e.g. TimeSeriesSplit; sequential
!> marks a sequential splitter, default .false.): a MultiPeriodPortfolio
subroutine cvp_splits(estimator, x, splits, pred, y, observations, column_indices, assets, &
   portfolio_params, sequential, entry_rebalancing, stat, errmsg)
class(base_optimization), intent(in) :: estimator
real(kind=dp), intent(in) :: x(:, :)
type(cv_split), intent(in) :: splits(:)
type(multi_period_portfolio), intent(out) :: pred
real(kind=dp), intent(in), optional :: y(:, :)
character(len=*), intent(in), optional :: observations(:), assets(:)
integer, intent(in), optional :: column_indices(:)
type(portfolio_params), intent(in), optional :: portfolio_params
logical, intent(in), optional :: sequential
procedure(entry_rebalancing_iface), optional :: entry_rebalancing
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(named_estimator), allocatable :: ests(:)
type(cv_task), allocatable :: tasks(:)
type(population) :: pop
real(kind=dp), allocatable :: xa(:, :)
character(len=label_len), allocatable :: obs(:), asub(:)
character(len=:), allocatable :: msg
integer :: st
logical :: seq
seq = .false.
if (present(sequential)) seq = sequential
call prepare(x, column_indices, observations, assets, xa, obs, asub)
call single_estimator(estimator, ests)
st = 0
if (present(entry_rebalancing) .and. .not. seq) then
   st = skf_value_error
   msg = '`entry_rebalancing_params` is only supported with sequential CV strategies: '// &
      '`WalkForward`, `TimeSeriesSplit` and `MultipleRandomizedCV`.'
end if
if (st == 0) call tasks_from_splits(splits, size(x, 1), tasks, st, msg)
if (st == 0) call run_cv(ests, .false., xa, y, obs, asub, tasks, 1, .true., seq, &
   portfolio_params, entry_rebalancing, pop, st, msg)
if (st == 0) call first_mpp(pop, pred)
call finish(st, msg, stat, errmsg)
end subroutine cvp_splits

!> cross_val_predict with CombinatorialPurgedCV: a Population with one MultiPeriodPortfolio
!> per test path, named '<name>_<path>' ('path_0', 'path_1', ... by default)
subroutine cvp_combinatorial(estimator, x, cv, pred, y, observations, column_indices, &
   assets, portfolio_params, stat, errmsg)
class(base_optimization), intent(in) :: estimator
real(kind=dp), intent(in) :: x(:, :)
type(combinatorial_purged_cv), intent(inout) :: cv
type(population), intent(out) :: pred
real(kind=dp), intent(in), optional :: y(:, :)
character(len=*), intent(in), optional :: observations(:), assets(:)
integer, intent(in), optional :: column_indices(:)
type(portfolio_params), intent(in), optional :: portfolio_params
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(named_estimator), allocatable :: ests(:)
type(cv_task), allocatable :: tasks(:)
real(kind=dp), allocatable :: xa(:, :)
character(len=label_len), allocatable :: obs(:), asub(:)
character(len=:), allocatable :: msg
integer :: st, n_paths
call prepare(x, column_indices, observations, assets, xa, obs, asub)
call single_estimator(estimator, ests)
call cp_tasks(cv, size(x, 1), tasks, n_paths, st, msg)
if (st == 0) call run_cv(ests, .false., xa, y, obs, asub, tasks, n_paths, .false., .false., &
   portfolio_params, pop=pred, stat=st, errmsg=msg)
call finish(st, msg, stat, errmsg)
end subroutine cvp_combinatorial

!> cross_val_predict with MultipleRandomizedCV (sequential): a Population with one
!> MultiPeriodPortfolio per subsample; asset_subsets and window_starts are passed to its
!> split
subroutine cvp_randomized(estimator, x, cv, pred, y, observations, column_indices, assets, &
   portfolio_params, entry_rebalancing, asset_subsets, window_starts, stat, errmsg)
class(base_optimization), intent(in) :: estimator
real(kind=dp), intent(in) :: x(:, :)
type(multiple_randomized_cv), intent(inout) :: cv
type(population), intent(out) :: pred
real(kind=dp), intent(in), optional :: y(:, :)
character(len=*), intent(in), optional :: observations(:), assets(:)
integer, intent(in), optional :: column_indices(:)
type(portfolio_params), intent(in), optional :: portfolio_params
procedure(entry_rebalancing_iface), optional :: entry_rebalancing
integer, intent(in), optional :: asset_subsets(:, :), window_starts(:)
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(named_estimator), allocatable :: ests(:)
type(cv_task), allocatable :: tasks(:)
real(kind=dp), allocatable :: xa(:, :)
character(len=label_len), allocatable :: obs(:), asub(:)
character(len=:), allocatable :: msg
integer :: st, n_paths
call prepare(x, column_indices, observations, assets, xa, obs, asub)
call single_estimator(estimator, ests)
call mr_tasks(cv, size(xa, 1), size(xa, 2), obs, present(observations), tasks, n_paths, &
   st, msg, asset_subsets, window_starts)
if (st == 0) call run_cv(ests, .false., xa, y, obs, asub, tasks, n_paths, .false., .true., &
   portfolio_params, entry_rebalancing, pred, st, msg)
call finish(st, msg, stat, errmsg)
end subroutine cvp_randomized

! ---------------------------------------------------------------- collections

!> cross_val_predict of a collection of named estimators with WalkForward: a Population
!> with one MultiPeriodPortfolio per estimator (name and tag = the estimator's name)
subroutine cvpc_walk_forward(estimators, x, cv, pred, y, observations, column_indices, &
   assets, portfolio_params, entry_rebalancing, stat, errmsg)
type(named_estimator), intent(in) :: estimators(:)
real(kind=dp), intent(in) :: x(:, :)
type(walk_forward), intent(in) :: cv
type(population), intent(out) :: pred
real(kind=dp), intent(in), optional :: y(:, :)
character(len=*), intent(in), optional :: observations(:), assets(:)
integer, intent(in), optional :: column_indices(:)
type(portfolio_params), intent(in), optional :: portfolio_params
procedure(entry_rebalancing_iface), optional :: entry_rebalancing
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(cv_task), allocatable :: tasks(:)
real(kind=dp), allocatable :: xa(:, :)
character(len=label_len), allocatable :: obs(:), asub(:)
character(len=:), allocatable :: msg
integer :: st
call prepare(x, column_indices, observations, assets, xa, obs, asub)
call check_collection(estimators, portfolio_params, st, msg)
if (st == 0) call wf_tasks(cv, size(x, 1), obs, present(observations), tasks, st, msg)
if (st == 0) call run_cv(estimators, .true., xa, y, obs, asub, tasks, 1, .true., .true., &
   portfolio_params, entry_rebalancing, pred, st, msg)
call finish(st, msg, stat, errmsg)
end subroutine cvpc_walk_forward

subroutine cvpc_kfold(estimators, x, cv, pred, y, observations, column_indices, assets, &
   portfolio_params, stat, errmsg)
type(named_estimator), intent(in) :: estimators(:)
real(kind=dp), intent(in) :: x(:, :)
type(kfold), intent(in) :: cv
type(population), intent(out) :: pred
real(kind=dp), intent(in), optional :: y(:, :)
character(len=*), intent(in), optional :: observations(:), assets(:)
integer, intent(in), optional :: column_indices(:)
type(portfolio_params), intent(in), optional :: portfolio_params
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(cv_task), allocatable :: tasks(:)
real(kind=dp), allocatable :: xa(:, :)
character(len=label_len), allocatable :: obs(:), asub(:)
character(len=:), allocatable :: msg
integer :: st
call prepare(x, column_indices, observations, assets, xa, obs, asub)
call check_collection(estimators, portfolio_params, st, msg)
if (st == 0) call kf_tasks(cv, size(x, 1), tasks, st, msg)
if (st == 0) call run_cv(estimators, .true., xa, y, obs, asub, tasks, 1, .true., .false., &
   portfolio_params, pop=pred, stat=st, errmsg=msg)
call finish(st, msg, stat, errmsg)
end subroutine cvpc_kfold

subroutine cvpc_splits(estimators, x, splits, pred, y, observations, column_indices, &
   assets, portfolio_params, sequential, entry_rebalancing, stat, errmsg)
type(named_estimator), intent(in) :: estimators(:)
real(kind=dp), intent(in) :: x(:, :)
type(cv_split), intent(in) :: splits(:)
type(population), intent(out) :: pred
real(kind=dp), intent(in), optional :: y(:, :)
character(len=*), intent(in), optional :: observations(:), assets(:)
integer, intent(in), optional :: column_indices(:)
type(portfolio_params), intent(in), optional :: portfolio_params
logical, intent(in), optional :: sequential
procedure(entry_rebalancing_iface), optional :: entry_rebalancing
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(cv_task), allocatable :: tasks(:)
real(kind=dp), allocatable :: xa(:, :)
character(len=label_len), allocatable :: obs(:), asub(:)
character(len=:), allocatable :: msg
integer :: st
logical :: seq
seq = .false.
if (present(sequential)) seq = sequential
call prepare(x, column_indices, observations, assets, xa, obs, asub)
call check_collection(estimators, portfolio_params, st, msg)
if (st == 0 .and. present(entry_rebalancing) .and. .not. seq) then
   st = skf_value_error
   msg = '`entry_rebalancing_params` is only supported with sequential CV strategies: '// &
      '`WalkForward`, `TimeSeriesSplit` and `MultipleRandomizedCV`.'
end if
if (st == 0) call tasks_from_splits(splits, size(x, 1), tasks, st, msg)
if (st == 0) call run_cv(estimators, .true., xa, y, obs, asub, tasks, 1, .true., seq, &
   portfolio_params, entry_rebalancing, pred, st, msg)
call finish(st, msg, stat, errmsg)
end subroutine cvpc_splits

subroutine cvpc_combinatorial(estimators, x, cv, pred, y, observations, column_indices, &
   assets, portfolio_params, stat, errmsg)
type(named_estimator), intent(in) :: estimators(:)
real(kind=dp), intent(in) :: x(:, :)
type(combinatorial_purged_cv), intent(inout) :: cv
type(population), intent(out) :: pred
real(kind=dp), intent(in), optional :: y(:, :)
character(len=*), intent(in), optional :: observations(:), assets(:)
integer, intent(in), optional :: column_indices(:)
type(portfolio_params), intent(in), optional :: portfolio_params
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(cv_task), allocatable :: tasks(:)
real(kind=dp), allocatable :: xa(:, :)
character(len=label_len), allocatable :: obs(:), asub(:)
character(len=:), allocatable :: msg
integer :: st, n_paths
call prepare(x, column_indices, observations, assets, xa, obs, asub)
call check_collection(estimators, portfolio_params, st, msg)
if (st == 0) call cp_tasks(cv, size(x, 1), tasks, n_paths, st, msg)
if (st == 0) call run_cv(estimators, .true., xa, y, obs, asub, tasks, n_paths, .false., &
   .false., portfolio_params, pop=pred, stat=st, errmsg=msg)
call finish(st, msg, stat, errmsg)
end subroutine cvpc_combinatorial

subroutine cvpc_randomized(estimators, x, cv, pred, y, observations, column_indices, assets, &
   portfolio_params, entry_rebalancing, asset_subsets, window_starts, stat, errmsg)
type(named_estimator), intent(in) :: estimators(:)
real(kind=dp), intent(in) :: x(:, :)
type(multiple_randomized_cv), intent(inout) :: cv
type(population), intent(out) :: pred
real(kind=dp), intent(in), optional :: y(:, :)
character(len=*), intent(in), optional :: observations(:), assets(:)
integer, intent(in), optional :: column_indices(:)
type(portfolio_params), intent(in), optional :: portfolio_params
procedure(entry_rebalancing_iface), optional :: entry_rebalancing
integer, intent(in), optional :: asset_subsets(:, :), window_starts(:)
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(cv_task), allocatable :: tasks(:)
real(kind=dp), allocatable :: xa(:, :)
character(len=label_len), allocatable :: obs(:), asub(:)
character(len=:), allocatable :: msg
integer :: st, n_paths
call prepare(x, column_indices, observations, assets, xa, obs, asub)
call check_collection(estimators, portfolio_params, st, msg)
if (st == 0) call mr_tasks(cv, size(xa, 1), size(xa, 2), obs, present(observations), tasks, &
   n_paths, st, msg, asset_subsets, window_starts)
if (st == 0) call run_cv(estimators, .true., xa, y, obs, asub, tasks, n_paths, .false., &
   .true., portfolio_params, entry_rebalancing, pred, st, msg)
call finish(st, msg, stat, errmsg)
end subroutine cvpc_randomized

end module skf_validation

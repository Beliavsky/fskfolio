!> Tests of skf_walk_forward, skf_combinatorial and skf_randomized_cv against skfolio
!> (tools/ref_splitters.py). Reference indices are 0-based.
program test_splitters
use skf_kinds, only: dp
use skf_io, only: frame, label_len
use skf_datasets, only: load_sp500_dataset
use skf_preprocessing, only: prices_to_returns
use skf_walk_forward
use skf_combinatorial
use skf_randomized_cv
use skf_test_utils, only: load_reference, ref, check, check_true, finish_tests
implicit none
type(frame) :: prices, ret
character(len=label_len), allocatable :: idx2(:), idx4(:)
type(walk_forward) :: wf
type(combinatorial_purged_cv) :: cp
type(multiple_randomized_cv) :: mr
type(cv_split), allocatable :: sp(:)
type(combinatorial_split), allocatable :: csp(:)
type(randomized_split), allocatable :: rsp(:)
integer, allocatable :: v(:)
integer :: stat, n, a, b
character(len=:), allocatable :: msg
call load_reference('test/reference_splitters.txt')
call load_sp500_dataset(prices)
call prices_to_returns(prices, ret)
idx2 = pack(ret%index, ret%index >= '2021' .and. ret%index < '2023')
idx4 = pack(ret%index, ret%index >= '2019' .and. ret%index < '2023')
call check('cal_n_obs', [real(size(idx2), dp)])
call check('cal_long_n_obs', [real(size(idx4), dp)])

! walk forward by observation count
call obs('wf1', walk_forward(test_size=1, train_size=2))
call obs('wf2', walk_forward(test_size=1, train_size=2, purged_size=1))
call obs('wf3', walk_forward(test_size=4, train_size=5))
call obs('wf4', walk_forward(test_size=4, train_size=5, reduce_test=.true.))
call obs('wf5', walk_forward(test_size=4, train_size=5, expand_train=.true., &
   reduce_test=.true.))
call obs('wf6', walk_forward(test_size=3, train_size=7, purged_size=2, expand_train=.true.))
call obs('wf7', walk_forward(test_size=30, train_size=3, reduce_test=.true.))

! walk forward by calendar
call cal('c_wom', idx2, walk_forward(test_size=3, train_size=12, freq='WOM-3FRI'))
call cal('c_ms', idx2, walk_forward(test_size=1, train_size=6, freq='MS'))
call cal('c_qs_off', idx2, walk_forward(test_size=1, train_is_offset=.true., &
   train_offset=months_offset(2), freq='QS'))
call cal('c_wom_week', idx2, walk_forward(test_size=1, train_is_offset=.true., &
   train_offset=weeks_offset(6), freq='WOM-3FRI'))
call cal('c_6me', idx2, walk_forward(test_size=1, train_size=2, freq='6ME'))
call cal('c_ms_shift', idx2, walk_forward(test_size=2, train_size=6, freq='MS', &
   has_freq_offset=.true., freq_offset=days_offset(1)))
call cal('c_w_prev', idx2, walk_forward(test_size=4, train_size=8, freq='W', previous=.true.))
call cal('c_wwed', idx2, walk_forward(test_size=2, train_is_offset=.true., &
   train_offset=days_offset(30), freq='W-WED', purged_size=2))
call cal('c_bme_red', idx2, walk_forward(test_size=5, train_size=3, freq='BME', &
   reduce_test=.true.))
call cal('c_lwom', idx2, walk_forward(test_size=1, train_size=4, freq='LWOM-FRI', &
   expand_train=.true.))
call cal('c_qe_nov', idx4, walk_forward(test_size=1, train_size=3, freq='QE-NOV', &
   reduce_test=.true.))
call cal('c_10d', idx2, walk_forward(test_size=2, train_size=5, freq='10D', purged_size=1))
call cal('c_3b', idx2, walk_forward(test_size=4, train_size=20, freq='3B'))
call cal('c_ys', idx4, walk_forward(test_size=1, train_size=1, freq='YS', reduce_test=.true.))
call cal('c_bms_prev_off', idx2, walk_forward(test_size=1, train_size=3, freq='BMS', &
   previous=.true., has_freq_offset=.true., freq_offset=days_offset(-3)))
call cal('c_ms_mshift', idx2, walk_forward(test_size=1, train_size=2, freq='MS', &
   previous=.true., has_freq_offset=.true., freq_offset=months_offset(1)))
call cal('c_me_off5', idx2, walk_forward(test_size=2, train_is_offset=.true., &
   train_offset=years_offset(1), freq='ME', has_freq_offset=.true., &
   freq_offset=days_offset(5), reduce_test=.true.))

! walk forward errors
wf = walk_forward(test_size=1, train_size=8, purged_size=2)
call wf%split(10, sp, stat=stat, errmsg=msg)
call check_true('err_wf_total', stat /= 0 .and. msg == 'The sum of `train_size=8` and '// &
   '`purged_size=2` (total=10) must be less than the number of observations=10.')
wf = walk_forward(test_size=0, train_size=2)
call wf%split(10, sp, stat=stat, errmsg=msg)
call check_true('err_wf_test0', stat /= 0 .and. msg == &
   'test_size must be a positive integer (>= 1), got 0')
wf = walk_forward(test_size=1, train_size=2, purged_size=-1)
call wf%split(10, sp, stat=stat, errmsg=msg)
call check_true('err_wf_purged', stat /= 0 .and. msg == &
   'purged_size must be a non-negative integer (>= 0), got -1')
wf = walk_forward(test_size=1, train_is_offset=.true., train_offset=months_offset(2))
call wf%split(10, sp, stat=stat, errmsg=msg)
call check_true('err_wf_off_nofreq', stat /= 0 .and. msg == &
   'train_size must be an integer when freq is None, got <DateOffset: months=2>')
wf = walk_forward(test_size=1, train_size=1, freq='MS', purged_size=30)
call wf%split(size(idx2), sp, idx2, stat=stat, errmsg=msg)
call check_true('err_wf_empty_train', stat /= 0 .and. msg == 'The training window for '// &
   'the test starting 2021-03-01 00:00:00 contains no observations (train_size=1, '// &
   "freq='MS', expand_train=False, purged_size=30). Increase train_size, reduce "// &
   'purged_size, or use freq=None if window sizes should count observations.')

! combinatorial purged CV
call comb('cp1', combinatorial_purged_cv(n_folds=3, n_test_folds=2))
call comb('cp2', combinatorial_purged_cv(n_folds=5, n_test_folds=2, purged_size=1, &
   embargo_size=2))
call comb('cp3', combinatorial_purged_cv(n_folds=6, n_test_folds=3, purged_size=2))
call comb('cp4', combinatorial_purged_cv(n_folds=4, n_test_folds=3, embargo_size=3))
cp = combinatorial_purged_cv(n_folds=2, n_test_folds=1)
call cp%validate(stat, msg)
call check_true('err_cp_folds', stat /= 0 .and. msg == &
   '`n_folds` must be at least 3`, got `n_folds=2`.')
cp = combinatorial_purged_cv(n_folds=30, n_test_folds=10)
call cp%validate(stat, msg)
call check_true('err_cp_many', stat /= 0 .and. index(msg, 'produces 30,045,015 splits, '// &
   'which exceeds the maximum allowed (100,000).') > 0)
cp = combinatorial_purged_cv(n_folds=10, n_test_folds=2, purged_size=2)
call cp%split(30, csp, stat, msg)
call check_true('err_cp_purge', stat /= 0 .and. msg == 'The sum of `purged_size` and '// &
   '`embargo_size` must be smaller than the size of a train fold which is 3')
v = [integer ::]
call ofn(100, 50, 5)
call ofn(1000, 600, 20)
call ofn(252, 200, 3)
call ofn(500, 100, 100)
call ofn(2000, 1500, 10)
call optimal_folds_number(800, 300, 15, a, b, weight_train_size=2.0_dp, &
   weight_n_test_paths=0.5_dp)
v = [v, a, b]
call check('ofn', real(v, dp))

! multiple randomized CV
call rand_cv('mr1', 40, 7, multiple_randomized_cv(walk_forward(test_size=3, train_size=10), &
   n_subsamples=5, asset_subset_size=3, has_random_state=.true., random_state=0))
call rand_cv('mr2', 40, 7, multiple_randomized_cv(walk_forward(test_size=2, train_size=5, &
   purged_size=1), n_subsamples=4, asset_subset_size=4, window_size=15, &
   has_random_state=.true., random_state=42))
call rand_cv('mr3', 30, 40, multiple_randomized_cv(walk_forward(test_size=5, &
   train_size=10), n_subsamples=3, asset_subset_size=20, window_size=20, &
   has_random_state=.true., random_state=7))
call rand_cv('mr4', size(idx2), 20, multiple_randomized_cv(walk_forward(test_size=3, &
   train_size=12, freq='WOM-3FRI'), n_subsamples=2, asset_subset_size=3, &
   has_random_state=.true., random_state=0), idx2)
call rand_cv('mr5', 12, 30, multiple_randomized_cv(walk_forward(test_size=1, &
   train_size=2), n_subsamples=30, asset_subset_size=29, has_random_state=.true., &
   random_state=3))
! explicit draws
mr = multiple_randomized_cv(walk_forward(test_size=2, train_size=3), n_subsamples=2, &
   asset_subset_size=2, window_size=6)
call mr%split(20, 4, rsp, asset_subsets=reshape([1, 3, 2, 4], [2, 2]), &
   window_starts=[5, 11])
call check_true('mr_explicit', size(rsp) == 2 .and. all(rsp(1)%train == [5, 6, 7]) .and. &
   all(rsp(1)%test == [8, 9]) .and. all(rsp(2)%train == [11, 12, 13]) .and. &
   all(rsp(2)%assets == [2, 4]))
call check_true('mr_path_ids', all(mr%get_path_ids() == [1, 2]))
call finish_tests('test_splitters')

contains

subroutine add(a1)
integer, intent(in) :: a1(:)
v = [v, size(a1), a1 - 1]
end subroutine add

subroutine obs(name, w)
character(len=*), intent(in) :: name
type(walk_forward), intent(in) :: w
integer :: i
call w%split(23, sp)
v = [size(sp)]
do i = 1, size(sp)
   call add(sp(i)%train)
   call add(sp(i)%test)
end do
call check(name, real(v, dp))
call check(name//'_n', [real(w%get_n_splits(23), dp)])
end subroutine obs

subroutine cal(name, idx, w)
character(len=*), intent(in) :: name
character(len=*), intent(in) :: idx(:)
type(walk_forward), intent(in) :: w
integer :: i, st
character(len=:), allocatable :: m
call w%split(size(idx), sp, idx, st, m)
if (st /= 0) write (*, '(a)') name//': '//m
v = [size(sp)]
do i = 1, size(sp)
   call add(sp(i)%train)
   call add(sp(i)%test)
end do
call check(name, real(v, dp))
call check(name//'_n', [real(w%get_n_splits(size(idx), idx), dp)])
end subroutine cal

subroutine comb(name, c0)
character(len=*), intent(in) :: name
type(combinatorial_purged_cv), intent(in) :: c0
type(combinatorial_purged_cv) :: c
integer :: i, j
c = c0
call c%split(47, csp)
v = [size(csp)]
do i = 1, size(csp)
   call add(csp(i)%train)
   do j = 1, size(csp(i)%tests)
      call add(csp(i)%tests(j)%idx)
   end do
end do
call check(name, real(v, dp))
call check(name//'_itt', real([transpose(c%index_train_test)], dp))
call check(name//'_tsi', real([transpose(c%test_set_index())], dp) - 1)
call check(name//'_bin', real([transpose(c%binary_train_test_sets())], dp))
call check(name//'_paths', real([transpose(c%recombined_paths())], dp) - 1)
call check(name//'_pid', real([transpose(c%get_path_ids())], dp) - 1)
call check(name//'_summary', real(c%summary(47), dp))
end subroutine comb

subroutine ofn(n1, t1, p1)
integer, intent(in) :: n1, t1, p1
integer :: x, y
call optimal_folds_number(n1, t1, p1, x, y)
v = [v, x, y]
end subroutine ofn

subroutine rand_cv(name, nobs, nassets, c0, idx)
character(len=*), intent(in) :: name
integer, intent(in) :: nobs, nassets
type(multiple_randomized_cv), intent(in) :: c0
character(len=*), intent(in), optional :: idx(:)
type(multiple_randomized_cv) :: c
integer :: i, nb, st
character(len=:), allocatable :: m
c = c0
nb = c%get_n_splits(nobs, idx)
call c%split(nobs, nassets, rsp, idx, stat=st, errmsg=m)
if (st /= 0) write (*, '(a)') name//': '//m
v = [size(rsp)]
do i = 1, size(rsp)
   call add(rsp(i)%train)
   call add(rsp(i)%test)
   call add(rsp(i)%assets)
end do
call check(name, real(v, dp))
call check(name//'_n', [real(nb, dp)])
call check(name//'_pid', real(c%get_path_ids(), dp) - 1)
end subroutine rand_cv

end program test_splitters

!> Tests of skf_pre_selection against skfolio.pre_selection.
program test_pre_selection
use skf_kinds, only: dp, nan
use skf_io, only: frame
use skf_datasets, only: load_sp500_dataset
use skf_preprocessing, only: prices_to_returns
use skf_measures, only: risk_cvar
use skf_pre_selection
use skf_test_utils, only: load_reference, check, finish_tests
implicit none
type(frame) :: prices, ret
real(kind=dp), allocatable :: x(:, :), xz(:, :), xn(:, :)
type(drop_correlated) :: dc
type(drop_zero_variance) :: dzv
type(select_complete) :: sc
type(select_k_extremes) :: ske
type(select_non_dominated) :: snd
type(select_non_expiring) :: sne
integer :: i0, n
call load_reference('test/reference_pre_selection.txt')
call load_sp500_dataset(prices)
i0 = findloc(prices%index >= '2019-01-01', .true., dim=1)
prices%index = prices%index(i0:)
prices%values = prices%values(i0:, :)
call prices_to_returns(prices, ret)
x = ret%values
n = size(x, 1)
dc = drop_correlated(threshold=0.5_dp)
call dc%fit(x)
call check('dc_09', b2r(dc%to_keep))
dc = drop_correlated(threshold=0.4_dp, absolute=.true.)
call dc%fit(x)
call check('dc_abs', b2r(dc%to_keep))
xz = x
xz(:, 4) = 0.001_dp
call dzv%fit(xz)
call check('dzv', b2r(dzv%to_keep))
xn = x
xn(1, 3) = nan()
xn(11, 6) = nan()
xn(n, 8) = nan()
call sc%fit(xn)
call check('sc', b2r(sc%to_keep))
sc = select_complete(drop_assets_with_internal_nan=.true.)
call sc%fit(xn)
call check('sc_internal', b2r(sc%to_keep))
ske = select_k_extremes(k=5)
call ske%fit(x)
call check('ske', b2r(ske%to_keep))
ske = select_k_extremes(k=7, measure=risk_cvar, highest=.false.)
call ske%fit(x)
call check('ske_low_cvar', b2r(ske%to_keep))
call snd%fit(x)
call check('snd', b2r(snd%to_keep))
snd = select_non_dominated(min_n_assets=10, threshold=0.0_dp)
call snd%fit(x)
call check('snd_min', b2r(snd%to_keep))
sne%expiration_assets = [character(len=32) :: 'AAPL', 'AMD', 'BAC']
sne%expiration_dates = [character(len=32) :: '2023-01-10', '2023-03-10', '2022-12-01']
sne%expiration_lookahead_days = 30
sne%assets = ret%columns
sne%end_date = ret%index(n)
call sne%fit(x)
call check('sne', b2r(sne%to_keep))
call finish_tests('test_pre_selection')
contains
function b2r(b) result(r)
logical, intent(in) :: b(:)
real(kind=dp) :: r(size(b))
r = merge(1.0_dp, 0.0_dp, b)
end function b2r
end program test_pre_selection

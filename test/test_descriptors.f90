!> Tests of the descriptors (skf_descriptor_base, skf_descriptors_fundamental,
!> skf_descriptors_market, skf_descriptors_risk) against skfolio (reference values from
!> tools/ref_descriptors.py).
program test_descriptors
use skf_kinds, only: dp, set_warnings
use skf_io, only: label_len
use skf_asset_panel, only: asset_panel, field_2d, make_asset_panel
use skf_descriptors
use skf_factor_tools, only: array_buffer, update_buffer, expand_factor_names, &
   resolve_factor_subset
use skf_test_utils, only: load_reference, ref, ref_matrix, check, check_true, finish_tests
use skf_test_panel, only: reference_panel
implicit none
type(asset_panel) :: x, sp, xa, xb
type(named_descriptor), allocatable :: ds(:)
character(len=label_len), allocatable :: obs(:), assets(:), names(:)
real(kind=dp), allocatable :: y(:, :), a(:, :), b(:, :), ret(:, :)
integer, allocatable :: idx(:)
type(ew_macro_sensitivity) :: macro
type(array_buffer) :: buf
real(kind=dp) :: lagbuf(2, 2)
integer :: k, n, split, i

call load_reference('test/reference_descriptors.txt')
call set_warnings(.false.)
x = reference_panel()
n = x%n_observations()

ds = [named_descriptor('passthrough', passthrough(field='sales_ttm')), &
   named_descriptor('dividend_to_price', dividend_to_price()), &
   named_descriptor('forward_dividend_to_price', forward_dividend_to_price()), &
   named_descriptor('shareholder_yield', shareholder_yield()), &
   named_descriptor('accruals_cash_flow', accruals_cash_flow()), &
   named_descriptor('analyst_dispersion_to_price', analyst_dispersion_to_price()), &
   named_descriptor('earnings_to_price', earnings_to_price()), &
   named_descriptor('ebitda_to_enterprise_value', ebitda_to_enterprise_value()), &
   named_descriptor('forward_earnings_to_price', forward_earnings_to_price()), &
   named_descriptor('book_leverage', book_leverage()), &
   named_descriptor('debt_to_assets', debt_to_assets()), &
   named_descriptor('market_leverage', market_leverage()), &
   named_descriptor('asset_turnover', asset_turnover()), &
   named_descriptor('cash_flow_to_assets', cash_flow_to_assets()), &
   named_descriptor('gross_margin', gross_margin()), &
   named_descriptor('gross_profitability', gross_profitability()), &
   named_descriptor('return_on_assets', return_on_assets()), &
   named_descriptor('return_on_equity', return_on_equity()), &
   named_descriptor('sales_to_enterprise_value', sales_to_enterprise_value()), &
   named_descriptor('book_to_price', book_to_price()), &
   named_descriptor('cash_flow_to_price', cash_flow_to_price()), &
   named_descriptor('sales_to_price', sales_to_price()), &
   named_descriptor('log_market_cap', log_market_cap()), &
   named_descriptor('short_interest', short_interest()), &
   named_descriptor('assets_growth_rate', assets_growth_rate(lag=20)), &
   named_descriptor('sales_growth_rate', sales_growth_rate(lag=20)), &
   named_descriptor('issuance_growth_rate', issuance_growth_rate(lag=20)), &
   named_descriptor('earnings_change_to_price', earnings_change_to_price(lag=20)), &
   named_descriptor('capex_change_in_intensity', capex_to_assets_change_in_intensity(lag=20)), &
   named_descriptor('ew_momentum', ew_momentum(half_life=10.0_dp, skip=5)), &
   named_descriptor('ew_momentum_exp', ew_momentum(half_life=8.0_dp, skip=0, min_periods=3, &
   exponentiate=.true.)), &
   named_descriptor('rolling_momentum', rolling_momentum(window=20, skip=5, &
   exponentiate=.true.)), &
   named_descriptor('reversal', reversal(window=10)), &
   named_descriptor('max_return', max_return(window=10)), &
   named_descriptor('ew_share_turnover', ew_share_turnover(half_life=10.0_dp)), &
   named_descriptor('ew_amihud', ew_amihud_illiquidity(half_life=10.0_dp, min_periods=5)), &
   named_descriptor('days_to_cover', days_to_cover(half_life=10.0_dp)), &
   named_descriptor('ew_volatility', ew_volatility(half_life=10.0_dp)), &
   named_descriptor('ew_downside_volatility', ew_downside_volatility(half_life=10.0_dp, &
   min_acceptable_return=0.001_dp)), &
   named_descriptor('ew_residual_volatility', ew_residual_volatility(half_life=10.0_dp, &
   beta_half_life=15.0_dp)), &
   named_descriptor('ew_residual_downside_volatility', ew_residual_downside_volatility( &
   half_life=10.0_dp, beta_half_life=15.0_dp, min_acceptable_return=-0.001_dp)), &
   named_descriptor('ew_market_beta', ew_market_beta(half_life=20.0_dp)), &
   named_descriptor('ew_market_beta_agg', ew_market_beta(half_life=10.0_dp, &
   aggregation_period=3, min_periods=4)), &
   named_descriptor('ew_market_beta_shrink', ew_market_beta(half_life=20.0_dp, &
   shrinkage_group='industry', min_group_size=2, shrinkage_bounds=[0.1_dp, 0.9_dp])), &
   named_descriptor('ew_downside_beta', ew_downside_beta(half_life=20.0_dp, &
   min_acceptable_return=0.0005_dp))]

do k = 1, size(ds)
   y = ds(k)%descriptor%fit_transform(x)
   call check(ds(k)%name, flat(y))
end do

! fitted attributes
select type (d => ds(30)%descriptor)
type is (ew_momentum)
   a = ref_matrix('ew_momentum', 10)
   call check('momentum_attr', d%momentum, expected=a(n, :))
end select

! macro sensitivity with reference returns
macro = ew_macro_sensitivity(half_life=20.0_dp)
call check('ew_macro', flat(macro%fit_transform_reference(x, ref('reference_returns'))))
macro = ew_macro_sensitivity(half_life=10.0_dp, aggregation_period=2, min_periods=5)
call check('ew_macro_agg', flat(macro%fit_transform_reference(x, ref('reference_returns'))))

! online mode: two batches
split = 70
xa = x%isel(observations=[(i, i=1, split)])
xb = x%isel(observations=[(i, i=split + 1, n)])
do k = 1, size(ds)
   select case (ds(k)%name)
   case ('assets_growth_rate', 'ew_momentum', 'rolling_momentum', 'reversal', 'max_return', &
      'ew_amihud', 'days_to_cover', 'ew_residual_volatility', 'ew_market_beta_agg', &
      'ew_market_beta_shrink', 'ew_downside_beta', 'capex_change_in_intensity')
      call ds(k)%descriptor%reset()
      a = ds(k)%descriptor%partial_fit_transform(xa)
      b = ds(k)%descriptor%partial_fit_transform(xb)
      y = ref_matrix('online_'//ds(k)%name, size(a, 2))
      y(1:split, :) = a
      y(split + 1:, :) = b
      call check('online_'//ds(k)%name, flat(y), atol=1.0e-12_dp)
   end select
end do

! S&P 500 returns
ret = ref_matrix('sp_returns', 8)
allocate (obs(size(ret, 1)), assets(8))
do i = 1, size(obs)
   write (obs(i), '(a,i4.4)') 'd', i
end do
do i = 1, 8
   write (assets(i), '(a,i1)') 'S', i
end do
sp = make_asset_panel([field_2d('returns', ret)], obs, assets)
block
   type(ew_momentum) :: m
   type(reversal) :: rv
   type(max_return) :: mr
   type(ew_volatility) :: v
   m = ew_momentum(half_life=40.0_dp, skip=10)
   call check('sp_ew_momentum', flat(m%fit_transform(sp)))
   rv = reversal(window=21)
   call check('sp_reversal', flat(rv%fit_transform(sp)))
   mr = max_return(window=21)
   call check('sp_max_return', flat(mr%fit_transform(sp)))
   v = ew_volatility(half_life=20.0_dp)
   call check('sp_ew_volatility', flat(v%fit_transform(sp)))
end block

! utilities
call buf%append(reshape([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp], [2, 2]))
call buf%append(reshape([5.0_dp, 6.0_dp], [1, 2]))
call buf%truncate_to_last(2)
y = buf%values()
call check_true('array_buffer', size(y, 1) == 2 .and. y(1, 1) == 2.0_dp .and. y(2, 2) == 6.0_dp)
lagbuf = 0.0_dp
call update_buffer(lagbuf, reshape([7.0_dp, 8.0_dp], [1, 2]), 2)
call check_true('update_buffer', lagbuf(2, 1) == 7.0_dp .and. lagbuf(1, 1) == 0.0_dp)
idx = expand_factor_names([character(len=8) :: 'style', 'mkt', 'val'], &
   [character(len=8) :: 'mkt', 'mom', 'val'], [character(len=8) :: 'market', 'style', 'style'])
call check_true('expand_factor_names', all(idx == [2, 3, 1]))
call resolve_factor_subset([character(len=8) :: 'mkt', 'mom', 'val'], idx, names, &
   factor_families=[character(len=8) :: 'market', 'style', 'style'], &
   family_names_to_keep=[character(len=8) :: 'style'])
call check_true('resolve_factor_subset', all(idx == [2, 3]) .and. names(1) == 'mom')

call finish_tests('test_descriptors')

contains

!> matrix in numpy (row-major) order
function flat(m) result(v)
real(kind=dp), intent(in) :: m(:, :)
real(kind=dp), allocatable :: v(:)
v = reshape(transpose(m), [size(m)])
end function flat

end program test_descriptors

!> Translation of the fundamental (point-in-time and growth) descriptors of skfolio/descriptor:
!> _dividend_yield (DividendToPrice, ForwardDividendToPrice, ShareholderYield),
!> _earnings_quality (AccrualsCashFlow, AnalystDispersionToPrice), _earnings_yield
!> (EarningsToPrice, EbitdaToEnterpriseValue, ForwardEarningsToPrice), _leverage
!> (BookLeverage, DebtToAssets, MarketLeverage), _profitability (AssetTurnover,
!> CashFlowToAssets, GrossMargin, GrossProfitability, ReturnOnAssets, ReturnOnEquity,
!> SalesToEnterpriseValue), _value (BookToPrice, CashFlowToPrice, SalesToPrice), _size
!> (LogMarketCap), _short_interest/_short_interest.py (ShortInterest) and _growth (GrowthRate,
!> ChangeToScale, ChangeInIntensity and their field-specific versions AssetsGrowthRate,
!> SalesGrowthRate, IssuanceGrowthRate, EarningsChangeToPrice, CapexToAssetsChangeInIntensity).
!>
!> The ratio descriptors are stateless: fit_transform and partial_fit_transform compute
!> the ratio of the current observation. The growth descriptors are online: they keep the
!> last lag observations so that partial_fit_transform continues across batches.
!>
!> Differences from skfolio: the field-specific growth descriptors are functions returning a
!> configured growth_rate, change_to_scale or change_in_intensity (skfolio subclasses).
module skf_descriptors_fundamental
use skf_kinds, only: dp, nan, is_nan, raise_error, skf_value_error
use skf_stats, only: safe_divide
use skf_asset_panel, only: asset_panel
use skf_descriptor_base, only: base_descriptor, validate_asset_panel, name_len, &
   check_positive_integer
use skf_factor_tools, only: update_buffer
implicit none
private
public :: dividend_to_price, forward_dividend_to_price, shareholder_yield, accruals_cash_flow, &
   analyst_dispersion_to_price, earnings_to_price, ebitda_to_enterprise_value, &
   forward_earnings_to_price, book_leverage, debt_to_assets, market_leverage, asset_turnover, &
   cash_flow_to_assets, gross_margin, gross_profitability, return_on_assets, &
   return_on_equity, sales_to_enterprise_value, book_to_price, cash_flow_to_price, &
   sales_to_price, log_market_cap, short_interest, growth_rate, change_to_scale, &
   change_in_intensity, assets_growth_rate, sales_growth_rate, issuance_growth_rate, &
   earnings_change_to_price, capex_to_assets_change_in_intensity

!> dividends_ttm / market_cap (skfolio DividendToPrice, stateless)
type, extends(base_descriptor) :: dividend_to_price
contains
   procedure :: partial_fit_transform => dividend_to_price_transform
end type dividend_to_price

!> dps_ntm / adj_close (skfolio ForwardDividendToPrice, stateless)
type, extends(base_descriptor) :: forward_dividend_to_price
contains
   procedure :: partial_fit_transform => forward_dividend_to_price_transform
end type forward_dividend_to_price

!> (dividends_ttm + net_buybacks_ttm) / market_cap (skfolio ShareholderYield, stateless)
type, extends(base_descriptor) :: shareholder_yield
contains
   procedure :: partial_fit_transform => shareholder_yield_transform
end type shareholder_yield

!> (net_income_ttm - operating_cash_flow_ttm) / total_assets,
!> NaN unless total_assets > 0 (skfolio AccrualsCashFlow, stateless)
type, extends(base_descriptor) :: accruals_cash_flow
contains
   procedure :: partial_fit_transform => accruals_cash_flow_transform
end type accruals_cash_flow

!> eps_ntm_std / adj_close (skfolio AnalystDispersionToPrice, stateless)
type, extends(base_descriptor) :: analyst_dispersion_to_price
contains
   procedure :: partial_fit_transform => analyst_dispersion_to_price_transform
end type analyst_dispersion_to_price

!> net_income_ttm / market_cap (skfolio EarningsToPrice, stateless)
type, extends(base_descriptor) :: earnings_to_price
contains
   procedure :: partial_fit_transform => earnings_to_price_transform
end type earnings_to_price

!> ebitda_ttm / enterprise_value, NaN unless enterprise_value > 0 (skfolio
!> EbitdaToEnterpriseValue, stateless)
type, extends(base_descriptor) :: ebitda_to_enterprise_value
contains
   procedure :: partial_fit_transform => ebitda_to_enterprise_value_transform
end type ebitda_to_enterprise_value

!> eps_ntm / adj_close (skfolio ForwardEarningsToPrice, stateless)
type, extends(base_descriptor) :: forward_earnings_to_price
contains
   procedure :: partial_fit_transform => forward_earnings_to_price_transform
end type forward_earnings_to_price

!> total_debt / (total_debt + book_equity), NaN unless the denominator
!> is positive (skfolio BookLeverage, stateless)
type, extends(base_descriptor) :: book_leverage
contains
   procedure :: partial_fit_transform => book_leverage_transform
end type book_leverage

!> total_debt / total_assets, NaN unless total_assets > 0 (skfolio DebtToAssets, stateless)
type, extends(base_descriptor) :: debt_to_assets
contains
   procedure :: partial_fit_transform => debt_to_assets_transform
end type debt_to_assets

!> total_debt / (total_debt + market_cap), NaN unless market_cap and
!> the denominator are positive (skfolio MarketLeverage, stateless)
type, extends(base_descriptor) :: market_leverage
contains
   procedure :: partial_fit_transform => market_leverage_transform
end type market_leverage

!> sales_ttm / total_assets, NaN unless total_assets > 0 (skfolio AssetTurnover, stateless)
type, extends(base_descriptor) :: asset_turnover
contains
   procedure :: partial_fit_transform => asset_turnover_transform
end type asset_turnover

!> operating_cash_flow_ttm / total_assets, NaN unless
!> total_assets > 0 (skfolio CashFlowToAssets, stateless)
type, extends(base_descriptor) :: cash_flow_to_assets
contains
   procedure :: partial_fit_transform => cash_flow_to_assets_transform
end type cash_flow_to_assets

!> (sales_ttm - cost_of_revenue_ttm) / sales_ttm, NaN unless sales_ttm > 0 (skfolio
!> GrossMargin, stateless)
type, extends(base_descriptor) :: gross_margin
contains
   procedure :: partial_fit_transform => gross_margin_transform
end type gross_margin

!> (sales_ttm - cost_of_revenue_ttm) / total_assets, NaN unless
!> total_assets > 0 (skfolio GrossProfitability, stateless)
type, extends(base_descriptor) :: gross_profitability
contains
   procedure :: partial_fit_transform => gross_profitability_transform
end type gross_profitability

!> net_income_ttm / total_assets, NaN unless total_assets > 0 (skfolio ReturnOnAssets, stateless)
type, extends(base_descriptor) :: return_on_assets
contains
   procedure :: partial_fit_transform => return_on_assets_transform
end type return_on_assets

!> net_income_ttm / book_equity, NaN unless book_equity > 0 (skfolio ReturnOnEquity, stateless)
type, extends(base_descriptor) :: return_on_equity
contains
   procedure :: partial_fit_transform => return_on_equity_transform
end type return_on_equity

!> sales_ttm / enterprise_value, NaN unless
!> enterprise_value > 0 (skfolio SalesToEnterpriseValue, stateless)
type, extends(base_descriptor) :: sales_to_enterprise_value
contains
   procedure :: partial_fit_transform => sales_to_enterprise_value_transform
end type sales_to_enterprise_value

!> book_equity / market_cap (skfolio BookToPrice, stateless)
type, extends(base_descriptor) :: book_to_price
contains
   procedure :: partial_fit_transform => book_to_price_transform
end type book_to_price

!> operating_cash_flow_ttm / market_cap (skfolio CashFlowToPrice, stateless)
type, extends(base_descriptor) :: cash_flow_to_price
contains
   procedure :: partial_fit_transform => cash_flow_to_price_transform
end type cash_flow_to_price

!> sales_ttm / market_cap (skfolio SalesToPrice, stateless)
type, extends(base_descriptor) :: sales_to_price
contains
   procedure :: partial_fit_transform => sales_to_price_transform
end type sales_to_price

!> log(market_cap) (skfolio LogMarketCap, stateless)
type, extends(base_descriptor) :: log_market_cap
contains
   procedure :: partial_fit_transform => log_market_cap_transform
end type log_market_cap

!> short_interest / adj_shares_outstanding (skfolio ShortInterest, stateless)
type, extends(base_descriptor) :: short_interest
contains
   procedure :: partial_fit_transform => short_interest_transform
end type short_interest

!> field(t) / field(t - lag) - 1 for a non-negative field (skfolio GrowthRate, online); NaN for
!> the first lag observations and for inactive assets
type, extends(base_descriptor) :: growth_rate
   character(len=name_len) :: field = ''
   integer :: lag = 252
   real(kind=dp), allocatable :: growth_rate(:)   !< last row (skfolio growth_rate_)
   real(kind=dp), allocatable :: buffer(:, :)     !< last lag observations of field
contains
   procedure :: partial_fit_transform => growth_rate_transform
end type growth_rate

!> (field(t) - field(t - lag)) / scale_field(t) (skfolio ChangeToScale, online)
type, extends(base_descriptor) :: change_to_scale
   character(len=name_len) :: field = ''
   character(len=name_len) :: scale_field = ''
   integer :: lag = 252
   real(kind=dp), allocatable :: change_to_scale(:)  !< last row (skfolio change_to_scale_)
   real(kind=dp), allocatable :: buffer(:, :)
contains
   procedure :: partial_fit_transform => change_to_scale_transform
end type change_to_scale

!> field(t) / scale_field(t) - field(t - lag) / scale_field(t - lag) (skfolio
!> ChangeInIntensity, online)
type, extends(base_descriptor) :: change_in_intensity
   character(len=name_len) :: field = ''
   character(len=name_len) :: scale_field = ''
   integer :: lag = 252
   real(kind=dp), allocatable :: change_in_intensity(:)  !< last row
   real(kind=dp), allocatable :: buffer(:, :)
contains
   procedure :: partial_fit_transform => change_in_intensity_transform
end type change_in_intensity

contains

! ------------------------------------------------------------------------------------------
! stateless ratios
! ------------------------------------------------------------------------------------------

function dividend_to_price_transform(self, x, stat) result(y)
class(dividend_to_price), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'dividends_ttm', 'market_cap'], &
   strictly_positive_or_nan=[character(len=name_len) :: 'market_cap'], &
   non_negative_or_nan=[character(len=name_len) :: 'dividends_ttm'])
if (ierr /= 0) return
y = sdiv(v('dividends_ttm'), v('market_cap'))
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function dividend_to_price_transform

function forward_dividend_to_price_transform(self, x, stat) result(y)
class(forward_dividend_to_price), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'dps_ntm', 'adj_close'], &
   strictly_positive_or_nan=[character(len=name_len) :: 'adj_close'], &
   non_negative_or_nan=[character(len=name_len) :: 'dps_ntm'])
if (ierr /= 0) return
y = sdiv(v('dps_ntm'), v('adj_close'))
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function forward_dividend_to_price_transform

function shareholder_yield_transform(self, x, stat) result(y)
class(shareholder_yield), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'dividends_ttm', 'net_buybacks_ttm', 'market_cap'], &
   finite_or_nan=[character(len=name_len) :: 'net_buybacks_ttm'], &
   strictly_positive_or_nan=[character(len=name_len) :: 'market_cap'], &
   non_negative_or_nan=[character(len=name_len) :: 'dividends_ttm'])
if (ierr /= 0) return
y = sdiv(v('dividends_ttm') + v('net_buybacks_ttm'), v('market_cap'))
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function shareholder_yield_transform

function accruals_cash_flow_transform(self, x, stat) result(y)
class(accruals_cash_flow), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
real(kind=dp), allocatable :: d(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'net_income_ttm', 'operating_cash_flow_ttm', &
   'total_assets'], finite_or_nan=[character(len=name_len) :: 'net_income_ttm', &
   'operating_cash_flow_ttm', 'total_assets'])
if (ierr /= 0) return
d = v('total_assets')
y = positive(sdiv(v('net_income_ttm') - v('operating_cash_flow_ttm'), d), d)
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function accruals_cash_flow_transform

function analyst_dispersion_to_price_transform(self, x, stat) result(y)
class(analyst_dispersion_to_price), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'eps_ntm_std', 'adj_close'], &
   strictly_positive_or_nan=[character(len=name_len) :: 'adj_close'], &
   non_negative_or_nan=[character(len=name_len) :: 'eps_ntm_std'])
if (ierr /= 0) return
y = sdiv(v('eps_ntm_std'), v('adj_close'))
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function analyst_dispersion_to_price_transform

function earnings_to_price_transform(self, x, stat) result(y)
class(earnings_to_price), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'net_income_ttm', 'market_cap'], &
   finite_or_nan=[character(len=name_len) :: 'net_income_ttm'], &
   strictly_positive_or_nan=[character(len=name_len) :: 'market_cap'])
if (ierr /= 0) return
y = sdiv(v('net_income_ttm'), v('market_cap'))
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function earnings_to_price_transform

function ebitda_to_enterprise_value_transform(self, x, stat) result(y)
class(ebitda_to_enterprise_value), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
real(kind=dp), allocatable :: d(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'ebitda_ttm', 'enterprise_value'], &
   finite_or_nan=[character(len=name_len) :: 'ebitda_ttm', 'enterprise_value'])
if (ierr /= 0) return
d = v('enterprise_value')
y = positive(sdiv(v('ebitda_ttm'), d), d)
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function ebitda_to_enterprise_value_transform

function forward_earnings_to_price_transform(self, x, stat) result(y)
class(forward_earnings_to_price), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'eps_ntm', 'adj_close'], &
   finite_or_nan=[character(len=name_len) :: 'eps_ntm'], &
   strictly_positive_or_nan=[character(len=name_len) :: 'adj_close'])
if (ierr /= 0) return
y = sdiv(v('eps_ntm'), v('adj_close'))
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function forward_earnings_to_price_transform

function book_leverage_transform(self, x, stat) result(y)
class(book_leverage), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
real(kind=dp), allocatable :: d(:, :), n(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'total_debt', 'book_equity'], &
   finite_or_nan=[character(len=name_len) :: 'total_debt', 'book_equity'])
if (ierr /= 0) return
n = v('total_debt')
d = n + v('book_equity')
y = positive(sdiv(n, d), d)
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function book_leverage_transform

function debt_to_assets_transform(self, x, stat) result(y)
class(debt_to_assets), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
real(kind=dp), allocatable :: d(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'total_debt', 'total_assets'], &
   finite_or_nan=[character(len=name_len) :: 'total_debt', 'total_assets'])
if (ierr /= 0) return
d = v('total_assets')
y = positive(sdiv(v('total_debt'), d), d)
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function debt_to_assets_transform

function market_leverage_transform(self, x, stat) result(y)
class(market_leverage), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
real(kind=dp), allocatable :: d(:, :), n(:, :), m(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'total_debt', 'market_cap'], &
   finite_or_nan=[character(len=name_len) :: 'total_debt', 'market_cap'])
if (ierr /= 0) return
n = v('total_debt')
m = v('market_cap')
d = n + m
y = positive(positive(sdiv(n, d), d), m)
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function market_leverage_transform

function asset_turnover_transform(self, x, stat) result(y)
class(asset_turnover), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
real(kind=dp), allocatable :: d(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'sales_ttm', 'total_assets'], &
   finite_or_nan=[character(len=name_len) :: 'sales_ttm', 'total_assets'])
if (ierr /= 0) return
d = v('total_assets')
y = positive(sdiv(v('sales_ttm'), d), d)
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function asset_turnover_transform

function cash_flow_to_assets_transform(self, x, stat) result(y)
class(cash_flow_to_assets), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
real(kind=dp), allocatable :: d(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'operating_cash_flow_ttm', 'total_assets'], &
   finite_or_nan=[character(len=name_len) :: 'operating_cash_flow_ttm', 'total_assets'])
if (ierr /= 0) return
d = v('total_assets')
y = positive(sdiv(v('operating_cash_flow_ttm'), d), d)
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function cash_flow_to_assets_transform

function gross_margin_transform(self, x, stat) result(y)
class(gross_margin), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
real(kind=dp), allocatable :: d(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'sales_ttm', 'cost_of_revenue_ttm'], &
   finite_or_nan=[character(len=name_len) :: 'sales_ttm', 'cost_of_revenue_ttm'])
if (ierr /= 0) return
d = v('sales_ttm')
y = positive(sdiv(d - v('cost_of_revenue_ttm'), d), d)
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function gross_margin_transform

function gross_profitability_transform(self, x, stat) result(y)
class(gross_profitability), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
real(kind=dp), allocatable :: d(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'sales_ttm', 'cost_of_revenue_ttm', 'total_assets'], &
   finite_or_nan=[character(len=name_len) :: 'sales_ttm', 'cost_of_revenue_ttm', &
   'total_assets'])
if (ierr /= 0) return
d = v('total_assets')
y = positive(sdiv(v('sales_ttm') - v('cost_of_revenue_ttm'), d), d)
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function gross_profitability_transform

function return_on_assets_transform(self, x, stat) result(y)
class(return_on_assets), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
real(kind=dp), allocatable :: d(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'net_income_ttm', 'total_assets'], &
   finite_or_nan=[character(len=name_len) :: 'net_income_ttm', 'total_assets'])
if (ierr /= 0) return
d = v('total_assets')
y = positive(sdiv(v('net_income_ttm'), d), d)
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function return_on_assets_transform

function return_on_equity_transform(self, x, stat) result(y)
class(return_on_equity), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
real(kind=dp), allocatable :: d(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'net_income_ttm', 'book_equity'], &
   finite_or_nan=[character(len=name_len) :: 'net_income_ttm', 'book_equity'])
if (ierr /= 0) return
d = v('book_equity')
y = positive(sdiv(v('net_income_ttm'), d), d)
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function return_on_equity_transform

function sales_to_enterprise_value_transform(self, x, stat) result(y)
class(sales_to_enterprise_value), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
real(kind=dp), allocatable :: d(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'sales_ttm', 'enterprise_value'], &
   finite_or_nan=[character(len=name_len) :: 'sales_ttm', 'enterprise_value'])
if (ierr /= 0) return
d = v('enterprise_value')
y = positive(sdiv(v('sales_ttm'), d), d)
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function sales_to_enterprise_value_transform

function book_to_price_transform(self, x, stat) result(y)
class(book_to_price), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'book_equity', 'market_cap'], &
   finite_or_nan=[character(len=name_len) :: 'book_equity'], &
   strictly_positive_or_nan=[character(len=name_len) :: 'market_cap'])
if (ierr /= 0) return
y = sdiv(v('book_equity'), v('market_cap'))
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function book_to_price_transform

function cash_flow_to_price_transform(self, x, stat) result(y)
class(cash_flow_to_price), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'operating_cash_flow_ttm', 'market_cap'], &
   finite_or_nan=[character(len=name_len) :: 'operating_cash_flow_ttm'], &
   strictly_positive_or_nan=[character(len=name_len) :: 'market_cap'])
if (ierr /= 0) return
y = sdiv(v('operating_cash_flow_ttm'), v('market_cap'))
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function cash_flow_to_price_transform

function sales_to_price_transform(self, x, stat) result(y)
class(sales_to_price), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'sales_ttm', 'market_cap'], &
   finite_or_nan=[character(len=name_len) :: 'sales_ttm'], &
   strictly_positive_or_nan=[character(len=name_len) :: 'market_cap'])
if (ierr /= 0) return
y = sdiv(v('sales_ttm'), v('market_cap'))
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function sales_to_price_transform

function log_market_cap_transform(self, x, stat) result(y)
class(log_market_cap), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'market_cap'], &
   strictly_positive_or_nan=[character(len=name_len) :: 'market_cap'])
if (ierr /= 0) return
y = log(v('market_cap'))
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function log_market_cap_transform

function short_interest_transform(self, x, stat) result(y)
class(short_interest), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'short_interest', 'adj_shares_outstanding'], &
   strictly_positive_or_nan=[character(len=name_len) :: 'adj_shares_outstanding'], &
   non_negative_or_nan=[character(len=name_len) :: 'short_interest'])
if (ierr /= 0) return
y = sdiv(v('short_interest'), v('adj_shares_outstanding'))
contains
   function v(name)
   character(len=*), intent(in) :: name
   real(kind=dp), allocatable :: v(:, :)
   v = x%get_values(name)
   end function v
end function short_interest_transform

! ------------------------------------------------------------------------------------------
! growth (skfolio/descriptor/_growth)
! ------------------------------------------------------------------------------------------

function growth_rate_transform(self, x, stat) result(y)
class(growth_rate), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :), values(:, :)
integer :: ierr, n, nb
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: self%field], &
   finite_or_nan=[character(len=name_len) :: self%field], reset=.not. self%fitted)
if (ierr /= 0) return
call check_positive_integer(self%lag, 'lag', ierr, stat)
if (ierr /= 0) return
values = x%get_values(trim(self%field))
if (any(.not. is_nan(values) .and. values < 0.0_dp)) then
   call raise_error(skf_value_error, 'Field "'//trim(self%field)// &
      '" contains negative values. '// &
      'GrowthRate requires a non-negative characteristic (e.g., sales, total assets, '// &
      'capex). For characteristics that can be negative (e.g., net income, EPS), use '// &
      'EarningsChangeToPrice instead.', stat)
   return
end if
n = size(values, 1)
if (.not. self%fitted) call init_lag_buffer(self%buffer, self%lag, size(values, 2))
allocate (y(n, size(values, 2)))
y = nan()
nb = min(self%lag, n)
y(1:nb, :) = sdiv(values(1:nb, :), self%buffer(1:nb, :)) - 1.0_dp
if (n > self%lag) y(self%lag + 1:n, :) = sdiv(values(self%lag + 1:n, :), &
   values(1:n - self%lag, :)) - 1.0_dp
call update_buffer(self%buffer, values, self%lag)
where (.not. x%active_mask) y = nan()
self%growth_rate = y(n, :)
self%fitted = .true.
end function growth_rate_transform

function change_to_scale_transform(self, x, stat) result(y)
class(change_to_scale), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :), values(:, :), scale(:, :)
integer :: ierr, n, nb
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: self%field, self%scale_field], &
   finite_or_nan=[character(len=name_len) :: self%field], &
   strictly_positive_or_nan=[character(len=name_len) :: self%scale_field], &
   reset=.not. self%fitted)
if (ierr /= 0) return
call check_positive_integer(self%lag, 'lag', ierr, stat)
if (ierr /= 0) return
values = x%get_values(trim(self%field))
scale = x%get_values(trim(self%scale_field))
n = size(values, 1)
if (.not. self%fitted) call init_lag_buffer(self%buffer, self%lag, size(values, 2))
allocate (y(n, size(values, 2)))
y = nan()
nb = min(self%lag, n)
y(1:nb, :) = sdiv(values(1:nb, :) - self%buffer(1:nb, :), scale(1:nb, :))
if (n > self%lag) y(self%lag + 1:n, :) = sdiv(values(self%lag + 1:n, :) - &
   values(1:n - self%lag, :), scale(self%lag + 1:n, :))
call update_buffer(self%buffer, values, self%lag)
where (.not. x%active_mask) y = nan()
self%change_to_scale = y(n, :)
self%fitted = .true.
end function change_to_scale_transform

function change_in_intensity_transform(self, x, stat) result(y)
class(change_in_intensity), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :), ratio(:, :)
integer :: ierr, n, nb
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: self%field, self%scale_field], &
   finite_or_nan=[character(len=name_len) :: self%field], &
   strictly_positive_or_nan=[character(len=name_len) :: self%scale_field], &
   reset=.not. self%fitted)
if (ierr /= 0) return
call check_positive_integer(self%lag, 'lag', ierr, stat)
if (ierr /= 0) return
ratio = sdiv(x%get_values(trim(self%field)), x%get_values(trim(self%scale_field)))
n = size(ratio, 1)
if (.not. self%fitted) call init_lag_buffer(self%buffer, self%lag, size(ratio, 2))
allocate (y(n, size(ratio, 2)))
y = nan()
nb = min(self%lag, n)
y(1:nb, :) = ratio(1:nb, :) - self%buffer(1:nb, :)
if (n > self%lag) y(self%lag + 1:n, :) = ratio(self%lag + 1:n, :) - ratio(1:n - self%lag, :)
call update_buffer(self%buffer, ratio, self%lag)
where (.not. x%active_mask) y = nan()
self%change_in_intensity = y(n, :)
self%fitted = .true.
end function change_in_intensity_transform

subroutine init_lag_buffer(buffer, lag, n_assets)
real(kind=dp), allocatable, intent(inout) :: buffer(:, :)
integer, intent(in) :: lag, n_assets
if (allocated(buffer)) deallocate (buffer)
allocate (buffer(lag, n_assets))
buffer = nan()
end subroutine init_lag_buffer

!> growth rate of total_assets over lag observations (skfolio AssetsGrowthRate)
function assets_growth_rate(lag) result(d)
integer, intent(in), optional :: lag
type(growth_rate) :: d
d%field = 'total_assets'
if (present(lag)) d%lag = lag
end function assets_growth_rate

!> growth rate of sales_ttm over lag observations (skfolio SalesGrowthRate)
function sales_growth_rate(lag) result(d)
integer, intent(in), optional :: lag
type(growth_rate) :: d
d%field = 'sales_ttm'
if (present(lag)) d%lag = lag
end function sales_growth_rate

!> growth rate of adj_shares_outstanding over lag observations (skfolio IssuanceGrowthRate)
function issuance_growth_rate(lag) result(d)
integer, intent(in), optional :: lag
type(growth_rate) :: d
d%field = 'adj_shares_outstanding'
if (present(lag)) d%lag = lag
end function issuance_growth_rate

!> change of net_income_ttm over lag observations scaled by market_cap (skfolio
!> EarningsChangeToPrice)
function earnings_change_to_price(lag) result(d)
integer, intent(in), optional :: lag
type(change_to_scale) :: d
d%field = 'net_income_ttm'
d%scale_field = 'market_cap'
if (present(lag)) d%lag = lag
end function earnings_change_to_price

!> change of capex_ttm / total_assets over lag observations (skfolio
!> CapexToAssetsChangeInIntensity)
function capex_to_assets_change_in_intensity(lag) result(d)
integer, intent(in), optional :: lag
type(change_in_intensity) :: d
d%field = 'capex_ttm'
d%scale_field = 'total_assets'
if (present(lag)) d%lag = lag
end function capex_to_assets_change_in_intensity

! ------------------------------------------------------------------------------------------
! helpers
! ------------------------------------------------------------------------------------------

!> numerator / denominator, NaN where the result is not finite (safe_divide with NaN fill)
elemental real(kind=dp) function sdiv(numerator, denominator)
real(kind=dp), intent(in) :: numerator, denominator
sdiv = safe_divide(numerator, denominator, fill_value=nan())
end function sdiv

!> value where denominator > 0, NaN elsewhere
elemental real(kind=dp) function positive(value, denominator)
real(kind=dp), intent(in) :: value, denominator
if (denominator > 0.0_dp) then
   positive = value
else
   positive = nan()
end if
end function positive

end module skf_descriptors_fundamental

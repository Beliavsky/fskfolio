!> Rebuild the synthetic asset panel written by tools/ref_panel.py (put_panel) from the loaded
!> reference values, for test_descriptors, test_factor_exposure and test_alpha.
module skf_test_panel
use skf_kinds, only: dp, nan
use skf_io, only: label_len
use skf_asset_panel, only: asset_panel, panel_field, field_2d, field_categorical, field_3d, &
   make_asset_panel, inactive_zero
use skf_test_utils, only: ref, ref_matrix, has_ref
implicit none
private
public :: reference_panel, factor_names, factor_families

character(len=*), parameter :: numeric_fields(24) = [character(len=24) :: 'returns', &
   'adj_close', 'adj_volume', 'adj_shares_outstanding', 'market_cap', 'ebitda_ttm', &
   'enterprise_value', 'net_income_ttm', 'sales_ttm', 'dividends_ttm', 'net_buybacks_ttm', &
   'book_equity', 'operating_cash_flow_ttm', 'total_debt', 'total_assets', &
   'cost_of_revenue_ttm', 'capex_ttm', 'short_interest', 'eps_ntm', 'dps_ntm', &
   'eps_ntm_std', 'benchmark_weights', 'idio_returns', 'idio_variances']
character(len=label_len), parameter :: factor_names(4) = [character(len=label_len) :: 'mkt', &
   'mom', 'val', 'size']
character(len=label_len), parameter :: factor_families(4) = [character(len=label_len) :: &
   'market', 'style', 'style', 'style']

contains

!> the panel stored in the loaded reference file (prefix selects a second panel if given)
function reference_panel(prefix) result(p)
character(len=*), intent(in), optional :: prefix
type(asset_panel) :: p
type(panel_field), allocatable :: fields(:)
character(len=label_len), allocatable :: obs(:), assets(:), levels(:)
character(len=:), allocatable :: pre
real(kind=dp), allocatable :: shp(:), v3(:)
integer :: no, na, k, nl
pre = ''
if (present(prefix)) pre = prefix
shp = ref(pre//'panel_shape')
no = nint(shp(1))
na = nint(shp(2))
allocate (obs(no), assets(na), fields(0))
do k = 1, no
   write (obs(k), '(a,i4.4)') 'o', k
end do
do k = 1, na
   write (assets(k), '(a,i3.3)') 'A', k
end do
do k = 1, size(numeric_fields)
   if (.not. has_ref(pre//'f_'//trim(numeric_fields(k)))) cycle
   if (trim(numeric_fields(k)) == 'benchmark_weights') then
      fields = [fields, field_2d(trim(numeric_fields(k)), &
         ref_matrix(pre//'f_'//trim(numeric_fields(k)), na), inactive_policy=inactive_zero)]
   else
      fields = [fields, field_2d(trim(numeric_fields(k)), &
         ref_matrix(pre//'f_'//trim(numeric_fields(k)), na))]
   end if
end do
if (has_ref(pre//'c_industry')) then
   nl = nint(sum(ref(pre//'nlevels_industry')))
   allocate (levels(nl))
   do k = 1, nl
      write (levels(k), '(a,i2.2)') 'ind', k - 1
   end do
   fields = [fields, field_categorical('industry', nint(ref_matrix(pre//'c_industry', na)), &
      levels)]
end if
if (has_ref(pre//'x3_exposures')) then
   v3 = ref(pre//'x3_exposures')
   fields = [fields, field_3d('exposures', reshape(v3, [no, na, 4], order=[3, 2, 1]), &
      'factor', factor_names, factor_families)]
end if
p = make_asset_panel(fields, obs, assets, active_mask=ref_matrix(pre//'active', na) > 0.5_dp, &
   estimation_mask=ref_matrix(pre//'estimation', na) > 0.5_dp)
end function reference_panel

end module skf_test_panel

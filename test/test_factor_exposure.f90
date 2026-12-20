!> Tests of skf_factor_exposure (GlobalFactor, OneHotCategoricalFactors, FixedWeightedFactor,
!> DerivedFactor) against skfolio (reference values from tools/ref_factor_exposure.py).
program test_factor_exposure
use skf_kinds, only: dp, set_warnings
use skf_asset_panel, only: asset_panel
use skf_cs_transformers, only: cs_gaussian_rank_scaler, cs_winsorizer
use skf_descriptors
use skf_factor_exposure
use skf_factor_tools, only: cs_transformer_of, cs_passthrough
use skf_test_utils, only: load_reference, ref, ref_matrix, check, check_true, finish_tests
use skf_test_panel, only: reference_panel
implicit none
type(asset_panel) :: x, xa, xb
type(global_factor) :: gf
type(one_hot_categorical_factors) :: oh
type(fixed_weighted_factor) :: f
type(derived_factor) :: d
real(kind=dp), allocatable :: y(:, :), a(:, :), b(:, :), e(:, :, :), size_expo(:, :)
integer :: n, i

call load_reference('test/reference_factor_exposure.txt')
call set_warnings(.false.)
x = reference_panel()
n = x%n_observations()

gf = global_factor(family='market')
call check('global', flat(gf%fit_transform(x)))
e = gf%fit_transform_3d(x)
call check_true('global_3d', size(e, 3) == 1)

oh = one_hot_categorical_factors(category='industry', family='industry')
e = oh%fit_transform(x)
call check('one_hot', flat3(e))
call check_true('one_hot_names', size(oh%factor_names) == size(e, 3))

f = fixed_weighted_factor(descriptors=[named_descriptor('btp', book_to_price())])
call check('fwf_single', flat(f%fit_transform(x)))

f = multi()
call check('fwf_multi', flat(f%fit_transform(x)))
f = multi()
xa = x%isel(observations=[(i, i=1, 70)])
xb = x%isel(observations=[(i, i=71, n)])
a = f%partial_fit_transform(xa)
b = f%partial_fit_transform(xb)
y = ref_matrix('fwf_online', x%n_assets())
y(1:70, :) = a
y(71:, :) = b
call check('fwf_online', flat(y))

f = fixed_weighted_factor(descriptors=[named_descriptor('btp', book_to_price()), &
   named_descriptor('size', log_market_cap())], outlier_transformer=cs_passthrough(), &
   scoring_transformer=cs_transformer_of(cs_gaussian_rank_scaler(min_group_size=2)), &
   transform_by_group='industry')
call check('fwf_group', flat(f%fit_transform(x)))

f = fixed_weighted_factor(descriptors=[named_descriptor('size', log_market_cap())])
size_expo = f%fit_transform(x)
d = derived_factor(source='size', family='style')
d%func => square
call check('derived', flat(d%fit_transform_source(x, size_expo)))
d = derived_factor(source='size', outlier_transformer=cs_transformer_of(cs_winsorizer()), &
   transform_by_group='industry')
d%func => square
call check('derived_winsor', flat(d%fit_transform_source(x, size_expo)))

call finish_tests('test_factor_exposure')

contains

function multi() result(m)
type(fixed_weighted_factor) :: m
m = fixed_weighted_factor(descriptors=[ &
   named_descriptor('mom', ew_momentum(half_life=10.0_dp, skip=5)), &
   named_descriptor('btp', book_to_price()), named_descriptor('size', log_market_cap())], &
   weights=[0.5_dp, 0.3_dp, 0.2_dp], min_coverage=0.6_dp)
end function multi

function square(a) result(b)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), allocatable :: b(:, :)
b = a**2
end function square

!> 3D array in numpy (row-major) order
function flat3(a) result(v)
real(kind=dp), intent(in) :: a(:, :, :)
real(kind=dp), allocatable :: v(:)
v = reshape(reshape(a, [size(a, 3), size(a, 2), size(a, 1)], order=[3, 2, 1]), [size(a)])
end function flat3

function flat(m) result(v)
real(kind=dp), intent(in) :: m(:, :)
real(kind=dp), allocatable :: v(:)
v = reshape(transpose(m), [size(m)])
end function flat

end program test_factor_exposure

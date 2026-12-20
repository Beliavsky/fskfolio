!> Translation of skfolio/descriptor/_base.py (BaseDescriptor, BaseDescriptorComposition,
!> _BaseRollingLogReturn), skfolio/descriptor/_utils.py (_EWMean, _EWMoments, _EWRegression,
!> _ReturnAverager), skfolio/descriptor/_passthrough.py (Passthrough), the AssetPanel
!> transformer contract of skfolio/base.py (BaseAssetPanelTransformer) and the panel checks of
!> skfolio/utils/validation.py (validate_asset_panel).
!>
!> A descriptor maps an asset_panel to one value per observation and asset, an array
!> (n_observations, n_assets). Every descriptor has fit_transform (start from a clean state)
!> and partial_fit_transform (continue from the current state; for stateless descriptors it is
!> the same computation). The fitted attribute of online descriptors (skfolio momentum_, ...)
!> is the last row of the latest output.
!>
!> Differences from skfolio: optional integer parameters that are None by default
!> (min_periods) use 0 for None; inputs that skfolio routes through fit parameters are
!> components of the estimator set before the call.
module skf_descriptor_base
use skf_kinds, only: dp, nan, is_nan, is_finite, raise_error, skf_value_error, skf_type_error
use skf_io, only: label_len
use skf_asset_panel, only: asset_panel, field_kind_3d, field_kind_categorical
use skf_special, only: log1p, expm1
implicit none
private
public :: base_asset_panel_transformer, base_descriptor, named_descriptor, passthrough, &
   validate_asset_panel, validate_descriptor_names, name_len, ew_mean, ew_moments, &
   ew_regression, return_averager, rolling_log_return_state, resolve_min_periods, &
   check_positive_real, check_positive_integer, check_non_negative_integer, &
   check_unit_interval, check_non_negative_real

integer, parameter :: name_len = 64  !< length of field-name list entries

real(kind=dp), parameter :: min_relative_spread = 32.0_dp*epsilon(1.0_dp)
real(kind=dp), parameter :: min_variance_ratio = 1.0e-8_dp
real(kind=dp), parameter :: rounding_tol = 64.0_dp*epsilon(1.0_dp)

!> estimators that transform asset panels (skfolio BaseAssetPanelTransformer): the asset
!> names seen during fitting
type, abstract :: base_asset_panel_transformer
   integer :: n_assets = 0
   character(len=label_len), allocatable :: asset_names(:)
end type base_asset_panel_transformer

!> base type of the descriptors (skfolio BaseDescriptor)
type, abstract, extends(base_asset_panel_transformer) :: base_descriptor
   logical :: fitted = .false.  !< the online state exists (skfolio: the fitted attribute)
contains
   procedure(descriptor_transform_iface), deferred :: partial_fit_transform
   procedure :: fit_transform => descriptor_fit_transform
   procedure :: reset => descriptor_reset
end type base_descriptor

abstract interface
   !> update the state and compute the descriptor (continuing from the current state)
   function descriptor_transform_iface(self, x, stat) result(y)
      import :: base_descriptor, asset_panel, dp
      class(base_descriptor), intent(inout) :: self
      type(asset_panel), intent(in) :: x
      integer, intent(out), optional :: stat
      real(kind=dp), allocatable :: y(:, :)
   end function descriptor_transform_iface
end interface

!> a (name, descriptor) pair (skfolio's `descriptors` list entries)
type :: named_descriptor
   character(len=:), allocatable :: name
   class(base_descriptor), allocatable :: descriptor
end type named_descriptor

!> the field as is (skfolio Passthrough); categorical codes are returned as reals
type, extends(base_descriptor) :: passthrough
   character(len=name_len) :: field = ''
contains
   procedure :: partial_fit_transform => passthrough_transform
end type passthrough

!> exponentially weighted means per asset with per-asset bias correction (skfolio _EWMean)
type :: ew_mean
   real(kind=dp) :: decay = 0.0_dp
   integer, allocatable :: n_observations(:)
   real(kind=dp), allocatable :: weighted_sum(:)
contains
   procedure :: init => ewm_init
   procedure :: reset => ewm_reset
   procedure :: update => ewm_update
   procedure :: mean => ewm_mean
end type ew_mean

!> exponentially weighted means and covariances of n_variables return series per asset by the
!> weighted Welford algorithm (skfolio _EWMoments); variable 1 is the market, the last one
!> the asset
type :: ew_moments
   integer :: n_variables = 0
   real(kind=dp) :: decay = 0.0_dp
   real(kind=dp) :: observation_weight = 0.0_dp
   integer, allocatable :: n_observations(:)
   real(kind=dp), allocatable :: observation_weight_sum(:)
   real(kind=dp), allocatable :: last_returns(:, :)            !< (n_variables, n_assets)
   real(kind=dp), allocatable :: mean_offset(:, :)             !< (n_variables, n_assets)
   real(kind=dp), allocatable :: covariance_numerator(:, :, :) !< (nv, nv, n_assets)
contains
   procedure :: init => ewmo_init
   procedure :: reset => ewmo_reset
   procedure :: update => ewmo_update
end type ew_moments

!> exponentially weighted regression of asset returns on market returns, optionally with a
!> macro series (sensitivity after removing the market) (skfolio _EWRegression)
type :: ew_regression
   logical :: include_macro_returns = .false.
   logical :: estimate_beta_variance = .false.
   type(ew_moments) :: moments
   type(ew_moments) :: squared_weight_moments
   logical, allocatable :: constant_market(:)
contains
   procedure :: init => ewr_init
   procedure :: reset => ewr_reset
   procedure :: update => ewr_update
   procedure :: beta => ewr_beta
   procedure :: beta_variance => ewr_beta_variance
   procedure, private :: has_sufficient_variation => ewr_has_variation
end type ew_regression

!> averages of return series over fixed windows of aggregation_period observations
!> (skfolio _ReturnAverager)
type :: return_averager
   integer :: aggregation_period = 1
   integer :: window_position = 0
   integer, allocatable :: n_observations(:)
   real(kind=dp), allocatable :: last_returns(:, :)
   real(kind=dp), allocatable :: mean_offset(:, :)
contains
   procedure :: init => ra_init
   procedure :: update => ra_update
end type return_averager

!> state of the fixed-window log-return descriptors (skfolio _BaseRollingLogReturn), used by
!> RollingMomentum and Reversal
type :: rolling_log_return_state
   integer :: window = 1
   integer :: skip = 0
   integer :: buffer_length = 0
   real(kind=dp), allocatable :: contrib_buffer(:, :)
   logical, allocatable :: active_mask_buffer(:, :)
   real(kind=dp), allocatable :: rolling_sum(:)
   integer, allocatable :: active_count(:)
   integer :: n_seen = 0
contains
   procedure :: init => rlr_init
   procedure :: update => rlr_update
end type rolling_log_return_state

contains

! ------------------------------------------------------------------------------------------
! base descriptor
! ------------------------------------------------------------------------------------------

!> compute the descriptor from a clean state
function descriptor_fit_transform(self, x, stat) result(y)
class(base_descriptor), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
call self%reset()
y = self%partial_fit_transform(x, stat)
end function descriptor_fit_transform

!> forget the fitted state
subroutine descriptor_reset(self)
class(base_descriptor), intent(inout) :: self
self%fitted = .false.
end subroutine descriptor_reset

function passthrough_transform(self, x, stat) result(y)
class(passthrough), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, required=[character(len=name_len) :: self%field])
if (ierr /= 0) return
y = x%get_values(trim(self%field))
end function passthrough_transform

!> check the (name, descriptor) list: nonempty, unique names, allocated descriptors
subroutine validate_descriptor_names(descriptors, stat)
type(named_descriptor), intent(in) :: descriptors(:)
integer, intent(out), optional :: stat
integer :: i, j
if (present(stat)) stat = 0
if (size(descriptors) == 0) then
   call raise_error(skf_value_error, 'Invalid ''descriptors'' attribute, ''descriptors'' '// &
      'should be a list of (name, descriptor) tuples.', stat)
   return
end if
do i = 1, size(descriptors)
   if (.not. allocated(descriptors(i)%descriptor)) then
      call raise_error(skf_type_error, 'Expected descriptor to be a BaseDescriptor', stat)
      return
   end if
   if (.not. allocated(descriptors(i)%name)) then
      call raise_error(skf_value_error, 'Descriptor names must be set', stat)
      return
   end if
   do j = 1, i - 1
      if (descriptors(j)%name == descriptors(i)%name) then
         call raise_error(skf_value_error, 'Names provided are not unique: '// &
            descriptors(i)%name, stat)
         return
      end if
   end do
end do
end subroutine validate_descriptor_names

! ------------------------------------------------------------------------------------------
! panel validation
! ------------------------------------------------------------------------------------------

!> validate an asset panel and set (reset = .true., default) or check (reset = .false.) the
!> asset names of the estimator (skfolio validate_asset_panel); ierr is nonzero on error
subroutine validate_asset_panel(est, x, ierr, stat, required, finite_or_nan, &
   finite_when_active, strictly_positive_or_nan, strictly_positive_when_active, &
   non_negative_or_nan, reset)
class(base_asset_panel_transformer), intent(inout) :: est
type(asset_panel), intent(in) :: x
integer, intent(out) :: ierr
integer, intent(out), optional :: stat
character(len=*), intent(in), optional :: required(:), finite_or_nan(:), &
   finite_when_active(:), strictly_positive_or_nan(:), strictly_positive_when_active(:), &
   non_negative_or_nan(:)
logical, intent(in), optional :: reset
logical :: rs
real(kind=dp), allocatable :: v(:, :)
integer :: k
ierr = 0
if (present(stat)) stat = 0
rs = .true.
if (present(reset)) rs = reset
if (.not. rs) then
   if (.not. allocated(est%asset_names)) then
      ierr = 1
   else if (size(est%asset_names) /= x%n_assets()) then
      ierr = 1
   else if (any(est%asset_names /= x%asset_names)) then
      ierr = 1
   end if
   if (ierr /= 0) then
      call raise_error(skf_value_error, 'asset_names don''t match the fitted asset names.', &
         stat)
      return
   end if
end if
if (present(required)) then
   do k = 1, size(required)
      if (.not. x%has_field(trim(required(k)))) then
         ierr = 1
         call raise_error(skf_value_error, 'Required fields are missing: '// &
            trim(required(k)), stat)
         return
      end if
   end do
end if
if (present(finite_or_nan)) then
   do k = 1, size(finite_or_nan)
      if (.not. get(finite_or_nan(k))) return
      if (any(.not. is_nan(v) .and. .not. is_finite(v))) then
         call fail(finite_or_nan(k), 'must contain finite values or NaN.')
         return
      end if
   end do
end if
if (present(finite_when_active)) then
   do k = 1, size(finite_when_active)
      if (.not. get(finite_when_active(k))) return
      if (any(.not. is_finite(v) .and. x%active_mask)) then
         call fail(finite_when_active(k), 'must be finite wherever `active_mask` is True.')
         return
      end if
   end do
end if
if (present(strictly_positive_or_nan)) then
   do k = 1, size(strictly_positive_or_nan)
      if (.not. get(strictly_positive_or_nan(k))) return
      if (any(.not. is_nan(v) .and. (.not. is_finite(v) .or. v <= 0.0_dp))) then
         call fail(strictly_positive_or_nan(k), &
            'must contain strictly positive finite values or NaN.')
         return
      end if
   end do
end if
if (present(strictly_positive_when_active)) then
   do k = 1, size(strictly_positive_when_active)
      if (.not. get(strictly_positive_when_active(k))) return
      if (any((.not. is_finite(v) .or. v <= 0.0_dp) .and. x%active_mask)) then
         call fail(strictly_positive_when_active(k), &
            'must be strictly positive and finite wherever `active_mask` is True.')
         return
      end if
   end do
end if
if (present(non_negative_or_nan)) then
   do k = 1, size(non_negative_or_nan)
      if (.not. get(non_negative_or_nan(k))) return
      if (any(.not. is_nan(v) .and. (.not. is_finite(v) .or. v < 0.0_dp))) then
         call fail(non_negative_or_nan(k), 'must contain non-negative finite values or NaN.')
         return
      end if
   end do
end if
if (rs) then
   est%n_assets = x%n_assets()
   est%asset_names = x%asset_names
end if
contains
   logical function get(name)
   character(len=*), intent(in) :: name
   integer :: j
   get = .false.
   j = x%field_index(trim(name))
   if (j == 0) then
      ierr = 1
      call raise_error(skf_value_error, 'Field "'//trim(name)//'" is missing.', stat)
      return
   end if
   if (x%fields(j)%kind == field_kind_3d .or. x%fields(j)%kind == field_kind_categorical) then
      ierr = 1
      call raise_error(skf_type_error, 'Field "'//trim(name)//'" must be a numeric 2D field.', &
         stat)
      return
   end if
   v = x%fields(j)%values
   get = .true.
   end function get
   subroutine fail(name, msg)
   character(len=*), intent(in) :: name, msg
   ierr = 1
   call raise_error(skf_value_error, 'Field "'//trim(name)//'" '//msg, stat)
   end subroutine fail
end subroutine validate_asset_panel

! ------------------------------------------------------------------------------------------
! parameter checks
! ------------------------------------------------------------------------------------------

!> error unless value is finite and positive; ierr is set to 1 on error
subroutine check_positive_real(value, name, ierr, stat)
real(kind=dp), intent(in) :: value
character(len=*), intent(in) :: name
integer, intent(inout) :: ierr
integer, intent(out), optional :: stat
if (ierr /= 0) return
if (.not. (is_finite(value) .and. value > 0.0_dp)) then
   ierr = 1
   call raise_error(skf_value_error, name//' must be a positive number', stat)
end if
end subroutine check_positive_real

subroutine check_non_negative_real(value, name, ierr, stat)
real(kind=dp), intent(in) :: value
character(len=*), intent(in) :: name
integer, intent(inout) :: ierr
integer, intent(out), optional :: stat
if (ierr /= 0) return
if (.not. (is_finite(value) .and. value >= 0.0_dp)) then
   ierr = 1
   call raise_error(skf_value_error, name//' must be a non-negative number', stat)
end if
end subroutine check_non_negative_real

subroutine check_positive_integer(value, name, ierr, stat)
integer, intent(in) :: value
character(len=*), intent(in) :: name
integer, intent(inout) :: ierr
integer, intent(out), optional :: stat
if (ierr /= 0) return
if (value < 1) then
   ierr = 1
   call raise_error(skf_value_error, name//' must be a positive integer (>= 1)', stat)
end if
end subroutine check_positive_integer

subroutine check_non_negative_integer(value, name, ierr, stat)
integer, intent(in) :: value
character(len=*), intent(in) :: name
integer, intent(inout) :: ierr
integer, intent(out), optional :: stat
if (ierr /= 0) return
if (value < 0) then
   ierr = 1
   call raise_error(skf_value_error, name//' must be a non-negative integer (>= 0)', stat)
end if
end subroutine check_non_negative_integer

subroutine check_unit_interval(value, name, ierr, stat)
real(kind=dp), intent(in) :: value
character(len=*), intent(in) :: name
integer, intent(inout) :: ierr
integer, intent(out), optional :: stat
if (ierr /= 0) return
if (.not. (is_finite(value) .and. value >= 0.0_dp .and. value <= 1.0_dp)) then
   ierr = 1
   call raise_error(skf_value_error, name//' must be a finite number between 0 and 1', stat)
end if
end subroutine check_unit_interval

!> minimum number of observations: min_periods if positive, max(1, ceil(half_life)) for None
!> (0); ierr is set on a negative min_periods
integer function resolve_min_periods(min_periods, half_life, ierr, stat) result(m)
integer, intent(in) :: min_periods
real(kind=dp), intent(in) :: half_life
integer, intent(inout) :: ierr
integer, intent(out), optional :: stat
m = 1
if (ierr /= 0) return
if (min_periods == 0) then
   m = max(1, ceiling(half_life))
else if (min_periods < 0) then
   ierr = 1
   call raise_error(skf_value_error, 'min_periods must be a positive integer (>= 1)', stat)
else
   m = min_periods
end if
end function resolve_min_periods

! ------------------------------------------------------------------------------------------
! _EWMean
! ------------------------------------------------------------------------------------------

subroutine ewm_init(self, n_assets, decay)
class(ew_mean), intent(inout) :: self
integer, intent(in) :: n_assets
real(kind=dp), intent(in) :: decay
self%decay = decay
if (allocated(self%n_observations)) deallocate (self%n_observations, self%weighted_sum)
allocate (self%n_observations(n_assets), self%weighted_sum(n_assets))
self%n_observations = 0
self%weighted_sum = 0.0_dp
end subroutine ewm_init

!> clear the history of the selected assets
subroutine ewm_reset(self, inactive_mask)
class(ew_mean), intent(inout) :: self
logical, intent(in) :: inactive_mask(:)
where (inactive_mask)
   self%weighted_sum = 0.0_dp
   self%n_observations = 0
end where
end subroutine ewm_reset

!> add one observation for the assets selected by valid_mask
subroutine ewm_update(self, values, valid_mask)
class(ew_mean), intent(inout) :: self
real(kind=dp), intent(in) :: values(:)
logical, intent(in) :: valid_mask(:)
where (valid_mask)
   self%weighted_sum = self%decay*self%weighted_sum + (1.0_dp - self%decay)*values
   self%n_observations = self%n_observations + 1
end where
end subroutine ewm_update

!> EWMA per asset (bias-corrected by default), NaN for assets below min_periods
function ewm_mean(self, min_periods, bias_correction) result(m)
class(ew_mean), intent(in) :: self
integer, intent(in), optional :: min_periods
logical, intent(in), optional :: bias_correction
real(kind=dp) :: m(size(self%weighted_sum))
integer :: mp, i
logical :: bc
mp = 1
if (present(min_periods)) mp = min_periods
bc = .true.
if (present(bias_correction)) bc = bias_correction
do i = 1, size(m)
   if (self%n_observations(i) >= mp) then
      if (bc) then
         m(i) = self%weighted_sum(i)/(1.0_dp - self%decay**self%n_observations(i))
      else
         m(i) = self%weighted_sum(i)
      end if
   else
      m(i) = nan()
   end if
end do
end function ewm_mean

! ------------------------------------------------------------------------------------------
! _EWMoments
! ------------------------------------------------------------------------------------------

subroutine ewmo_init(self, n_variables, n_assets, decay, squared_observation_weights)
class(ew_moments), intent(inout) :: self
integer, intent(in) :: n_variables, n_assets
real(kind=dp), intent(in) :: decay
logical, intent(in), optional :: squared_observation_weights
self%n_variables = n_variables
self%decay = decay
self%observation_weight = 1.0_dp - decay
if (present(squared_observation_weights)) then
   if (squared_observation_weights) then
      self%decay = self%decay**2
      self%observation_weight = self%observation_weight**2
   end if
end if
if (allocated(self%n_observations)) deallocate (self%n_observations, &
   self%observation_weight_sum, self%last_returns, self%mean_offset, &
   self%covariance_numerator)
allocate (self%n_observations(n_assets), self%observation_weight_sum(n_assets), &
   self%last_returns(n_variables, n_assets), self%mean_offset(n_variables, n_assets), &
   self%covariance_numerator(n_variables, n_variables, n_assets))
self%n_observations = 0
self%observation_weight_sum = 0.0_dp
self%last_returns = 0.0_dp
self%mean_offset = 0.0_dp
self%covariance_numerator = 0.0_dp
end subroutine ewmo_init

subroutine ewmo_reset(self, inactive_mask)
class(ew_moments), intent(inout) :: self
logical, intent(in) :: inactive_mask(:)
integer :: i
do i = 1, size(inactive_mask)
   if (inactive_mask(i) .and. self%n_observations(i) > 0) then
      self%n_observations(i) = 0
      self%observation_weight_sum(i) = 0.0_dp
      self%last_returns(:, i) = 0.0_dp
      self%mean_offset(:, i) = 0.0_dp
      self%covariance_numerator(:, :, i) = 0.0_dp
   end if
end do
end subroutine ewmo_reset

!> add one observation returns(n_variables, n_assets) for the assets selected by valid_mask
subroutine ewmo_update(self, returns, valid_mask)
class(ew_moments), intent(inout) :: self
real(kind=dp), intent(in) :: returns(:, :)
logical, intent(in) :: valid_mask(:)
real(kind=dp) :: old_weight_sum, weight_sum, fraction
real(kind=dp) :: delta(self%n_variables)
integer :: i, a, b
do i = 1, size(valid_mask)
   if (.not. valid_mask(i)) cycle
   old_weight_sum = self%decay*self%observation_weight_sum(i)
   weight_sum = old_weight_sum + self%observation_weight
   fraction = old_weight_sum/weight_sum
   delta = (returns(:, i) - self%last_returns(:, i)) - self%mean_offset(:, i)
   do b = 1, self%n_variables
      do a = 1, self%n_variables
         self%covariance_numerator(a, b, i) = self%decay*self%covariance_numerator(a, b, i) + &
            self%observation_weight*fraction*delta(a)*delta(b)
      end do
   end do
   self%mean_offset(:, i) = -fraction*delta
   self%last_returns(:, i) = returns(:, i)
   self%observation_weight_sum(i) = weight_sum
   self%n_observations(i) = self%n_observations(i) + 1
end do
end subroutine ewmo_update

! ------------------------------------------------------------------------------------------
! _EWRegression
! ------------------------------------------------------------------------------------------

subroutine ewr_init(self, n_assets, decay, include_macro_returns, estimate_beta_variance, stat)
class(ew_regression), intent(inout) :: self
integer, intent(in) :: n_assets
real(kind=dp), intent(in) :: decay
logical, intent(in), optional :: include_macro_returns, estimate_beta_variance
integer, intent(out), optional :: stat
if (present(stat)) stat = 0
self%include_macro_returns = .false.
self%estimate_beta_variance = .false.
if (present(include_macro_returns)) self%include_macro_returns = include_macro_returns
if (present(estimate_beta_variance)) self%estimate_beta_variance = estimate_beta_variance
if (self%include_macro_returns .and. self%estimate_beta_variance) then
   call raise_error(skf_value_error, &
      'Beta variance estimation requires include_macro_returns=False.', stat)
   return
end if
if (self%include_macro_returns) then
   call self%moments%init(3, n_assets, decay)
   if (allocated(self%constant_market)) deallocate (self%constant_market)
   allocate (self%constant_market(n_assets))
   self%constant_market = .true.
else
   call self%moments%init(2, n_assets, decay)
end if
if (self%estimate_beta_variance) call self%squared_weight_moments%init(1, n_assets, decay, &
   squared_observation_weights=.true.)
end subroutine ewr_init

subroutine ewr_reset(self, inactive_mask)
class(ew_regression), intent(inout) :: self
logical, intent(in) :: inactive_mask(:)
call self%moments%reset(inactive_mask)
if (self%include_macro_returns) then
   where (inactive_mask) self%constant_market = .true.
end if
if (self%estimate_beta_variance) call self%squared_weight_moments%reset(inactive_mask)
end subroutine ewr_reset

!> add one observation returns(n_variables, n_assets) (row 1 market, row 2 macro if any, last
!> row asset) for the assets selected by valid_mask
subroutine ewr_update(self, returns, valid_mask, stat)
class(ew_regression), intent(inout) :: self
real(kind=dp), intent(in) :: returns(:, :)
logical, intent(in) :: valid_mask(:)
integer, intent(out), optional :: stat
if (present(stat)) stat = 0
if (self%include_macro_returns) then
   self%constant_market = self%constant_market .and. (.not. valid_mask .or. &
      self%moments%n_observations == 0 .or. returns(1, :) == self%moments%last_returns(1, :))
end if
call self%moments%update(returns, valid_mask)
if (self%estimate_beta_variance) &
   call self%squared_weight_moments%update(returns(1:1, :), valid_mask)
if (.not. all(is_finite(self%moments%covariance_numerator))) &
   call raise_error(skf_value_error, &
   'Non-finite EW regression moments. Rescale the input returns.', stat)
end subroutine ewr_update

!> whether the market (variable 1) or macro (variable 2) returns vary beyond rounding noise
function ewr_has_variation(self, variable) result(ok)
class(ew_regression), intent(in) :: self
integer, intent(in) :: variable
logical :: ok(size(self%moments%n_observations))
real(kind=dp) :: mean
integer :: i
do i = 1, size(ok)
   mean = self%moments%last_returns(variable, i) + self%moments%mean_offset(variable, i)
   ok(i) = sqrt(self%moments%covariance_numerator(variable, variable, i)) > &
      sqrt(self%moments%observation_weight_sum(i))*(min_relative_spread*abs(mean))
end do
end function ewr_has_variation

!> market betas, or sensitivities to the macro returns after removing the market
!> (Frisch-Waugh); NaN with too few observations or too little variation
function ewr_beta(self, min_periods) result(res)
class(ew_regression), intent(in) :: self
integer, intent(in), optional :: min_periods
real(kind=dp), allocatable :: res(:)
logical, allocatable :: market_var(:), macro_var(:)
real(kind=dp) :: mvn, mcov, macvn, mmcov, maccov, market_scale, macro_scale, corr, &
   residual_fraction, market_component, residual_covariance, b
integer :: mp, i, nv, nobs
mp = 2
if (present(min_periods)) mp = min_periods
nv = self%moments%n_variables
allocate (res(size(self%moments%n_observations)))
res = nan()
market_var = self%has_sufficient_variation(1)
if (self%include_macro_returns) macro_var = self%has_sufficient_variation(2)
do i = 1, size(res)
   nobs = self%moments%n_observations(i)
   mvn = self%moments%covariance_numerator(1, 1, i)
   mcov = self%moments%covariance_numerator(1, nv, i)
   if (.not. self%include_macro_returns) then
      if (market_var(i) .and. nobs >= max(2, mp)) res(i) = mcov/mvn
   else
      macvn = self%moments%covariance_numerator(2, 2, i)
      mmcov = self%moments%covariance_numerator(1, 2, i)
      maccov = self%moments%covariance_numerator(2, nv, i)
      if (self%constant_market(i) .and. macro_var(i) .and. nobs >= max(2, mp)) then
         res(i) = maccov/macvn
      end if
      if (.not. self%constant_market(i) .and. market_var(i) .and. macro_var(i) .and. &
         nobs >= max(3, mp)) then
         market_scale = sqrt(mvn)
         macro_scale = sqrt(macvn)
         corr = (mmcov/market_scale)/macro_scale
         residual_fraction = (1.0_dp - abs(corr))*(1.0_dp + abs(corr))
         market_component = corr*(mcov/market_scale)
         residual_covariance = maccov/macro_scale - market_component
         b = (residual_covariance/residual_fraction)/macro_scale
         if (residual_fraction >= min_variance_ratio) res(i) = b
      end if
   end if
   if (.not. is_finite(res(i))) res(i) = nan()
end do
end function ewr_beta

!> sampling variance of each market beta (requires estimate_beta_variance)
function ewr_beta_variance(self, beta) result(variance)
class(ew_regression), intent(in) :: self
real(kind=dp), intent(in) :: beta(:)
real(kind=dp) :: variance(size(beta))
real(kind=dp) :: mvn, mcov, avn, leverage, relative_leverage, residual_fraction, ess, rss, &
   rounding, v, ows, sws
integer :: i
do i = 1, size(beta)
   mvn = self%moments%covariance_numerator(1, 1, i)
   mcov = self%moments%covariance_numerator(1, 2, i)
   avn = self%moments%covariance_numerator(2, 2, i)
   ows = self%moments%observation_weight_sum(i)
   sws = self%squared_weight_moments%observation_weight_sum(i)
   leverage = self%squared_weight_moments%covariance_numerator(1, 1, i) + sws* &
      (self%squared_weight_moments%mean_offset(1, i) - self%moments%mean_offset(1, i))**2
   relative_leverage = leverage/mvn
   residual_fraction = 1.0_dp - sws/ows**2 - relative_leverage/ows
   ess = beta(i)*mcov
   rss = avn - ess
   rounding = rounding_tol*(avn + abs(ess))
   if (rss < 0.0_dp .and. rss >= -rounding) rss = 0.0_dp
   v = rss/(ows*residual_fraction)*relative_leverage/mvn
   if (is_finite(beta(i)) .and. self%moments%n_observations(i) >= 3 .and. &
      residual_fraction > rounding_tol .and. rss >= 0.0_dp .and. is_finite(v) .and. &
      v >= 0.0_dp) then
      variance(i) = v
   else
      variance(i) = nan()
   end if
end do
end function ewr_beta_variance

! ------------------------------------------------------------------------------------------
! _ReturnAverager
! ------------------------------------------------------------------------------------------

subroutine ra_init(self, n_assets, n_variables, aggregation_period)
class(return_averager), intent(inout) :: self
integer, intent(in) :: n_assets, n_variables, aggregation_period
self%aggregation_period = aggregation_period
self%window_position = 0
if (allocated(self%n_observations)) deallocate (self%n_observations, self%last_returns, &
   self%mean_offset)
allocate (self%n_observations(n_assets), self%last_returns(n_variables, n_assets), &
   self%mean_offset(n_variables, n_assets))
self%n_observations = 0
self%last_returns = 0.0_dp
self%mean_offset = 0.0_dp
end subroutine ra_init

!> add one observation; ready is true every aggregation_period calls, with the window means
!> and the mask of the assets with at least one complete observation in the window
subroutine ra_update(self, returns, active_mask, means, valid_mask, ready, stat)
class(return_averager), intent(inout) :: self
real(kind=dp), intent(in) :: returns(:, :)
logical, intent(in) :: active_mask(:)
real(kind=dp), allocatable, intent(out) :: means(:, :)
logical, allocatable, intent(out) :: valid_mask(:)
logical, intent(out) :: ready
integer, intent(out), optional :: stat
real(kind=dp) :: fraction
integer :: i
if (present(stat)) stat = 0
allocate (valid_mask(size(active_mask)))
do i = 1, size(active_mask)
   valid_mask(i) = active_mask(i) .and. all(is_finite(returns(:, i)))
end do
if (self%aggregation_period == 1) then
   means = returns
   ready = .true.
   return
end if
ready = .false.
do i = 1, size(active_mask)
   if (.not. active_mask(i)) then
      self%n_observations(i) = 0
      self%last_returns(:, i) = 0.0_dp
      self%mean_offset(:, i) = 0.0_dp
   end if
   if (valid_mask(i)) then
      fraction = real(self%n_observations(i), dp)/real(self%n_observations(i) + 1, dp)
      self%mean_offset(:, i) = -fraction*((returns(:, i) - self%last_returns(:, i)) - &
         self%mean_offset(:, i))
      self%last_returns(:, i) = returns(:, i)
      self%n_observations(i) = self%n_observations(i) + 1
   end if
end do
if (.not. all(is_finite(self%mean_offset))) then
   call raise_error(skf_value_error, 'Non-finite aggregated returns. Rescale the input '// &
      'returns.', stat)
   return
end if
self%window_position = self%window_position + 1
if (self%window_position < self%aggregation_period) return
means = self%last_returns + self%mean_offset
valid_mask = self%n_observations > 0
self%n_observations = 0
self%last_returns = 0.0_dp
self%mean_offset = 0.0_dp
self%window_position = 0
ready = .true.
end subroutine ra_update

! ------------------------------------------------------------------------------------------
! _BaseRollingLogReturn
! ------------------------------------------------------------------------------------------

subroutine rlr_init(self, window, skip, n_assets)
class(rolling_log_return_state), intent(inout) :: self
integer, intent(in) :: window, skip, n_assets
self%window = window
self%skip = skip
self%buffer_length = skip + window
if (allocated(self%contrib_buffer)) deallocate (self%contrib_buffer, &
   self%active_mask_buffer, self%rolling_sum, self%active_count)
allocate (self%contrib_buffer(self%buffer_length, n_assets), &
   self%active_mask_buffer(self%buffer_length, n_assets), self%rolling_sum(n_assets), &
   self%active_count(n_assets))
self%contrib_buffer = 0.0_dp
self%active_mask_buffer = .false.
self%rolling_sum = 0.0_dp
self%active_count = 0
self%n_seen = 0
end subroutine rlr_init

!> rolling sums of the log returns over window observations ending skip observations before
!> each observation (NaN unless the asset is active over the whole window), multiplied by sign
!> and optionally exponentiated (expm1); NaN for inactive assets
function rlr_update(self, returns, active_mask, sign, exponentiate) result(res)
class(rolling_log_return_state), intent(inout) :: self
real(kind=dp), intent(in) :: returns(:, :)
logical, intent(in) :: active_mask(:, :)
real(kind=dp), intent(in) :: sign
logical, intent(in) :: exponentiate
real(kind=dp), allocatable :: res(:, :), contrib(:, :), csum(:, :)
integer, allocatable :: acsum(:, :)
integer :: n, na, first_valid, t, e, s, pos, entering, L, tail_start, idx
n = size(returns, 1)
na = size(returns, 2)
L = self%buffer_length
first_valid = self%skip + self%window - 1      ! 0-based
allocate (contrib(n, na), res(n, na))
contrib = merge(log1p(returns), 0.0_dp, .not. is_nan(returns))
res = nan()
if (self%n_seen == 0 .and. n > first_valid) then
   allocate (csum(0:n, na), acsum(0:n, na))
   csum(0, :) = 0.0_dp
   acsum(0, :) = 0
   do t = 1, n
      csum(t, :) = csum(t - 1, :) + contrib(t, :)
      acsum(t, :) = acsum(t - 1, :) + merge(1, 0, active_mask(t, :))
   end do
   do t = first_valid, n - 1
      e = t - self%skip + 1
      s = e - self%window
      where (acsum(e, :) - acsum(s, :) == self%window)
         res(t + 1, :) = transform(csum(e, :) - csum(s, :))
      end where
   end do
   tail_start = max(0, n - L)
   do idx = tail_start, n - 1
      self%contrib_buffer(mod(idx, L) + 1, :) = contrib(idx + 1, :)
      self%active_mask_buffer(mod(idx, L) + 1, :) = active_mask(idx + 1, :)
   end do
   s = n - self%skip - self%window
   e = n - self%skip
   self%rolling_sum = sum(contrib(s + 1:e, :), dim=1)
   self%active_count = count(active_mask(s + 1:e, :), dim=1)
   self%n_seen = n
else
   do t = 1, n
      pos = mod(self%n_seen, L) + 1
      if (self%n_seen >= first_valid) then
         if (self%n_seen == first_valid) then
            self%contrib_buffer(pos, :) = contrib(t, :)
            self%active_mask_buffer(pos, :) = active_mask(t, :)
            self%rolling_sum = sum(self%contrib_buffer(1:self%window, :), dim=1)
            self%active_count = count(self%active_mask_buffer(1:self%window, :), dim=1)
         else
            self%rolling_sum = self%rolling_sum - self%contrib_buffer(pos, :)
            self%active_count = self%active_count - merge(1, 0, self%active_mask_buffer(pos, :))
            self%contrib_buffer(pos, :) = contrib(t, :)
            self%active_mask_buffer(pos, :) = active_mask(t, :)
            entering = mod(self%n_seen - self%skip, L) + 1
            self%rolling_sum = self%rolling_sum + self%contrib_buffer(entering, :)
            self%active_count = self%active_count + &
               merge(1, 0, self%active_mask_buffer(entering, :))
         end if
         where (self%active_count == self%window) res(t, :) = transform(self%rolling_sum)
      else
         self%contrib_buffer(pos, :) = contrib(t, :)
         self%active_mask_buffer(pos, :) = active_mask(t, :)
      end if
      self%n_seen = self%n_seen + 1
   end do
end if
where (.not. active_mask) res = nan()
contains
   elemental real(kind=dp) function transform(rolling_sum)
   real(kind=dp), intent(in) :: rolling_sum
   transform = sign*rolling_sum
   if (exponentiate) transform = expm1(transform)
   end function transform
end function rlr_update

end module skf_descriptor_base

!> Translation of the risk descriptors of skfolio/descriptor: _volatility (EWVolatility,
!> EWDownsideVolatility, EWResidualVolatility, EWResidualDownsideVolatility and their bases
!> _BaseEWVolatility, _BaseEWResidualVolatility), _sensitivity (EWMarketBeta,
!> EWMacroSensitivity) and _downside_risk (EWDownsideBeta). All are online. The market return
!> is the market-cap-weighted return of the estimation universe (skfolio _market_returns).
!>
!> Differences from skfolio: min_periods = 0 stands for None; the deprecated eps parameter is
!> not translated; EWMarketBeta's shrinkage_group is '' for None; EWMacroSensitivity's
!> reference_returns (a fit parameter in skfolio) is a component set before each call, or
!> passed to fit_transform_reference / partial_fit_transform_reference.
module skf_descriptors_risk
use skf_kinds, only: dp, nan, is_nan, is_finite, raise_error, skf_value_error
use skf_stats, only: market_returns
use skf_asset_panel, only: asset_panel, field_kind_categorical, missing_category_code
use skf_moments_base, only: half_life_to_decay_factor
use skf_descriptor_base, only: base_descriptor, validate_asset_panel, name_len, ew_mean, &
   ew_regression, return_averager, resolve_min_periods, check_positive_real, &
   check_positive_integer
implicit none
private
public :: ew_volatility, ew_downside_volatility, ew_residual_volatility, &
   ew_residual_downside_volatility, ew_market_beta, ew_macro_sensitivity, ew_downside_beta

integer, parameter :: min_beta_observations = 10

!> square root of the bias-corrected EWMA of squared returns (skfolio EWVolatility)
type, extends(base_descriptor) :: ew_volatility
   real(kind=dp) :: half_life = 40.0_dp
   integer :: min_periods = 0
   real(kind=dp), allocatable :: volatility(:)  !< last row (skfolio volatility_)
   type(ew_mean), private :: variance
   integer, private :: min_periods_used = 1
contains
   procedure :: partial_fit_transform => ew_volatility_transform
end type ew_volatility

!> square root of the bias-corrected EWMA of min(r - min_acceptable_return, 0)^2 (skfolio
!> EWDownsideVolatility)
type, extends(base_descriptor) :: ew_downside_volatility
   real(kind=dp) :: half_life = 40.0_dp
   real(kind=dp) :: min_acceptable_return = 0.0_dp
   integer :: min_periods = 0
   real(kind=dp), allocatable :: volatility(:)  !< last row (skfolio volatility_)
   type(ew_mean), private :: variance
   integer, private :: min_periods_used = 1
contains
   procedure :: partial_fit_transform => ew_downside_volatility_transform
end type ew_downside_volatility

!> EW volatility of the residuals of an EW market regression (skfolio EWResidualVolatility)
type, extends(base_descriptor) :: ew_residual_volatility
   real(kind=dp) :: half_life = 40.0_dp
   real(kind=dp) :: beta_half_life = 60.0_dp
   integer :: min_periods = 0   !< 0: max(1, ceil(max(half_life, beta_half_life)))
   real(kind=dp), allocatable :: residual_volatility(:)  !< last row
   type(ew_regression), private :: regression
   type(ew_mean), private :: variance
   integer, private :: min_periods_used = 1
contains
   procedure :: partial_fit_transform => ew_residual_volatility_transform
end type ew_residual_volatility

!> EW downside volatility of the market-regression residuals (skfolio
!> EWResidualDownsideVolatility)
type, extends(base_descriptor) :: ew_residual_downside_volatility
   real(kind=dp) :: half_life = 40.0_dp
   real(kind=dp) :: beta_half_life = 60.0_dp
   real(kind=dp) :: min_acceptable_return = 0.0_dp
   integer :: min_periods = 0
   real(kind=dp), allocatable :: residual_volatility(:)  !< last row
   type(ew_regression), private :: regression
   type(ew_mean), private :: variance
   integer, private :: min_periods_used = 1
contains
   procedure :: partial_fit_transform => ew_residual_downside_volatility_transform
end type ew_residual_downside_volatility

!> exponentially weighted market beta, optionally on returns averaged over aggregation_period
!> observations and shrunk toward market-cap-weighted group means (skfolio EWMarketBeta)
type, extends(base_descriptor) :: ew_market_beta
   real(kind=dp) :: half_life = 60.0_dp
   integer :: aggregation_period = 1
   integer :: min_periods = 0
   character(len=name_len) :: shrinkage_group = ''  !< categorical field; '' = None
   integer :: min_group_size = 5
   real(kind=dp) :: shrinkage_bounds(2) = [0.0_dp, 1.0_dp]
   real(kind=dp), allocatable :: market_beta(:)  !< last row (skfolio market_beta_)
   type(ew_regression), private :: regression
   type(return_averager), private :: averager
   real(kind=dp), allocatable, private :: betas(:)
   integer, private :: min_periods_used = 1
   logical, private :: shrinkage_enabled = .false.
contains
   procedure :: partial_fit_transform => ew_market_beta_transform
   procedure, private :: apply_shrinkage
end type ew_market_beta

!> exponentially weighted sensitivity to reference (macro) returns after removing the market
!> (skfolio EWMacroSensitivity)
type, extends(base_descriptor) :: ew_macro_sensitivity
   real(kind=dp) :: half_life = 60.0_dp
   integer :: aggregation_period = 1
   integer :: min_periods = 0
   real(kind=dp), allocatable :: reference_returns(:)  !< (n_observations) of the next call
   real(kind=dp), allocatable :: macro_sensitivity(:)  !< last row
   type(ew_regression), private :: regression
   type(return_averager), private :: averager
   real(kind=dp), allocatable, private :: ref_betas(:)
   integer, private :: min_periods_used = 1
contains
   procedure :: partial_fit_transform => ew_macro_transform
   procedure :: fit_transform_reference => ew_macro_fit_transform_reference
   procedure :: partial_fit_transform_reference => ew_macro_partial_fit_transform_reference
end type ew_macro_sensitivity

!> exponentially weighted downside beta: EW co-lower-partial moment of the asset and market
!> returns over the EW lower partial variance of the market (skfolio EWDownsideBeta)
type, extends(base_descriptor) :: ew_downside_beta
   real(kind=dp) :: half_life = 60.0_dp
   real(kind=dp) :: min_acceptable_return = 0.0_dp
   integer :: min_periods = 0
   real(kind=dp), allocatable :: downside_beta(:)  !< last row (skfolio downside_beta_)
   real(kind=dp), private :: decay = 0.0_dp
   integer, private :: min_periods_used = 1
   real(kind=dp), allocatable, private :: var_down_market(:), cov_down(:)
   integer, allocatable, private :: n_valid_assets(:)
contains
   procedure :: partial_fit_transform => ew_downside_beta_transform
end type ew_downside_beta

contains

! ------------------------------------------------------------------------------------------
! volatility
! ------------------------------------------------------------------------------------------

function ew_volatility_transform(self, x, stat) result(y)
class(ew_volatility), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
y = ew_vol(self, self%variance, self%half_life, self%min_periods, self%min_periods_used, &
   .false., 0.0_dp, x, stat)
if (allocated(y)) self%volatility = y(size(y, 1), :)
end function ew_volatility_transform

function ew_downside_volatility_transform(self, x, stat) result(y)
class(ew_downside_volatility), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
y = ew_vol(self, self%variance, self%half_life, self%min_periods, self%min_periods_used, &
   .true., self%min_acceptable_return, x, stat)
if (allocated(y)) self%volatility = y(size(y, 1), :)
end function ew_downside_volatility_transform

!> skfolio _BaseEWVolatility
function ew_vol(self, variance, half_life, min_periods, min_periods_used, downside, mar, x, &
   stat) result(y)
class(base_descriptor), intent(inout) :: self
type(ew_mean), intent(inout) :: variance
real(kind=dp), intent(in) :: half_life, mar
integer, intent(in) :: min_periods
integer, intent(inout) :: min_periods_used
logical, intent(in) :: downside
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :), returns(:, :), contribution(:)
integer :: ierr, t
call validate_asset_panel(self, x, ierr, stat, required=[character(len=name_len) :: 'returns'], &
   finite_or_nan=[character(len=name_len) :: 'returns'], reset=.not. self%fitted)
if (ierr /= 0) return
if (.not. self%fitted) then
   call check_positive_real(half_life, 'half_life', ierr, stat)
   min_periods_used = resolve_min_periods(min_periods, half_life, ierr, stat)
   if (ierr /= 0) return
   call variance%init(x%n_assets(), half_life_to_decay_factor(half_life))
end if
returns = x%get_values('returns')
allocate (y(size(returns, 1), size(returns, 2)))
do t = 1, size(returns, 1)
   call variance%reset(.not. x%active_mask(t, :))
   if (downside) then
      contribution = min(returns(t, :) - mar, 0.0_dp)
   else
      contribution = returns(t, :)
   end if
   call variance%update(contribution**2, x%active_mask(t, :) .and. is_finite(returns(t, :)))
   y(t, :) = sqrt(variance%mean(min_periods_used))
end do
self%fitted = .true.
end function ew_vol

function ew_residual_volatility_transform(self, x, stat) result(y)
class(ew_residual_volatility), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
y = ew_residual_vol(self, self%regression, self%variance, self%half_life, &
   self%beta_half_life, self%min_periods, self%min_periods_used, .false., 0.0_dp, x, stat)
if (allocated(y)) self%residual_volatility = y(size(y, 1), :)
end function ew_residual_volatility_transform

function ew_residual_downside_volatility_transform(self, x, stat) result(y)
class(ew_residual_downside_volatility), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
y = ew_residual_vol(self, self%regression, self%variance, self%half_life, &
   self%beta_half_life, self%min_periods, self%min_periods_used, .true., &
   self%min_acceptable_return, x, stat)
if (allocated(y)) self%residual_volatility = y(size(y, 1), :)
end function ew_residual_downside_volatility_transform

!> skfolio _BaseEWResidualVolatility
function ew_residual_vol(self, regression, variance, half_life, beta_half_life, min_periods, &
   min_periods_used, downside, mar, x, stat) result(y)
class(base_descriptor), intent(inout) :: self
type(ew_regression), intent(inout) :: regression
type(ew_mean), intent(inout) :: variance
real(kind=dp), intent(in) :: half_life, beta_half_life, mar
integer, intent(in) :: min_periods
integer, intent(inout) :: min_periods_used
logical, intent(in) :: downside
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :), returns(:, :), market(:), beta(:), residual(:), r2(:, :)
logical, allocatable :: valid(:), has_beta(:)
integer :: ierr, t, na
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'returns', 'market_cap'], &
   finite_or_nan=[character(len=name_len) :: 'returns'], &
   finite_when_active=[character(len=name_len) :: 'market_cap'], reset=.not. self%fitted)
if (ierr /= 0) return
na = x%n_assets()
if (.not. self%fitted) then
   call check_positive_real(half_life, 'half_life', ierr, stat)
   call check_positive_real(beta_half_life, 'beta_half_life', ierr, stat)
   min_periods_used = resolve_min_periods(min_periods, max(half_life, beta_half_life), ierr, &
      stat)
   if (ierr /= 0) return
   call regression%init(na, half_life_to_decay_factor(beta_half_life))
   call variance%init(na, half_life_to_decay_factor(half_life))
end if
returns = x%get_values('returns')
market = market_returns(returns, x%get_values('market_cap'), x%estimation_mask, ierr)
if (ierr /= 0) then
   call raise_error(ierr, 'Market return is undefined because no estimable asset has '// &
      'finite returns and finite positive total weight', stat)
   return
end if
allocate (y(size(returns, 1), na), r2(2, na))
do t = 1, size(returns, 1)
   call regression%reset(.not. x%active_mask(t, :))
   call variance%reset(.not. x%active_mask(t, :))
   valid = x%active_mask(t, :) .and. is_finite(returns(t, :))
   r2(1, :) = market(t)
   r2(2, :) = returns(t, :)
   call regression%update(r2, valid, ierr)
   if (ierr /= 0) then
      call raise_error(ierr, 'Non-finite EW regression moments. Rescale the input returns.', &
         stat)
      return
   end if
   beta = regression%beta(min_beta_observations)
   has_beta = is_finite(beta)
   residual = returns(t, :) - beta*market(t)
   if (downside) residual = min(residual - mar, 0.0_dp)
   call variance%update(residual**2, valid .and. has_beta)
   if (.not. all(is_finite(variance%weighted_sum))) then
      call raise_error(skf_value_error, &
         'Non-finite EW residual moments. Rescale the input returns.', stat)
      return
   end if
   y(t, :) = sqrt(variance%mean(min_periods_used))
   where (.not. has_beta) y(t, :) = nan()
end do
self%fitted = .true.
end function ew_residual_vol

! ------------------------------------------------------------------------------------------
! sensitivity
! ------------------------------------------------------------------------------------------

function ew_market_beta_transform(self, x, stat) result(y)
class(ew_market_beta), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :), returns(:, :), caps(:, :), market(:), r2(:, :), &
   means(:, :)
integer, allocatable :: groups(:, :)
logical, allocatable :: valid(:)
logical :: shrink, ready
integer :: ierr, t, na, k
shrink = len_trim(self%shrinkage_group) > 0
if (shrink) then
   call validate_asset_panel(self, x, ierr, stat, &
      required=[character(len=name_len) :: 'returns', 'market_cap', self%shrinkage_group], &
      finite_or_nan=[character(len=name_len) :: 'returns'], &
      finite_when_active=[character(len=name_len) :: 'market_cap'], reset=.not. self%fitted)
else
   call validate_asset_panel(self, x, ierr, stat, &
      required=[character(len=name_len) :: 'returns', 'market_cap'], &
      finite_or_nan=[character(len=name_len) :: 'returns'], &
      finite_when_active=[character(len=name_len) :: 'market_cap'], reset=.not. self%fitted)
end if
if (ierr /= 0) return
na = x%n_assets()
if (.not. self%fitted) then
   call check_positive_real(self%half_life, 'half_life', ierr, stat)
   call check_positive_integer(self%aggregation_period, 'aggregation_period', ierr, stat)
   call check_positive_integer(self%min_group_size, 'min_group_size', ierr, stat)
   if (ierr /= 0) return
   if (self%shrinkage_bounds(1) < 0.0_dp .or. self%shrinkage_bounds(2) > 1.0_dp .or. &
      self%shrinkage_bounds(1) > self%shrinkage_bounds(2)) then
      call raise_error(skf_value_error, 'shrinkage_bounds must be (w_min, w_max) with '// &
         '0 <= w_min <= w_max <= 1', stat)
      return
   end if
   self%min_periods_used = resolve_min_periods(self%min_periods, self%half_life, ierr, stat)
   if (ierr /= 0) return
   self%shrinkage_enabled = shrink
   call self%regression%init(na, half_life_to_decay_factor(self%half_life), &
      estimate_beta_variance=shrink)
   self%betas = [(nan(), k=1, na)]
   call self%averager%init(na, 2, self%aggregation_period)
end if
returns = x%get_values('returns')
caps = x%get_values('market_cap')
market = market_returns(returns, caps, x%estimation_mask, ierr)
if (ierr /= 0) then
   call raise_error(ierr, 'Market return is undefined because no estimable asset has '// &
      'finite returns and finite positive total weight', stat)
   return
end if
if (self%shrinkage_enabled) then
   k = x%field_index(trim(self%shrinkage_group))
   if (x%fields(k)%kind /= field_kind_categorical) then
      call raise_error(skf_value_error, 'Field '''//trim(self%shrinkage_group)// &
         ''' must be a CategoricalField.', stat)
      return
   end if
   groups = x%fields(k)%codes
end if
allocate (y(size(returns, 1), na), r2(2, na))
do t = 1, size(returns, 1)
   call self%regression%reset(.not. x%active_mask(t, :))
   where (.not. x%active_mask(t, :)) self%betas = nan()
   r2(1, :) = market(t)
   r2(2, :) = returns(t, :)
   call self%averager%update(r2, x%active_mask(t, :), means, valid, ready, ierr)
   if (ierr == 0 .and. ready) then
      call self%regression%update(means, valid, ierr)
      self%betas = self%regression%beta(self%min_periods_used)
      if (self%shrinkage_enabled) self%betas = self%apply_shrinkage(self%betas, groups(t, :), &
         caps(t, :))
   end if
   if (ierr /= 0) then
      call raise_error(ierr, 'Non-finite EW regression moments. Rescale the input returns.', &
         stat)
      return
   end if
   y(t, :) = self%betas
end do
self%market_beta = y(size(y, 1), :)
self%fitted = .true.
end function ew_market_beta_transform

!> empirical-Bayes shrinkage of the raw betas toward market-cap-weighted group means
function apply_shrinkage(self, raw_betas, group_labels, market_cap) result(shrunk)
class(ew_market_beta), intent(in) :: self
real(kind=dp), intent(in) :: raw_betas(:), market_cap(:)
integer, intent(in) :: group_labels(:)
real(kind=dp) :: shrunk(size(raw_betas))
real(kind=dp), allocatable :: error_variance(:), w(:)
logical, allocatable :: shrinkable(:), valid(:), gmask(:), done(:)
real(kind=dp) :: global_mean, global_prior, group_mean, group_prior
integer :: i, g, group_size
shrunk = raw_betas
error_variance = self%regression%beta_variance(raw_betas)
shrinkable = is_finite(raw_betas) .and. group_labels /= missing_category_code .and. &
   is_finite(market_cap) .and. market_cap > 0.0_dp
valid = shrinkable .and. is_finite(error_variance)
where (shrinkable .and. .not. valid) shrunk = nan()
if (.not. any(valid)) return
call moments(valid, global_mean, global_prior)
allocate (done(size(raw_betas)))
done = .false.
do i = 1, size(raw_betas)
   if (.not. valid(i) .or. done(i)) cycle
   g = group_labels(i)
   gmask = valid .and. group_labels == g
   done = done .or. gmask
   group_size = count(gmask)
   if (group_size < self%min_group_size) then
      group_mean = global_mean
      group_prior = global_prior
   else
      call moments(gmask, group_mean, group_prior)
   end if
   if (group_prior > 0.0_dp) then
      w = group_prior/(group_prior + error_variance)
   else
      allocate (w(size(raw_betas)))
      w = 0.0_dp
   end if
   w = min(max(w, self%shrinkage_bounds(1)), self%shrinkage_bounds(2))
   where (gmask) shrunk = w*raw_betas + (1.0_dp - w)*group_mean
   deallocate (w)
end do
contains
   subroutine moments(mask, mean, prior)
   logical, intent(in) :: mask(:)
   real(kind=dp), intent(out) :: mean, prior
   real(kind=dp) :: sw, observed
   sw = sum(market_cap, mask=mask)
   mean = sum(market_cap*raw_betas, mask=mask)/sw
   observed = sum(market_cap*(raw_betas - mean)**2, mask=mask)/sw
   prior = max(observed - sum(error_variance, mask=mask)/count(mask), 0.0_dp)
   end subroutine moments
end function apply_shrinkage

function ew_macro_fit_transform_reference(self, x, reference_returns, stat) result(y)
class(ew_macro_sensitivity), intent(inout) :: self
type(asset_panel), intent(in) :: x
real(kind=dp), intent(in) :: reference_returns(:)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
self%reference_returns = reference_returns
y = self%fit_transform(x, stat)
end function ew_macro_fit_transform_reference

function ew_macro_partial_fit_transform_reference(self, x, reference_returns, stat) result(y)
class(ew_macro_sensitivity), intent(inout) :: self
type(asset_panel), intent(in) :: x
real(kind=dp), intent(in) :: reference_returns(:)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
self%reference_returns = reference_returns
y = self%partial_fit_transform(x, stat)
end function ew_macro_partial_fit_transform_reference

function ew_macro_transform(self, x, stat) result(y)
class(ew_macro_sensitivity), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :), returns(:, :), market(:), r3(:, :), means(:, :)
logical, allocatable :: valid(:)
logical :: ready
integer :: ierr, t, na, n, k
if (.not. allocated(self%reference_returns)) then
   call raise_error(skf_value_error, 'reference_returns must be provided', stat)
   return
end if
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'returns', 'market_cap'], &
   finite_or_nan=[character(len=name_len) :: 'returns'], &
   finite_when_active=[character(len=name_len) :: 'market_cap'], reset=.not. self%fitted)
if (ierr /= 0) return
na = x%n_assets()
n = x%n_observations()
if (.not. self%fitted) then
   call check_positive_real(self%half_life, 'half_life', ierr, stat)
   call check_positive_integer(self%aggregation_period, 'aggregation_period', ierr, stat)
   self%min_periods_used = resolve_min_periods(self%min_periods, self%half_life, ierr, stat)
   if (ierr /= 0) return
   call self%regression%init(na, half_life_to_decay_factor(self%half_life), &
      include_macro_returns=.true.)
   self%ref_betas = [(nan(), k=1, na)]
   call self%averager%init(na, 3, self%aggregation_period)
end if
if (size(self%reference_returns) /= n) then
   call raise_error(skf_value_error, 'reference_returns length must match n_observations', &
      stat)
   return
end if
if (any(.not. is_nan(self%reference_returns) .and. .not. is_finite(self%reference_returns))) &
   then
   call raise_error(skf_value_error, 'reference_returns contains infinite values.', stat)
   return
end if
returns = x%get_values('returns')
market = market_returns(returns, x%get_values('market_cap'), x%estimation_mask, ierr)
if (ierr /= 0) then
   call raise_error(ierr, 'Market return is undefined because no estimable asset has '// &
      'finite returns and finite positive total weight', stat)
   return
end if
allocate (y(n, na), r3(3, na))
do t = 1, n
   call self%regression%reset(.not. x%active_mask(t, :))
   where (.not. x%active_mask(t, :)) self%ref_betas = nan()
   r3(1, :) = market(t)
   r3(2, :) = self%reference_returns(t)
   r3(3, :) = returns(t, :)
   call self%averager%update(r3, x%active_mask(t, :), means, valid, ready, ierr)
   if (ierr == 0 .and. ready) then
      call self%regression%update(means, valid, ierr)
      self%ref_betas = self%regression%beta(self%min_periods_used)
   end if
   if (ierr /= 0) then
      call raise_error(ierr, 'Non-finite EW regression moments. Rescale the input returns.', &
         stat)
      return
   end if
   y(t, :) = self%ref_betas
end do
self%macro_sensitivity = y(n, :)
self%fitted = .true.
end function ew_macro_transform

! ------------------------------------------------------------------------------------------
! downside beta
! ------------------------------------------------------------------------------------------

function ew_downside_beta_transform(self, x, stat) result(y)
class(ew_downside_beta), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :), returns(:, :), market(:)
logical, allocatable :: valid(:), active(:)
real(kind=dp) :: down_market, down_asset
integer :: ierr, t, na, i
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'returns', 'market_cap'], &
   finite_or_nan=[character(len=name_len) :: 'returns'], &
   finite_when_active=[character(len=name_len) :: 'market_cap'], reset=.not. self%fitted)
if (ierr /= 0) return
na = x%n_assets()
if (.not. self%fitted) then
   call check_positive_real(self%half_life, 'half_life', ierr, stat)
   self%min_periods_used = resolve_min_periods(self%min_periods, self%half_life, ierr, stat)
   if (ierr /= 0) return
   self%decay = half_life_to_decay_factor(self%half_life)
   if (allocated(self%var_down_market)) deallocate (self%var_down_market, self%cov_down, &
      self%n_valid_assets)
   allocate (self%var_down_market(na), self%cov_down(na), self%n_valid_assets(na))
   self%var_down_market = 0.0_dp
   self%cov_down = 0.0_dp
   self%n_valid_assets = 0
end if
returns = x%get_values('returns')
market = market_returns(returns, x%get_values('market_cap'), x%estimation_mask, ierr)
if (ierr /= 0) then
   call raise_error(ierr, 'Market return is undefined because no estimable asset has '// &
      'finite returns and finite positive total weight', stat)
   return
end if
allocate (y(size(returns, 1), na))
y = nan()
do t = 1, size(returns, 1)
   active = x%active_mask(t, :)
   where (.not. active)
      self%var_down_market = 0.0_dp
      self%cov_down = 0.0_dp
      self%n_valid_assets = 0
   end where
   valid = active .and. is_finite(returns(t, :))
   down_market = min(market(t) - self%min_acceptable_return, 0.0_dp)
   do i = 1, na
      if (.not. valid(i)) cycle
      down_asset = min(returns(t, i) - self%min_acceptable_return, 0.0_dp)
      self%var_down_market(i) = self%decay*self%var_down_market(i) + &
         (1.0_dp - self%decay)*down_market**2
      self%cov_down(i) = self%decay*self%cov_down(i) + &
         (1.0_dp - self%decay)*down_asset*down_market
      self%n_valid_assets(i) = self%n_valid_assets(i) + 1
   end do
   if (.not. (all(is_finite(self%var_down_market)) .and. all(is_finite(self%cov_down)))) then
      call raise_error(skf_value_error, &
         'Non-finite EW downside moments. Rescale the input returns.', stat)
      return
   end if
   do i = 1, na
      if (self%n_valid_assets(i) >= self%min_periods_used .and. &
         self%var_down_market(i) > 0.0_dp) then
         y(t, i) = self%cov_down(i)/self%var_down_market(i)
         if (.not. is_finite(y(t, i))) y(t, i) = nan()
      end if
   end do
end do
self%downside_beta = y(size(y, 1), :)
self%fitted = .true.
end function ew_downside_beta_transform

end module skf_descriptors_risk

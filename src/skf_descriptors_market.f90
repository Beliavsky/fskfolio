!> Translation of the price- and volume-based descriptors of skfolio/descriptor: _momentum
!> (EWMomentum, RollingMomentum), _reversal (Reversal), _lottery_demand (MaxReturn),
!> _liquidity (EWShareTurnover, EWAmihudIlliquidity) and _short_interest/_days_to_cover.py
!> (DaysToCover). All are online: partial_fit_transform continues from the state left by the
!> previous call and fit_transform starts from a clean state.
!>
!> Differences from skfolio: min_periods = 0 stands for None (the default
!> max(1, ceil(half_life))).
module skf_descriptors_market
use skf_kinds, only: dp, nan, neg_inf, is_nan, is_finite, raise_error, skf_value_error
use skf_stats, only: safe_divide
use skf_special, only: log1p, expm1
use skf_asset_panel, only: asset_panel
use skf_moments_base, only: half_life_to_decay_factor
use skf_descriptor_base, only: base_descriptor, validate_asset_panel, name_len, ew_mean, &
   rolling_log_return_state, resolve_min_periods, check_positive_real, &
   check_positive_integer, check_non_negative_integer
use skf_factor_tools, only: update_buffer
implicit none
private
public :: ew_momentum, rolling_momentum, reversal, max_return, ew_share_turnover, &
   ew_amihud_illiquidity, days_to_cover

!> exponentially weighted mean of the log returns delayed by skip observations, without bias
!> correction (skfolio EWMomentum); exponentiate gives exp(.) - 1
type, extends(base_descriptor) :: ew_momentum
   real(kind=dp) :: half_life = 87.0_dp
   integer :: skip = 21
   integer :: min_periods = 0                !< 0: max(1, ceil(half_life))
   logical :: exponentiate = .false.
   real(kind=dp), allocatable :: momentum(:)  !< last row (skfolio momentum_)
   real(kind=dp) :: decay = 0.0_dp            !< skfolio decay_
   integer :: min_periods_used = 1            !< skfolio min_periods_
   type(ew_mean), private :: mean
   real(kind=dp), allocatable, private :: skip_buffer(:, :)
   integer, private :: skip_write_idx = 0
   logical, allocatable, private :: previous_active_mask(:)
contains
   procedure :: partial_fit_transform => ew_momentum_transform
end type ew_momentum

!> sum of the log returns over window observations ending skip observations before each
!> observation (skfolio RollingMomentum)
type, extends(base_descriptor) :: rolling_momentum
   integer :: window = 252
   integer :: skip = 21
   logical :: exponentiate = .false.
   real(kind=dp), allocatable :: momentum(:)  !< last row (skfolio momentum_)
   type(rolling_log_return_state), private :: state
contains
   procedure :: partial_fit_transform => rolling_momentum_transform
end type rolling_momentum

!> minus the sum of the log returns over the last window observations (skfolio Reversal)
type, extends(base_descriptor) :: reversal
   integer :: window = 21
   real(kind=dp), allocatable :: reversal(:)  !< last row (skfolio reversal_)
   type(rolling_log_return_state), private :: state
contains
   procedure :: partial_fit_transform => reversal_transform
end type reversal

!> maximum return over the last window observations, NaN unless the asset is active over the
!> whole window (skfolio MaxReturn)
type, extends(base_descriptor) :: max_return
   integer :: window = 21
   real(kind=dp), allocatable :: max_return(:)  !< last row (skfolio max_return_)
   real(kind=dp), allocatable, private :: returns_buffer(:, :)
   logical, allocatable, private :: active_mask_buffer(:, :)
contains
   procedure :: partial_fit_transform => max_return_transform
end type max_return

!> bias-corrected EWMA of adj_volume / adj_shares_outstanding (skfolio EWShareTurnover)
type, extends(base_descriptor) :: ew_share_turnover
   real(kind=dp) :: half_life = 21.0_dp
   integer :: min_periods = 0
   real(kind=dp), allocatable :: turnover(:)  !< last row (skfolio turnover_)
   type(ew_mean), private :: mean
   integer, private :: min_periods_used = 1
contains
   procedure :: partial_fit_transform => ew_share_turnover_transform
end type ew_share_turnover

!> bias-corrected EWMA of |returns| / (adj_close * adj_volume) (skfolio EWAmihudIlliquidity)
type, extends(base_descriptor) :: ew_amihud_illiquidity
   real(kind=dp) :: half_life = 63.0_dp
   integer :: min_periods = 0
   real(kind=dp), allocatable :: illiquidity(:)  !< last row (skfolio illiquidity_)
   type(ew_mean), private :: mean
   integer, private :: min_periods_used = 1
contains
   procedure :: partial_fit_transform => ew_amihud_transform
end type ew_amihud_illiquidity

!> short_interest / EWMA of the positive adj_volume (skfolio DaysToCover)
type, extends(base_descriptor) :: days_to_cover
   real(kind=dp) :: half_life = 21.0_dp
   integer :: min_periods = 0
   real(kind=dp), allocatable :: days_to_cover(:)  !< last row (skfolio days_to_cover_)
   type(ew_mean), private :: mean
   integer, private :: min_periods_used = 1
contains
   procedure :: partial_fit_transform => days_to_cover_transform
end type days_to_cover

contains

!> error if a return is <= -1 (log returns)
subroutine check_log_returns(returns, name, ierr, stat)
real(kind=dp), intent(in) :: returns(:, :)
character(len=*), intent(in) :: name
integer, intent(inout) :: ierr
integer, intent(out), optional :: stat
if (any(.not. is_nan(returns) .and. returns <= -1.0_dp)) then
   ierr = 1
   call raise_error(skf_value_error, 'Field "returns" contains values less than or equal '// &
      'to -1. '//name//' requires returns greater than -1 because it uses log returns.', stat)
end if
end subroutine check_log_returns

! ------------------------------------------------------------------------------------------
! momentum and reversal
! ------------------------------------------------------------------------------------------

function ew_momentum_transform(self, x, stat) result(y)
class(ew_momentum), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :), returns(:, :), log_returns(:, :), delayed(:)
logical, allocatable :: active(:)
integer :: ierr, n, na, t
call validate_asset_panel(self, x, ierr, stat, required=[character(len=name_len) :: 'returns'], &
   finite_or_nan=[character(len=name_len) :: 'returns'], reset=.not. self%fitted)
if (ierr /= 0) return
na = x%n_assets()
if (.not. self%fitted) then
   call check_positive_real(self%half_life, 'half_life', ierr, stat)
   call check_non_negative_integer(self%skip, 'skip', ierr, stat)
   self%min_periods_used = resolve_min_periods(self%min_periods, self%half_life, ierr, stat)
   if (ierr /= 0) return
   self%decay = half_life_to_decay_factor(self%half_life)
   call self%mean%init(na, self%decay)
   if (self%skip > 0) then
      if (allocated(self%skip_buffer)) deallocate (self%skip_buffer, self%previous_active_mask)
      allocate (self%skip_buffer(self%skip, na), self%previous_active_mask(na))
      self%skip_buffer = nan()
      self%skip_write_idx = 0
      self%previous_active_mask = .false.
   end if
end if
returns = x%get_values('returns')
call check_log_returns(returns, 'EWMomentum', ierr, stat)
if (ierr /= 0) return
n = size(returns, 1)
log_returns = log1p(returns)
allocate (y(n, na), delayed(na))
do t = 1, n
   active = x%active_mask(t, :)
   call self%mean%reset(.not. active)
   if (self%skip > 0) then
      if (any(self%previous_active_mask .and. .not. active)) then
         call clear_columns(self%skip_buffer, self%previous_active_mask .and. .not. active)
      end if
      self%previous_active_mask = active
      delayed = self%skip_buffer(self%skip_write_idx + 1, :)
      self%skip_buffer(self%skip_write_idx + 1, :) = merge(log_returns(t, :), nan(), active)
      self%skip_write_idx = mod(self%skip_write_idx + 1, self%skip)
   else
      delayed = log_returns(t, :)
   end if
   call self%mean%update(delayed, active .and. is_finite(delayed))
   y(t, :) = self%mean%mean(self%min_periods_used, bias_correction=.false.)
end do
if (self%exponentiate) y = expm1(y)
self%momentum = y(n, :)
self%fitted = .true.
end function ew_momentum_transform

subroutine clear_columns(buffer, mask)
real(kind=dp), intent(inout) :: buffer(:, :)
logical, intent(in) :: mask(:)
integer :: j
do j = 1, size(mask)
   if (mask(j)) buffer(:, j) = nan()
end do
end subroutine clear_columns

function rolling_momentum_transform(self, x, stat) result(y)
class(rolling_momentum), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
y = rolling_log_return(self, self%state, self%window, self%skip, 1.0_dp, self%exponentiate, &
   'RollingMomentum', x, stat)
if (allocated(y)) self%momentum = y(size(y, 1), :)
end function rolling_momentum_transform

function reversal_transform(self, x, stat) result(y)
class(reversal), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
y = rolling_log_return(self, self%state, self%window, 0, -1.0_dp, .false., 'Reversal', x, stat)
if (allocated(y)) self%reversal = y(size(y, 1), :)
end function reversal_transform

!> common part of RollingMomentum and Reversal (skfolio _BaseRollingLogReturn)
function rolling_log_return(self, state, window, skip, sign, exponentiate, name, x, stat) &
   result(y)
class(base_descriptor), intent(inout) :: self
type(rolling_log_return_state), intent(inout) :: state
integer, intent(in) :: window, skip
real(kind=dp), intent(in) :: sign
logical, intent(in) :: exponentiate
character(len=*), intent(in) :: name
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :), returns(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, required=[character(len=name_len) :: 'returns'], &
   finite_or_nan=[character(len=name_len) :: 'returns'], reset=.not. self%fitted)
if (ierr /= 0) return
if (.not. self%fitted) then
   call check_positive_integer(window, 'window', ierr, stat)
   call check_non_negative_integer(skip, 'skip', ierr, stat)
   if (ierr /= 0) return
   call state%init(window, skip, x%n_assets())
end if
returns = x%get_values('returns')
call check_log_returns(returns, name, ierr, stat)
if (ierr /= 0) return
y = state%update(returns, x%active_mask, sign, exponentiate)
self%fitted = .true.
end function rolling_log_return

! ------------------------------------------------------------------------------------------
! lottery demand
! ------------------------------------------------------------------------------------------

function max_return_transform(self, x, stat) result(y)
class(max_return), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :), clean(:, :), combined(:, :)
logical, allocatable :: active_combined(:, :)
integer :: ierr, n, na, t, j, w
call validate_asset_panel(self, x, ierr, stat, required=[character(len=name_len) :: 'returns'], &
   finite_or_nan=[character(len=name_len) :: 'returns'], reset=.not. self%fitted)
if (ierr /= 0) return
w = self%window
na = x%n_assets()
if (.not. self%fitted) then
   if (w <= 1) then
      call raise_error(skf_value_error, 'window must be an integer greater than 1', stat)
      return
   end if
   if (allocated(self%returns_buffer)) deallocate (self%returns_buffer, &
      self%active_mask_buffer)
   allocate (self%returns_buffer(w - 1, na), self%active_mask_buffer(w - 1, na))
   self%returns_buffer = neg_inf()
   self%active_mask_buffer = .false.
end if
clean = x%get_values('returns')
where (is_nan(clean)) clean = neg_inf()
n = size(clean, 1)
allocate (combined(n + w - 1, na), active_combined(n + w - 1, na), y(n, na))
combined(1:w - 1, :) = self%returns_buffer
combined(w:, :) = clean
active_combined(1:w - 1, :) = self%active_mask_buffer
active_combined(w:, :) = x%active_mask
do t = 1, n
   do j = 1, na
      if (any(is_finite(combined(t:t + w - 1, j))) .and. all(active_combined(t:t + w - 1, j))) &
         then
         y(t, j) = maxval(combined(t:t + w - 1, j))
      else
         y(t, j) = nan()
      end if
   end do
end do
call update_buffer(self%returns_buffer, clean, w - 1)
call update_buffer(self%active_mask_buffer, x%active_mask, w - 1)
where (.not. x%active_mask) y = nan()
self%max_return = y(n, :)
self%fitted = .true.
end function max_return_transform

! ------------------------------------------------------------------------------------------
! liquidity and short interest
! ------------------------------------------------------------------------------------------

!> initialize the EW mean of a liquidity descriptor on the first call
subroutine init_ew_mean(fitted, half_life, min_periods, n_assets, mean, min_periods_used, &
   ierr, stat)
logical, intent(in) :: fitted
real(kind=dp), intent(in) :: half_life
integer, intent(in) :: min_periods, n_assets
type(ew_mean), intent(inout) :: mean
integer, intent(inout) :: min_periods_used
integer, intent(inout) :: ierr
integer, intent(out), optional :: stat
if (fitted) return
call check_positive_real(half_life, 'half_life', ierr, stat)
min_periods_used = resolve_min_periods(min_periods, half_life, ierr, stat)
if (ierr /= 0) return
call mean%init(n_assets, half_life_to_decay_factor(half_life))
end subroutine init_ew_mean

!> bias-corrected EWMA of raw over the observations, reset outside the active universe
function ew_mean_path(mean, raw, active_mask, min_periods) result(y)
type(ew_mean), intent(inout) :: mean
real(kind=dp), intent(in) :: raw(:, :)
logical, intent(in) :: active_mask(:, :)
integer, intent(in) :: min_periods
real(kind=dp) :: y(size(raw, 1), size(raw, 2))
integer :: t
do t = 1, size(raw, 1)
   call mean%reset(.not. active_mask(t, :))
   call mean%update(raw(t, :), active_mask(t, :) .and. is_finite(raw(t, :)))
   y(t, :) = mean%mean(min_periods)
end do
end function ew_mean_path

function ew_share_turnover_transform(self, x, stat) result(y)
class(ew_share_turnover), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'adj_volume', 'adj_shares_outstanding'], &
   strictly_positive_or_nan=[character(len=name_len) :: 'adj_shares_outstanding'], &
   non_negative_or_nan=[character(len=name_len) :: 'adj_volume'], reset=.not. self%fitted)
if (ierr /= 0) return
call init_ew_mean(self%fitted, self%half_life, self%min_periods, x%n_assets(), self%mean, &
   self%min_periods_used, ierr, stat)
if (ierr /= 0) return
y = ew_mean_path(self%mean, safe_divide(x%get_values('adj_volume'), &
   x%get_values('adj_shares_outstanding'), fill_value=nan()), x%active_mask, &
   self%min_periods_used)
self%turnover = y(size(y, 1), :)
self%fitted = .true.
end function ew_share_turnover_transform

function ew_amihud_transform(self, x, stat) result(y)
class(ew_amihud_illiquidity), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'returns', 'adj_close', 'adj_volume'], &
   finite_or_nan=[character(len=name_len) :: 'returns'], &
   strictly_positive_or_nan=[character(len=name_len) :: 'adj_close'], &
   non_negative_or_nan=[character(len=name_len) :: 'adj_volume'], reset=.not. self%fitted)
if (ierr /= 0) return
call init_ew_mean(self%fitted, self%half_life, self%min_periods, x%n_assets(), self%mean, &
   self%min_periods_used, ierr, stat)
if (ierr /= 0) return
y = ew_mean_path(self%mean, safe_divide(abs(x%get_values('returns')), &
   x%get_values('adj_close')*x%get_values('adj_volume'), fill_value=nan()), x%active_mask, &
   self%min_periods_used)
self%illiquidity = y(size(y, 1), :)
self%fitted = .true.
end function ew_amihud_transform

function days_to_cover_transform(self, x, stat) result(y)
class(days_to_cover), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :), si(:, :), volume(:, :)
integer :: ierr, t
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: 'short_interest', 'adj_volume'], &
   non_negative_or_nan=[character(len=name_len) :: 'short_interest', 'adj_volume'], &
   reset=.not. self%fitted)
if (ierr /= 0) return
call init_ew_mean(self%fitted, self%half_life, self%min_periods, x%n_assets(), self%mean, &
   self%min_periods_used, ierr, stat)
if (ierr /= 0) return
si = x%get_values('short_interest')
volume = x%get_values('adj_volume')
allocate (y(size(si, 1), size(si, 2)))
do t = 1, size(si, 1)
   call self%mean%reset(.not. x%active_mask(t, :))
   call self%mean%update(volume(t, :), x%active_mask(t, :) .and. is_finite(volume(t, :)) .and. &
      volume(t, :) > 0.0_dp)
   y(t, :) = safe_divide(si(t, :), self%mean%mean(self%min_periods_used), fill_value=nan())
end do
self%days_to_cover = y(size(y, 1), :)
self%fitted = .true.
end function days_to_cover_transform

end module skf_descriptors_market

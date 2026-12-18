!> Translation of skfolio/moments/variance: _empirical_variance.py, _ew_variance.py and
!> _regime_adjusted_ew_variance.py (EmpiricalVariance, EWVariance with NaN-aware partial_fit,
!> RegimeAdjustedEWVariance with HAC lags and a short-term volatility update multiplier).
module skf_variance
use skf_kinds, only: dp, nan, is_nan, is_finite, raise_error, skf_warn, skf_ok, skf_value_error
use skf_stats, only: failed, digamma
use skf_moments_base, only: base_variance_estimator, window_start, &
   half_life_to_decay_factor, ew_min_observations
use skf_covariance_regime, only: regime_method_log, regime_method_first_moment, &
   regime_method_rms
implicit none
private
public :: empirical_variance, ew_variance, regime_adjusted_ew_variance

real(kind=dp), parameter :: numerical_threshold = 1.0e-12_dp

!> EmpiricalVariance: sample variances (ddof, window_size, assume_centered)
type, extends(base_variance_estimator) :: empirical_variance
   integer :: window_size = 0
   integer :: ddof = 1
   logical :: assume_centered = .false.
contains
   procedure :: fit => empirical_variance_fit
end type empirical_variance

!> EWVariance: exponentially weighted variances with bias correction and NaN handling
type, extends(base_variance_estimator) :: ew_variance
   real(kind=dp) :: half_life = 40.0_dp
   logical :: assume_centered = .true.
   integer :: min_observations = 0
   integer :: window_size = 0
   real(kind=dp) :: decay = 0.0_dp
   integer :: min_obs = 1
   real(kind=dp), allocatable :: state(:)
   logical, allocatable :: is_active(:)
   integer, allocatable :: obs_count(:)
contains
   procedure :: fit => ew_variance_fit
   procedure :: partial_fit => ew_variance_partial_fit
end type ew_variance

!> RegimeAdjustedEWVariance (0 means None for hac_lags, regime_half_life,
!> regime_min_observations, min_observations)
type, extends(base_variance_estimator) :: regime_adjusted_ew_variance
   real(kind=dp) :: half_life = 40.0_dp
   integer :: hac_lags = 0
   integer :: regime_method = regime_method_first_moment
   real(kind=dp) :: regime_half_life = 0.0_dp
   logical :: has_regime_multiplier_clip = .true.
   real(kind=dp) :: regime_multiplier_clip(2) = [0.7_dp, 1.6_dp]
   integer :: regime_min_observations = 0
   integer :: min_observations = 0
   logical :: assume_centered = .true.
   real(kind=dp) :: regime_multiplier = 1.0_dp
   ! internal state
   real(kind=dp) :: decay = 0, regime_decay = 0, regime_state = 0, kappa = 0, &
      expected_abs_z = 0
   integer :: min_obs = 1, regime_min_obs = 1, n_regime_observations = 0, nbuf = 0
   real(kind=dp), allocatable :: state(:), buffer(:, :)
   logical, allocatable :: is_active(:)
   integer, allocatable :: obs_count(:)
contains
   procedure :: fit => regime_variance_fit
   procedure :: partial_fit => regime_variance_partial_fit
end type regime_adjusted_ew_variance

contains

subroutine empirical_variance_fit(self, x, stat, y, active_mask, estimation_mask)
class(empirical_variance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: y(:, :)
logical, intent(in), optional :: active_mask(:, :), estimation_mask(:, :)
integer :: i0, n, p
if (present(stat)) stat = skf_ok
i0 = window_start(size(x, 1), self%window_size)
n = size(x, 1) - i0 + 1
p = size(x, 2)
self%n_features_in = p
if (self%ddof < 0) then
   call raise_error(skf_value_error, 'ddof must be a non-negative integer', stat)
   return
end if
if (self%ddof >= n) then
   call raise_error(skf_value_error, 'ddof must be strictly less than the number of '// &
      'observations', stat)
   return
end if
if (self%assume_centered) then
   self%location = spread(0.0_dp, 1, p)
   self%variance = sum(x(i0:, :)**2, dim=1)/(n - self%ddof)
else
   self%location = sum(x(i0:, :), dim=1)/n
   self%variance = sum((x(i0:, :) - spread(self%location, 1, n))**2, dim=1)/(n - self%ddof)
end if
end subroutine empirical_variance_fit

subroutine ew_variance_fit(self, x, stat, y, active_mask, estimation_mask)
class(ew_variance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: y(:, :)
logical, intent(in), optional :: active_mask(:, :), estimation_mask(:, :)
if (allocated(self%variance)) deallocate (self%variance)
call self%partial_fit(x, stat, active_mask)
end subroutine ew_variance_fit

subroutine ew_variance_partial_fit(self, x, stat, active_mask)
class(ew_variance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
logical, intent(in), optional :: active_mask(:, :)
real(kind=dp), allocatable :: w(:), v(:)
logical, allocatable :: all_active(:)
integer :: p, i0, t, nobs
if (present(stat)) stat = skf_ok
p = size(x, 2)
if (present(active_mask)) then
   if (any(shape(active_mask) /= shape(x))) then
      call raise_error(skf_value_error, 'active_mask shape does not match X shape', stat)
      return
   end if
end if
i0 = 1
if (.not. allocated(self%variance)) then
   self%min_obs = ew_min_observations(self%min_observations, self%half_life, stat)
   if (failed(stat)) return
   if (self%window_size < 0) then
      call raise_error(skf_value_error, 'window_size must be a positive integer', stat)
      return
   end if
   i0 = window_start(size(x, 1), self%window_size)
   self%n_features_in = p
   self%decay = half_life_to_decay_factor(self%half_life, stat)
   if (failed(stat)) return
   if (allocated(self%state)) deallocate (self%state, self%is_active, self%obs_count)
   allocate (self%state(p), self%is_active(p), self%obs_count(p))
   self%state = 0.0_dp
   self%is_active = .true.
   self%obs_count = 0
   if (allocated(self%location)) deallocate (self%location)
   allocate (self%location(p))
   if (self%assume_centered) then
      self%location = 0.0_dp
   else
      self%location = nan()
   end if
else if (p /= self%n_features_in) then
   call raise_error(skf_value_error, 'X has a different number of assets than during fit', stat)
   return
end if
if (present(active_mask)) then
   do t = i0, size(x, 1)
      call ew_process_row(self, x(t, :), active_mask(t, :))
   end do
else if (self%assume_centered .and. .not. any(is_nan(x(i0:, :)))) then
   nobs = size(x, 1) - i0 + 1
   allocate (w(nobs))
   do t = 1, nobs
      w(t) = (1.0_dp - self%decay)*self%decay**(nobs - t)
   end do
   self%state = self%state*self%decay**nobs + matmul(w, x(i0:, :)**2)
   self%obs_count = self%obs_count + nobs
   self%is_active = .true.
else
   allocate (all_active(p))
   all_active = .true.
   do t = i0, size(x, 1)
      call ew_process_row(self, x(t, :), all_active)
   end do
end if
v = self%state
where (self%obs_count > 0) v = v/max(1.0_dp - self%decay**self%obs_count, 1.0e-15_dp)
where (.not. self%is_active .or. self%obs_count < self%min_obs) v = nan()
if (.not. self%assume_centered) then
   where (.not. self%is_active) self%location = nan()
end if
call move_alloc(v, self%variance)
end subroutine ew_variance_partial_fit

subroutine ew_process_row(self, returns, active_row)
class(ew_variance), intent(inout) :: self
real(kind=dp), intent(in) :: returns(:)
logical, intent(in) :: active_row(:)
logical, allocatable :: valid(:)
real(kind=dp), allocatable :: ret(:), loc(:)
valid = .not. is_nan(returns) .and. active_row
where (valid) self%obs_count = self%obs_count + 1
where (self%is_active .and. .not. active_row)
   self%state = 0.0_dp
   self%obs_count = 0
end where
if (.not. self%assume_centered) then
   where (self%is_active .and. .not. active_row) self%location = nan()
end if
self%is_active = active_row
if (.not. any(valid)) return
ret = returns
if (.not. self%assume_centered) then
   loc = self%location
   where (is_nan(loc)) loc = 0.0_dp
   ret = returns - loc
   where (valid) self%location = self%decay*loc + (1.0_dp - self%decay)*returns
end if
where (valid) self%state = self%decay*self%state + (1.0_dp - self%decay)*ret**2
end subroutine ew_process_row

subroutine regime_variance_fit(self, x, stat, y, active_mask, estimation_mask)
class(regime_adjusted_ew_variance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: y(:, :)
logical, intent(in), optional :: active_mask(:, :), estimation_mask(:, :)
if (allocated(self%variance)) deallocate (self%variance)
call self%partial_fit(x, stat, active_mask, estimation_mask)
end subroutine regime_variance_fit

subroutine regime_variance_partial_fit(self, x, stat, active_mask, estimation_mask)
class(regime_adjusted_ew_variance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
logical, intent(in), optional :: active_mask(:, :), estimation_mask(:, :)
real(kind=dp), allocatable :: v(:)
real(kind=dp) :: m
integer :: p, t
if (present(stat)) stat = skf_ok
p = size(x, 2)
if (present(active_mask)) then
   if (any(shape(active_mask) /= shape(x))) then
      call raise_error(skf_value_error, 'active_mask shape does not match X shape', stat)
      return
   end if
end if
if (present(estimation_mask)) then
   if (any(shape(estimation_mask) /= shape(x))) then
      call raise_error(skf_value_error, 'estimation_mask shape does not match X shape', stat)
      return
   end if
end if
if (.not. allocated(self%variance)) then
   call initialize(stat)
   if (failed(stat)) return
else if (p /= self%n_features_in) then
   call raise_error(skf_value_error, 'X has a different number of assets than during fit', stat)
   return
end if
do t = 1, size(x, 1)
   if (present(active_mask) .and. present(estimation_mask)) then
      call regime_process_row(self, x(t, :), estimation_mask(t, :), active_mask(t, :))
   else if (present(active_mask)) then
      call regime_process_row(self, x(t, :), active_row=active_mask(t, :))
   else if (present(estimation_mask)) then
      call regime_process_row(self, x(t, :), estimation_mask(t, :))
   else
      call regime_process_row(self, x(t, :))
   end if
end do
v = self%state
where (self%obs_count > 0) v = v/max(1.0_dp - self%decay**self%obs_count, 1.0e-15_dp)
where (.not. self%is_active .or. self%obs_count < self%min_obs) v = nan()
if (.not. self%assume_centered) then
   where (.not. self%is_active) self%location = nan()
end if
if (self%n_regime_observations < self%regime_min_obs) then
   m = 1.0_dp
else
   select case (self%regime_method)
   case (regime_method_rms)
      m = sqrt(max(self%regime_state, 0.0_dp))
   case (regime_method_first_moment)
      m = self%regime_state
   case default
      m = exp(0.5_dp*self%regime_state)
   end select
   if (self%has_regime_multiplier_clip) m = min(max(m, self%regime_multiplier_clip(1)), &
      self%regime_multiplier_clip(2))
end if
self%regime_multiplier = m
self%variance = m**2*v
contains
subroutine initialize(st)
integer, intent(out), optional :: st
real(kind=dp) :: rhl
if (present(st)) st = skf_ok
if (self%regime_method < 1 .or. self%regime_method > 3) then
   call raise_error(skf_value_error, 'regime_method must be a RegimeAdjustmentMethod', st)
   return
end if
self%min_obs = ew_min_observations(self%min_observations, self%half_life, st)
if (failed(st)) return
if (self%regime_min_observations < 0) then
   call raise_error(skf_value_error, 'regime_min_observations must be >= 1', st)
   return
end if
if (self%has_regime_multiplier_clip) then
   if (.not. (0.0_dp < self%regime_multiplier_clip(1) .and. &
       self%regime_multiplier_clip(1) < self%regime_multiplier_clip(2))) then
      call raise_error(skf_value_error, 'regime_multiplier_clip must satisfy 0 < lo < hi', st)
      return
   end if
end if
if (self%hac_lags < 0) then
   call raise_error(skf_value_error, 'hac_lags must be a positive integer', st)
   return
end if
if (self%regime_half_life < 0.0_dp) then
   call raise_error(skf_value_error, 'regime_half_life must be positive', st)
   return
end if
if (self%regime_half_life > 138.0_dp) call skf_warn('regime_half_life > 138 leads to '// &
   'excessive memory that may desynchronize STVU from variance evolution.')
self%n_features_in = p
self%decay = half_life_to_decay_factor(self%half_life, st)
if (failed(st)) return
if (allocated(self%state)) deallocate (self%state, self%is_active, self%obs_count)
allocate (self%state(p), self%is_active(p), self%obs_count(p))
self%state = 0.0_dp
self%is_active = .true.
self%obs_count = 0
self%kappa = digamma(0.5_dp) + log(2.0_dp)
self%expected_abs_z = sqrt(2.0_dp/acos(-1.0_dp))
self%regime_state = 0.0_dp
self%n_regime_observations = 0
if (allocated(self%location)) deallocate (self%location)
allocate (self%location(p))
if (self%assume_centered) then
   self%location = 0.0_dp
else
   self%location = nan()
end if
rhl = 0.5_dp*self%half_life
if (self%regime_half_life > 0.0_dp) rhl = self%regime_half_life
self%regime_decay = half_life_to_decay_factor(rhl, st)
if (failed(st)) return
if (self%regime_min_observations == 0) then
   self%regime_min_obs = max(1, int(rhl))
else
   self%regime_min_obs = self%regime_min_observations
end if
if (allocated(self%buffer)) deallocate (self%buffer)
self%nbuf = 0
if (self%hac_lags > 0) allocate (self%buffer(p, self%hac_lags))
end subroutine initialize
end subroutine regime_variance_partial_fit

subroutine push_buffer(self, r)
class(regime_adjusted_ew_variance), intent(inout) :: self
real(kind=dp), intent(in) :: r(:)
if (self%hac_lags == 0) return
if (self%nbuf < self%hac_lags) then
   self%nbuf = self%nbuf + 1
else
   self%buffer(:, 1:self%hac_lags - 1) = self%buffer(:, 2:self%hac_lags)
end if
self%buffer(:, self%nbuf) = r
end subroutine push_buffer

subroutine regime_process_row(self, returns, estimation_row, active_row)
class(regime_adjusted_ew_variance), intent(inout) :: self
real(kind=dp), intent(in) :: returns(:)
logical, intent(in), optional :: estimation_row(:), active_row(:)
logical, allocatable :: valid(:), ready(:), has_var(:), rmask(:), fin(:)
real(kind=dp), allocatable :: ret(:), loc(:), z2(:), sq(:), past(:), zv(:)
integer, allocatable :: prev(:)
real(kind=dp) :: transformed, wj
integer :: p, j, i
p = size(returns)
valid = is_finite(returns)
if (present(active_row)) valid = valid .and. active_row
prev = self%obs_count
if (present(active_row)) then
   do i = 1, p
      if (self%is_active(i) .and. .not. active_row(i)) then
         self%state(i) = 0.0_dp
         self%obs_count(i) = 0
         if (.not. self%assume_centered) self%location(i) = nan()
         if (self%hac_lags > 0) self%buffer(i, 1:self%nbuf) = nan()
      end if
   end do
   self%is_active = active_row
else
   self%is_active = .true.
end if
if (.not. any(valid)) then
   call push_buffer(self, spread(nan(), 1, p))
   return
end if
ret = returns
if (.not. self%assume_centered) then
   loc = self%location
   where (is_nan(loc)) loc = 0.0_dp
   ret = returns - loc
   where (valid) self%location = self%decay*loc + (1.0_dp - self%decay)*returns
end if
ready = valid .and. prev >= self%min_obs
allocate (z2(p))
z2 = nan()
has_var = ready .and. self%state > numerical_threshold
where (has_var) z2 = ret**2/(self%state/max(1.0_dp - self%decay**prev, 1.0e-15_dp))
! HAC squared returns
sq = ret**2
do j = 1, self%nbuf
   wj = 1.0_dp - real(j, dp)/(self%hac_lags + 1)
   past = self%buffer(:, self%nbuf - j + 1)
   where (is_nan(past)) past = 0.0_dp
   sq = sq + 2.0_dp*wj*ret*past
end do
where (valid) sq = max(sq, 0.0_dp)
where (valid) self%state = self%decay*self%state + (1.0_dp - self%decay)*sq
where (valid) self%obs_count = self%obs_count + 1
call push_buffer(self, merge(ret, nan(), valid))
rmask = ready
if (present(estimation_row)) rmask = rmask .and. estimation_row
if (.not. any(rmask)) return
zv = pack(z2, rmask)
fin = is_finite(zv)
if (.not. any(fin)) return
! nanmean over the non-NaN statistics
zv = pack(zv, .not. is_nan(zv))
select case (self%regime_method)
case (regime_method_rms)
   transformed = sum(zv)/size(zv)
case (regime_method_first_moment)
   transformed = sum(sqrt(max(zv, 0.0_dp)))/size(zv)/self%expected_abs_z
case default
   transformed = sum(log(max(zv, numerical_threshold)))/size(zv) - self%kappa
end select
if (self%n_regime_observations == 0) then
   self%regime_state = transformed
else
   self%regime_state = self%regime_decay*self%regime_state + &
      (1.0_dp - self%regime_decay)*transformed
end if
self%n_regime_observations = self%n_regime_observations + 1
end subroutine regime_process_row

end module skf_variance

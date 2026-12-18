!> Translation of skfolio/moments/covariance/_ew_covariance.py: exponentially weighted
!> covariance with NaN-aware online updates (fit and partial_fit), active masks for late
!> listings and delistings, bias correction and a warm-up period.
module skf_covariance_ew
use skf_kinds, only: dp, nan, is_nan, raise_error, skf_ok, skf_value_error
use skf_stats, only: symmetrize, failed
use skf_moments_base, only: base_covariance_estimator, window_start, &
   half_life_to_decay_factor, repair_partial_ew_update, ew_min_observations
implicit none
private
public :: ew_covariance

real(kind=dp), parameter :: dense_update_fraction = 0.6_dp

!> EWCovariance: Sigma_t = lambda Sigma_{t-1} + (1 - lambda) r_t r_t^T, lambda = 2^(-1/half_life)
type, extends(base_covariance_estimator) :: ew_covariance
   real(kind=dp) :: half_life = 40.0_dp
   logical :: assume_centered = .true.
   integer :: min_observations = 0   !< 0 (None) uses int(half_life)
   integer :: window_size = 0        !< 0 (None) uses all observations (first call only)
   ! internal state
   real(kind=dp) :: decay = 0.0_dp
   integer :: min_obs = 1
   real(kind=dp), allocatable :: state(:, :)
   logical, allocatable :: is_active(:)
   integer, allocatable :: obs_count(:)
contains
   procedure :: fit => ew_fit
   procedure :: partial_fit => ew_partial_fit
end type ew_covariance

contains

!> fit from scratch (resets the state), see partial_fit
subroutine ew_fit(self, x, stat, y, sample_weight, active_mask, estimation_mask, implied_vol)
class(ew_covariance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: y(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
logical, intent(in), optional :: active_mask(:, :), estimation_mask(:, :)
real(kind=dp), intent(in), optional :: implied_vol(:, :)
if (allocated(self%covariance)) deallocate (self%covariance)
call self%partial_fit(x, stat, active_mask)
end subroutine ew_fit

!> incremental update with new observations x (NaN: holiday if active, frozen);
!> active_mask(t, i) false marks asset i as inactive (pre-listing/delisted) at t
subroutine ew_partial_fit(self, x, stat, active_mask)
class(ew_covariance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
logical, intent(in), optional :: active_mask(:, :)
real(kind=dp), allocatable :: cov(:, :), corr(:), w(:)
logical, allocatable :: nan_mask(:), all_active(:)
integer :: p, t, i0, nobs, i
if (present(stat)) stat = skf_ok
p = size(x, 2)
if (present(active_mask)) then
   if (any(shape(active_mask) /= shape(x))) then
      call raise_error(skf_value_error, 'active_mask shape does not match X shape', stat)
      return
   end if
end if
i0 = 1
if (.not. allocated(self%covariance)) then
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
   allocate (self%state(p, p), self%is_active(p), self%obs_count(p))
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
      call process_row(self, x(t, :), active_mask(t, :))
   end do
else if (self%assume_centered .and. .not. any(is_nan(x(i0:, :)))) then
   nobs = size(x, 1) - i0 + 1
   allocate (w(nobs))
   do t = 1, nobs
      w(t) = sqrt((1.0_dp - self%decay)*self%decay**(nobs - t))
   end do
   cov = x(i0:, :)*spread(w, 2, p)
   self%state = self%state*self%decay**nobs + matmul(transpose(cov), cov)
   self%obs_count = self%obs_count + nobs
   self%is_active = .true.
else
   allocate (all_active(p))
   all_active = .true.
   do t = i0, size(x, 1)
      call process_row(self, x(t, :), all_active)
   end do
end if
allocate (corr(p))
where (self%obs_count > 0)
   corr = 1.0_dp/sqrt(max(1.0_dp - self%decay**self%obs_count, 1.0e-15_dp))
elsewhere
   corr = 1.0_dp
end where
cov = self%state*spread(corr, 2, p)*spread(corr, 1, p)
nan_mask = .not. self%is_active .or. self%obs_count < self%min_obs
do i = 1, p
   if (nan_mask(i)) then
      cov(i, :) = nan()
      cov(:, i) = nan()
   end if
end do
if (.not. self%assume_centered) then
   where (.not. self%is_active) self%location = nan()
end if
call symmetrize(cov, where=.not. nan_mask)
call self%set_covariance(cov, stat)
end subroutine ew_partial_fit

!> update the state with one observation (skfolio EWCovariance._process_return_row)
subroutine process_row(self, returns, active_row)
class(ew_covariance), intent(inout) :: self
real(kind=dp), intent(in) :: returns(:)
logical, intent(in) :: active_row(:)
logical, allocatable :: valid(:)
integer, allocatable :: vi(:), mi(:)
real(kind=dp), allocatable :: ret(:), loc(:), frozen(:, :), inn(:)
integer :: i, p, nv
p = size(returns)
valid = .not. is_nan(returns) .and. active_row
where (valid) self%obs_count = self%obs_count + 1
do i = 1, p
   if (self%is_active(i) .and. .not. active_row(i)) then
      self%state(i, :) = 0.0_dp
      self%state(:, i) = 0.0_dp
      self%obs_count(i) = 0
      if (.not. self%assume_centered) self%location(i) = nan()
   end if
end do
self%is_active = active_row
vi = pack([(i, i=1, p)], valid)
nv = size(vi)
if (nv == 0) return
ret = returns(vi)
if (.not. self%assume_centered) then
   loc = self%location(vi)
   where (is_nan(loc)) loc = 0.0_dp
   ret = ret - loc
   self%location(vi) = self%decay*loc + (1.0_dp - self%decay)*returns(vi)
end if
if (nv == p) then
   call dense_update(self, ret)
   return
end if
if (nv >= dense_update_fraction*p) then
   mi = pack([(i, i=1, p)], .not. valid .and. self%obs_count > 0)
   frozen = self%state(mi, :)
   allocate (inn(p))
   inn = 0.0_dp
   inn(vi) = ret
   call dense_update(self, inn)
   self%state(mi, :) = frozen
   self%state(:, mi) = transpose(frozen)
else
   self%state(vi, vi) = self%decay*self%state(vi, vi) + (1.0_dp - self%decay)* &
      spread(ret, 2, nv)*spread(ret, 1, nv)
end if
call repair_partial_ew_update(self%state, valid, self%obs_count, self%decay)
end subroutine process_row

subroutine dense_update(self, innovation)
class(ew_covariance), intent(inout) :: self
real(kind=dp), intent(in) :: innovation(:)
integer :: p
p = size(innovation)
self%state = self%state*self%decay + (1.0_dp - self%decay)*spread(innovation, 2, p)* &
   spread(innovation, 1, p)
end subroutine dense_update

end module skf_covariance_ew

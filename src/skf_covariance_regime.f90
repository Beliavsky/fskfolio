!> Translation of skfolio/moments/covariance/_regime_adjusted_ew_covariance.py: exponentially
!> weighted covariance with optional separate variance/correlation half-lives (DCC style),
!> Newey-West HAC lags, and a short-term volatility update (STVU) regime multiplier from
!> Mahalanobis, diagonal or portfolio statistics, with NaN-aware online updates.
module skf_covariance_regime
use skf_kinds, only: dp, nan, is_nan, is_finite, raise_error, skf_warn, skf_ok, skf_value_error
use skf_stats, only: corr_to_cov, inverse_volatility_weights, squared_mahalanobis_dist, &
   squared_standardized_euclidean_dist, symmetrize, failed, digamma
use skf_moments_base, only: base_covariance_estimator, half_life_to_decay_factor, &
   repair_partial_ew_update
implicit none
private
public :: regime_adjusted_ew_covariance, regime_target_mahalanobis, regime_target_diagonal, &
   regime_target_portfolio, regime_method_log, regime_method_first_moment, regime_method_rms, &
   reconstruct_dcc_covariance

! RegimeAdjustmentTarget
integer, parameter :: regime_target_mahalanobis = 1, regime_target_diagonal = 2, &
   regime_target_portfolio = 3
! RegimeAdjustmentMethod
integer, parameter :: regime_method_log = 1, regime_method_first_moment = 2, &
   regime_method_rms = 3

real(kind=dp), parameter :: numerical_threshold = 1.0e-12_dp, bias_floor = 1.0e-15_dp

!> RegimeAdjustedEWCovariance. Optional parameters use 0 for None (corr_half_life,
!> hac_lags, regime_half_life, regime_min_observations, min_observations);
!> regime_portfolio_weights not allocated is None; has_regime_multiplier_clip = .false.
!> is regime_multiplier_clip = None.
type, extends(base_covariance_estimator) :: regime_adjusted_ew_covariance
   real(kind=dp) :: half_life = 40.0_dp
   real(kind=dp) :: corr_half_life = 0.0_dp
   integer :: hac_lags = 0
   real(kind=dp) :: regime_half_life = 0.0_dp
   integer :: regime_target = regime_target_portfolio
   integer :: regime_method = regime_method_first_moment
   real(kind=dp), allocatable :: regime_portfolio_weights(:, :) !< (n_portfolios, n_assets)
   logical :: has_regime_multiplier_clip = .true.
   real(kind=dp) :: regime_multiplier_clip(2) = [0.7_dp, 1.6_dp]
   integer :: regime_min_observations = 0
   integer :: min_observations = 0
   logical :: assume_centered = .true.
   real(kind=dp) :: regime_multiplier = 1.0_dp   !< fitted regime multiplier
   ! internal state
   real(kind=dp) :: decay = 0, corr_decay = 0, regime_decay = 0, regime_state = 0, &
      regime_hl = 0
   integer :: n_regime_observations = 0, min_obs = 1, regime_min_obs = 1, nbuf = 0
   logical :: separate_var_corr = .false.
   real(kind=dp), allocatable :: wnorm(:, :), var(:), corr_state(:, :), cov_state(:, :), &
      buffer(:, :)
   integer, allocatable :: obs_count(:), pair_obs_count(:, :)
   logical, allocatable :: is_active(:)
contains
   procedure :: fit => regime_fit
   procedure :: partial_fit => regime_partial_fit
end type regime_adjusted_ew_covariance

contains

subroutine regime_fit(self, x, stat, y, sample_weight, active_mask, estimation_mask, &
   implied_vol)
class(regime_adjusted_ew_covariance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: y(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
logical, intent(in), optional :: active_mask(:, :), estimation_mask(:, :)
real(kind=dp), intent(in), optional :: implied_vol(:, :)
if (allocated(self%covariance)) deallocate (self%covariance)
call self%partial_fit(x, stat, active_mask, estimation_mask)
end subroutine regime_fit

subroutine validate_and_initialize(self, p, stat)
class(regime_adjusted_ew_covariance), intent(inout) :: self
integer, intent(in) :: p
integer, intent(out), optional :: stat
real(kind=dp) :: eff_hl
integer :: k
if (present(stat)) stat = skf_ok
if (self%regime_target < 1 .or. self%regime_target > 3) then
   call raise_error(skf_value_error, 'regime_target must be a RegimeAdjustmentTarget', stat)
   return
end if
if (self%regime_method < 1 .or. self%regime_method > 3) then
   call raise_error(skf_value_error, 'regime_method must be a RegimeAdjustmentMethod', stat)
   return
end if
if (allocated(self%regime_portfolio_weights)) then
   if (self%regime_target /= regime_target_portfolio) then
      call raise_error(skf_value_error, 'regime_portfolio_weights can only be used with '// &
         'regime_target=PORTFOLIO', stat)
      return
   end if
   if (size(self%regime_portfolio_weights, 2) /= p) then
      call raise_error(skf_value_error, 'regime_portfolio_weights must have n_assets columns', &
         stat)
      return
   end if
   if (any(self%regime_portfolio_weights < 0.0_dp)) then
      call raise_error(skf_value_error, 'regime_portfolio_weights must be non-negative', stat)
      return
   end if
   if (any(sum(self%regime_portfolio_weights, dim=2) <= 0.0_dp)) then
      call raise_error(skf_value_error, 'Each row of regime_portfolio_weights must have '// &
         'positive sum', stat)
      return
   end if
end if
if (self%regime_min_observations < 0) then
   call raise_error(skf_value_error, 'regime_min_observations must be >= 1', stat)
   return
end if
if (self%has_regime_multiplier_clip) then
   if (.not. (0.0_dp < self%regime_multiplier_clip(1) .and. &
       self%regime_multiplier_clip(1) < self%regime_multiplier_clip(2))) then
      call raise_error(skf_value_error, 'regime_multiplier_clip must satisfy 0 < lo < hi', stat)
      return
   end if
end if
if (.not. self%half_life > 0.0_dp) then
   call raise_error(skf_value_error, 'half_life must be positive', stat)
   return
end if
if (self%corr_half_life < 0.0_dp) then
   call raise_error(skf_value_error, 'corr_half_life must be positive', stat)
   return
end if
if (self%hac_lags < 0) then
   call raise_error(skf_value_error, 'hac_lags must be a positive integer', stat)
   return
end if
if (self%regime_half_life < 0.0_dp) then
   call raise_error(skf_value_error, 'regime_half_life must be positive', stat)
   return
end if
if (self%regime_half_life > 138.0_dp) call skf_warn('regime_half_life > 138 produces a very '// &
   'slow-moving STVU that may desynchronize from covariance evolution.')
eff_hl = self%half_life
if (self%corr_half_life > 0.0_dp) eff_hl = max(self%half_life, self%corr_half_life)
if (self%min_observations == 0) then
   self%min_obs = max(1, int(eff_hl))
else if (self%min_observations < 1) then
   call raise_error(skf_value_error, 'min_observations must be >= 1', stat)
   return
else
   self%min_obs = self%min_observations
end if
! initialize
self%n_features_in = p
self%n_regime_observations = 0
if (allocated(self%obs_count)) deallocate (self%obs_count)
if (allocated(self%is_active)) deallocate (self%is_active)
allocate (self%obs_count(p), self%is_active(p))
self%obs_count = 0
self%is_active = .true.
if (allocated(self%wnorm)) deallocate (self%wnorm)
if (allocated(self%regime_portfolio_weights)) then
   self%wnorm = self%regime_portfolio_weights
   do k = 1, size(self%wnorm, 1)
      self%wnorm(k, :) = self%wnorm(k, :)/sum(self%wnorm(k, :))
   end do
end if
self%regime_state = 0.0_dp
self%decay = half_life_to_decay_factor(self%half_life, stat)
if (failed(stat)) return
self%separate_var_corr = .false.
self%corr_decay = self%decay
if (self%corr_half_life > 0.0_dp) then
   if (abs(self%corr_half_life - self%half_life) > 1.0e-8_dp + 1.0e-5_dp*self%half_life) then
      self%separate_var_corr = .true.
      self%corr_decay = half_life_to_decay_factor(self%corr_half_life, stat)
      if (failed(stat)) return
   end if
end if
if (allocated(self%var)) deallocate (self%var)
if (allocated(self%corr_state)) deallocate (self%corr_state)
if (allocated(self%pair_obs_count)) deallocate (self%pair_obs_count)
if (allocated(self%cov_state)) deallocate (self%cov_state)
if (self%separate_var_corr) then
   allocate (self%var(p), self%corr_state(p, p), self%pair_obs_count(p, p))
   self%var = 0.0_dp
   self%corr_state = 0.0_dp
   self%pair_obs_count = 0
else
   allocate (self%cov_state(p, p))
   self%cov_state = 0.0_dp
end if
if (allocated(self%location)) deallocate (self%location)
allocate (self%location(p))
if (self%assume_centered) then
   self%location = 0.0_dp
else
   self%location = nan()
end if
if (self%regime_half_life > 0.0_dp) then
   self%regime_hl = self%regime_half_life
else
   self%regime_hl = 0.5_dp*self%half_life
end if
self%regime_decay = half_life_to_decay_factor(self%regime_hl, stat)
if (failed(stat)) return
if (self%regime_min_observations == 0) then
   self%regime_min_obs = max(1, int(self%regime_hl))
else
   self%regime_min_obs = self%regime_min_observations
end if
if (allocated(self%buffer)) deallocate (self%buffer)
self%nbuf = 0
if (self%hac_lags > 0) allocate (self%buffer(p, self%hac_lags))
end subroutine validate_and_initialize

!> incremental update; active_mask false = inactive asset (state reset), estimation_mask
!> restricts the assets used by the regime statistic
subroutine regime_partial_fit(self, x, stat, active_mask, estimation_mask)
class(regime_adjusted_ew_covariance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
logical, intent(in), optional :: active_mask(:, :), estimation_mask(:, :)
real(kind=dp), allocatable :: cov(:, :), d(:)
logical, allocatable :: all_active(:), not_ready(:)
real(kind=dp) :: m
integer :: p, t, i
if (present(stat)) stat = skf_ok
p = size(x, 2)
if (.not. allocated(self%covariance)) then
   call validate_and_initialize(self, p, stat)
   if (failed(stat)) return
else if (p /= self%n_features_in) then
   call raise_error(skf_value_error, 'X has a different number of assets than during fit', stat)
   return
end if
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
allocate (all_active(p))
all_active = .true.
do t = 1, size(x, 1)
   if (present(active_mask)) then
      if (present(estimation_mask)) then
         call process_row(self, x(t, :), active_mask(t, :), estimation_mask(t, :))
      else
         call process_row(self, x(t, :), active_mask(t, :))
      end if
   else
      if (present(estimation_mask)) then
         call process_row(self, x(t, :), all_active, estimation_mask(t, :))
      else
         call process_row(self, x(t, :), all_active)
      end if
   end if
end do
cov = bias_correct_covariance(self)
not_ready = self%obs_count < self%min_obs
do i = 1, p
   if (not_ready(i)) then
      cov(i, :) = nan()
      cov(:, i) = nan()
   end if
end do
if (.not. self%assume_centered) then
   where (self%obs_count < 1) self%location = nan()
end if
allocate (d(p))
do i = 1, p
   d(i) = cov(i, i)
end do
call symmetrize(cov, where=is_finite(d))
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
cov = m**2*cov
call self%set_covariance(cov, stat)
end subroutine regime_partial_fit

function bias_correct_covariance(self) result(cov)
class(regime_adjusted_ew_covariance), intent(in) :: self
real(kind=dp), allocatable :: cov(:, :), bc(:), var_bc(:), cbc(:, :)
integer, allocatable :: idx(:)
integer :: p, i
p = self%n_features_in
if (.not. self%separate_var_corr) then
   allocate (bc(p))
   where (self%obs_count > 0)
      bc = 1.0_dp/sqrt(max(1.0_dp - self%decay**self%obs_count, bias_floor))
   elsewhere
      bc = 1.0_dp
   end where
   cov = self%cov_state*spread(bc, 2, p)*spread(bc, 1, p)
   do i = 1, p
      if (.not. self%is_active(i)) then
         cov(i, :) = nan()
         cov(:, i) = nan()
      end if
   end do
   return
end if
allocate (cov(p, p))
cov = nan()
idx = pack([(i, i=1, p)], self%is_active .and. self%obs_count > 0)
if (size(idx) == 0) return
var_bc = self%var(idx)/max(1.0_dp - self%decay**self%obs_count(idx), bias_floor)
allocate (cbc(size(idx), size(idx)))
where (self%pair_obs_count(idx, idx) > 0)
   cbc = 1.0_dp/max(1.0_dp - self%corr_decay**self%pair_obs_count(idx, idx), bias_floor)
elsewhere
   cbc = 0.0_dp
end where
cov(idx, idx) = reconstruct_dcc_covariance(self%corr_state(idx, idx)*cbc, var_bc)
end function bias_correct_covariance

function cov_for_regime(self, idx) result(cov)
class(regime_adjusted_ew_covariance), intent(in) :: self
integer, intent(in) :: idx(:)
real(kind=dp), allocatable :: cov(:, :), dc(:), bc(:)
integer :: k
k = size(idx)
dc = max(1.0_dp - self%decay**self%obs_count(idx), bias_floor)
if (.not. self%separate_var_corr) then
   bc = 1.0_dp/sqrt(dc)
   cov = self%cov_state(idx, idx)*spread(bc, 2, k)*spread(bc, 1, k)
else
   cov = reconstruct_dcc_covariance(self%corr_state(idx, idx), self%var(idx)/dc)
end if
end function cov_for_regime

!> covariance from a (raw) correlation state and variances: normalize to unit diagonal,
!> clip to [-1, 1], symmetrize and rescale by the standard deviations
function reconstruct_dcc_covariance(corr_state, variance) result(cov)
real(kind=dp), intent(in) :: corr_state(:, :), variance(:)
real(kind=dp), allocatable :: cov(:, :), v(:), dg(:), inv(:), corr(:, :)
integer :: n, i
n = size(variance)
v = max(variance, 0.0_dp)
allocate (dg(n), inv(n))
do i = 1, n
   dg(i) = corr_state(i, i)
end do
where (v > numerical_threshold .and. dg > numerical_threshold)
   inv = 1.0_dp/sqrt(dg)
elsewhere
   inv = 0.0_dp
end where
corr = corr_state*spread(inv, 2, n)*spread(inv, 1, n)
corr = min(max(corr, -1.0_dp), 1.0_dp)
corr = 0.5_dp*(corr + transpose(corr))
do i = 1, n
   corr(i, i) = 1.0_dp
end do
cov = corr_to_cov(corr, sqrt(v))
do i = 1, n
   cov(i, i) = v(i)
end do
end function reconstruct_dcc_covariance

subroutine process_row(self, returns, active_row, estimation_row)
class(regime_adjusted_ew_covariance), intent(inout) :: self
real(kind=dp), intent(in) :: returns(:)
logical, intent(in) :: active_row(:)
logical, intent(in), optional :: estimation_row(:)
logical, allocatable :: valid(:), pv(:, :)
real(kind=dp), allocatable :: filled(:), floc(:), ret(:), outer(:, :), buffered(:)
integer :: p, i
p = size(returns)
valid = .not. is_nan(returns) .and. active_row
filled = merge(returns, 0.0_dp, valid)
if (self%assume_centered) then
   ret = filled
else
   floc = self%location
   where (is_nan(floc)) floc = 0.0_dp
   ret = filled - floc
   where (valid) self%location = self%decay*floc + (1.0_dp - self%decay)*filled
end if
ret = merge(ret, 0.0_dp, valid)
call update_regime(self, ret, valid, estimation_row)
outer = hac_outer(self, ret)
where (valid) self%obs_count = self%obs_count + 1
if (self%separate_var_corr) then
   call update_var_corr(self, outer, valid)
else
   pv = spread(valid, 2, p) .and. spread(valid, 1, p)
   where (pv) self%cov_state = self%decay*self%cov_state + (1.0_dp - self%decay)*outer
end if
if (self%hac_lags > 0) then
   buffered = merge(ret, nan(), valid)
   if (self%nbuf < self%hac_lags) then
      self%nbuf = self%nbuf + 1
   else
      self%buffer(:, 1:self%hac_lags - 1) = self%buffer(:, 2:self%hac_lags)
   end if
   self%buffer(:, self%nbuf) = buffered
end if
do i = 1, p
   if (self%is_active(i) .and. .not. active_row(i)) then
      self%obs_count(i) = 0
      if (self%separate_var_corr) then
         self%var(i) = 0.0_dp
         self%corr_state(i, :) = 0.0_dp
         self%corr_state(:, i) = 0.0_dp
         self%pair_obs_count(i, :) = 0
         self%pair_obs_count(:, i) = 0
      else
         self%cov_state(i, :) = 0.0_dp
         self%cov_state(:, i) = 0.0_dp
      end if
      if (.not. self%assume_centered) self%location(i) = nan()
      if (self%hac_lags > 0) self%buffer(i, 1:self%nbuf) = nan()
   end if
end do
self%is_active = active_row
if (self%hac_lags == 0 .and. .not. all(valid)) then
   if (self%separate_var_corr) then
      call repair_partial_ew_update(self%corr_state, valid, self%obs_count, self%corr_decay)
   else
      call repair_partial_ew_update(self%cov_state, valid, self%obs_count, self%corr_decay)
   end if
end if
end subroutine process_row

function hac_outer(self, ret) result(outer)
class(regime_adjusted_ew_covariance), intent(in) :: self
real(kind=dp), intent(in) :: ret(:)
real(kind=dp), allocatable :: outer(:, :), past(:), cross(:, :)
real(kind=dp) :: wj
integer :: p, j
p = size(ret)
outer = spread(ret, 2, p)*spread(ret, 1, p)
if (self%hac_lags == 0) return
do j = 1, self%nbuf
   wj = 1.0_dp - real(j, dp)/(self%hac_lags + 1)
   past = self%buffer(:, self%nbuf - j + 1)
   where (is_nan(past)) past = 0.0_dp
   cross = spread(ret, 2, p)*spread(past, 1, p)
   outer = outer + wj*(cross + transpose(cross))
end do
end function hac_outer

subroutine update_var_corr(self, outer, valid)
class(regime_adjusted_ew_covariance), intent(inout) :: self
real(kind=dp), intent(in) :: outer(:, :)
logical, intent(in) :: valid(:)
real(kind=dp), allocatable :: hv(:), inv(:), os(:, :)
logical, allocatable :: pv(:, :)
integer :: p, i
p = size(valid)
allocate (hv(p), inv(p))
do i = 1, p
   hv(i) = max(outer(i, i), 0.0_dp)
end do
where (valid) self%var = self%decay*self%var + (1.0_dp - self%decay)*hv
if (.not. any(valid)) return
inv = 0.0_dp
where (valid .and. self%var > numerical_threshold) &
   inv = sqrt(max(1.0_dp - self%decay**self%obs_count, bias_floor)/self%var)
os = outer*spread(inv, 1, p)*spread(inv, 2, p)
pv = spread(valid, 2, p) .and. spread(valid, 1, p)
where (pv)
   self%corr_state = self%corr_decay*self%corr_state + (1.0_dp - self%corr_decay)*os
   self%pair_obs_count = self%pair_obs_count + 1
end where
end subroutine update_var_corr

subroutine update_regime(self, ret, valid, estimation_row)
class(regime_adjusted_ew_covariance), intent(inout) :: self
real(kind=dp), intent(in) :: ret(:)
logical, intent(in) :: valid(:)
logical, intent(in), optional :: estimation_row(:)
real(kind=dp), allocatable :: raw_var(:), ra(:), cov(:, :), w(:, :), stats(:), tv(:), rs(:)
logical, allocatable :: rv(:), keep(:)
integer, allocatable :: idx(:)
real(kind=dp) :: kappa, denom, transformed, pi, sv(1)
integer :: p, n_active, min_active, i, k, ierr
p = size(ret)
pi = acos(-1.0_dp)
allocate (raw_var(p))
if (self%separate_var_corr) then
   raw_var = self%var
else
   do i = 1, p
      raw_var(i) = self%cov_state(i, i)
   end do
end if
rv = valid .and. self%is_active .and. self%obs_count >= self%min_obs .and. &
   raw_var > numerical_threshold
if (present(estimation_row)) rv = rv .and. estimation_row
n_active = count(rv)
min_active = 1
if (self%regime_target == regime_target_mahalanobis) min_active = 2
if (n_active < min_active) return
idx = pack([(i, i=1, p)], rv)
ra = ret(idx)
cov = cov_for_regime(self, idx)
select case (self%regime_target)
case (regime_target_mahalanobis)
   sv(1) = squared_mahalanobis_dist(ra, cov, stat=ierr)
   if (ierr /= skf_ok) return
   stats = sv
case (regime_target_diagonal)
   stats = [squared_standardized_euclidean_dist(ra, cov)]
case default
   if (allocated(self%wnorm)) then
      w = self%wnorm(:, idx)
      rs = sum(w, dim=2)
      keep = rs > 0.0_dp
      if (.not. any(keep)) return
      w = w(pack([(k, k=1, size(keep))], keep), :)
      rs = sum(w, dim=2)
      w = w/spread(rs, 2, n_active)
   else
      w = reshape(inverse_volatility_weights(cov), [1, n_active])
   end if
   allocate (stats(size(w, 1)))
   do k = 1, size(w, 1)
      stats(k) = n_active*dot_product(w(k, :), ra)**2/ &
         max(dot_product(matmul(w(k, :), cov), w(k, :)), numerical_threshold)
   end do
end select
if (self%regime_target == regime_target_portfolio) then
   kappa = log(real(n_active, dp)) + digamma(0.5_dp) + log(2.0_dp)
else
   kappa = digamma(0.5_dp*n_active) + log(2.0_dp)
end if
select case (self%regime_method)
case (regime_method_rms)
   tv = stats/n_active
case (regime_method_first_moment)
   if (self%regime_target == regime_target_portfolio) then
      denom = sqrt(real(n_active, dp))*sqrt(2.0_dp/pi)
   else
      denom = sqrt(2.0_dp)*exp(log_gamma(0.5_dp*(n_active + 1)) - log_gamma(0.5_dp*n_active))
   end if
   tv = sqrt(max(stats, 0.0_dp))/denom
case default
   tv = log(max(stats, numerical_threshold)) - kappa
end select
transformed = sum(tv)/size(tv)
if (self%n_regime_observations == 0) then
   self%regime_state = transformed
else
   self%regime_state = self%regime_decay*self%regime_state + &
      (1.0_dp - self%regime_decay)*transformed
end if
self%n_regime_observations = self%n_regime_observations + 1
end subroutine update_regime

end module skf_covariance_regime

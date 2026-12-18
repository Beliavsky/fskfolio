!> Translation of skfolio/moments/expected_returns: _empirical_mu.py, _ew_mu.py,
!> _shrunk_mu.py and _equilibrium_mu.py (EmpiricalMu, EWMu with NaN-aware partial_fit,
!> ShrunkMu with James-Stein, Bayes-Stein and Bodnar-Okhrin-Parolya shrinkage, EquilibriumMu).
module skf_expected_returns
use skf_kinds, only: dp, nan, is_nan, raise_error, skf_ok, skf_value_error
use skf_linalg, only: inverse
use skf_linalg_extra, only: eigvalsh
use skf_stats, only: failed
use skf_moments_base, only: base_mu_estimator, base_covariance_estimator, window_start, &
   half_life_to_decay_factor, ew_min_observations
use skf_covariance, only: empirical_covariance
implicit none
private
public :: empirical_mu, ew_mu, shrunk_mu, equilibrium_mu, shrunk_mu_james_stein, &
   shrunk_mu_bayes_stein, shrunk_mu_bodnar_okhrin

! ShrunkMuMethods
integer, parameter :: shrunk_mu_james_stein = 1, shrunk_mu_bayes_stein = 2, &
   shrunk_mu_bodnar_okhrin = 3

!> EmpiricalMu: historical mean (of the last window_size observations; 0 = all)
type, extends(base_mu_estimator) :: empirical_mu
   integer :: window_size = 0
contains
   procedure :: fit => empirical_mu_fit
end type empirical_mu

!> EWMu: exponentially weighted mean with bias correction, warm-up and NaN handling
type, extends(base_mu_estimator) :: ew_mu
   real(kind=dp) :: half_life = 40.0_dp
   integer :: min_observations = 0   !< 0 (None) uses int(half_life)
   integer :: window_size = 0        !< 0 (None) uses all observations (first call only)
   real(kind=dp) :: decay = 0.0_dp
   integer :: min_obs = 1
   real(kind=dp), allocatable :: state(:)
   logical, allocatable :: is_active(:)
   integer, allocatable :: obs_count(:)
contains
   procedure :: fit => ew_mu_fit
   procedure :: partial_fit => ew_mu_partial_fit
end type ew_mu

!> ShrunkMu: alpha sample_mean + beta target, target the grand mean or the
!> volatility-weighted grand mean
type, extends(base_mu_estimator) :: shrunk_mu
   class(base_covariance_estimator), allocatable :: covariance_estimator
   logical :: vol_weighted_target = .false.
   integer :: method = shrunk_mu_james_stein
   real(kind=dp), allocatable :: mu_target(:)
   real(kind=dp) :: alpha = 0.0_dp, beta = 0.0_dp
contains
   procedure :: fit => shrunk_mu_fit
end type shrunk_mu

!> EquilibriumMu: risk_aversion Sigma w (w = weights, default 1/n)
type, extends(base_mu_estimator) :: equilibrium_mu
   real(kind=dp) :: risk_aversion = 1.0_dp
   real(kind=dp), allocatable :: weights(:)
   class(base_covariance_estimator), allocatable :: covariance_estimator
contains
   procedure :: fit => equilibrium_mu_fit
end type equilibrium_mu

contains

subroutine empirical_mu_fit(self, x, stat, y, sample_weight, active_mask)
class(empirical_mu), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: y(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
logical, intent(in), optional :: active_mask(:, :)
integer :: i0
if (present(stat)) stat = skf_ok
self%n_features_in = size(x, 2)
i0 = window_start(size(x, 1), self%window_size)
self%mu = sum(x(i0:, :), dim=1)/(size(x, 1) - i0 + 1)
end subroutine empirical_mu_fit

subroutine ew_mu_fit(self, x, stat, y, sample_weight, active_mask)
class(ew_mu), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: y(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
logical, intent(in), optional :: active_mask(:, :)
if (allocated(self%mu)) deallocate (self%mu)
call self%partial_fit(x, stat, active_mask)
end subroutine ew_mu_fit

!> incremental update (NaN with active_mask true: holiday, frozen; active_mask false:
!> inactive, state reset and output NaN)
subroutine ew_mu_partial_fit(self, x, stat, active_mask)
class(ew_mu), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
logical, intent(in), optional :: active_mask(:, :)
real(kind=dp), allocatable :: w(:), mu(:)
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
if (.not. allocated(self%mu)) then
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
else if (p /= self%n_features_in) then
   call raise_error(skf_value_error, 'X has a different number of assets than during fit', stat)
   return
end if
if (present(active_mask)) then
   do t = i0, size(x, 1)
      call process_row(self, x(t, :), active_mask(t, :))
   end do
else if (.not. any(is_nan(x(i0:, :)))) then
   nobs = size(x, 1) - i0 + 1
   allocate (w(nobs))
   do t = 1, nobs
      w(t) = (1.0_dp - self%decay)*self%decay**(nobs - t)
   end do
   self%state = self%state*self%decay**nobs + matmul(w, x(i0:, :))
   self%obs_count = self%obs_count + nobs
   self%is_active = .true.
else
   allocate (all_active(p))
   all_active = .true.
   do t = i0, size(x, 1)
      call process_row(self, x(t, :), all_active)
   end do
end if
mu = self%state
where (self%obs_count > 0) mu = mu/max(1.0_dp - self%decay**self%obs_count, 1.0e-15_dp)
where (.not. self%is_active .or. self%obs_count < self%min_obs) mu = nan()
call move_alloc(mu, self%mu)
end subroutine ew_mu_partial_fit

subroutine process_row(self, returns, active_row)
class(ew_mu), intent(inout) :: self
real(kind=dp), intent(in) :: returns(:)
logical, intent(in) :: active_row(:)
logical, allocatable :: valid(:)
valid = .not. is_nan(returns) .and. active_row
where (valid) self%obs_count = self%obs_count + 1
where (self%is_active .and. .not. active_row)
   self%state = 0.0_dp
   self%obs_count = 0
end where
self%is_active = active_row
where (valid) self%state = self%decay*self%state + (1.0_dp - self%decay)*returns
end subroutine process_row

subroutine shrunk_mu_fit(self, x, stat, y, sample_weight, active_mask)
class(shrunk_mu), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: y(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
logical, intent(in), optional :: active_mask(:, :)
real(kind=dp), allocatable :: cov(:, :), sample_mu(:), cov_inv(:, :), ev(:), d(:)
real(kind=dp) :: sq, b, u, v, w
integer :: n, p
if (present(stat)) stat = skf_ok
if (self%method < 1 .or. self%method > 3) then
   call raise_error(skf_value_error, '`method` must be of type ShrunkMuMethods', stat)
   return
end if
if (.not. allocated(self%covariance_estimator)) &
   allocate (empirical_covariance :: self%covariance_estimator)
call self%covariance_estimator%fit(x, stat, y, sample_weight, active_mask)
if (failed(stat)) return
n = size(x, 1)
p = size(x, 2)
self%n_features_in = p
cov = self%covariance_estimator%covariance
sample_mu = sum(x, dim=1)/n
if (self%vol_weighted_target .or. self%method /= shrunk_mu_james_stein) cov_inv = inverse(cov)
if (self%vol_weighted_target) then
   self%mu_target = spread(dot_product(sum(cov_inv, dim=2), sample_mu)/sum(cov_inv), 1, p)
else
   self%mu_target = spread(sum(sample_mu)/p, 1, p)
end if
d = sample_mu - self%mu_target
select case (self%method)
case (shrunk_mu_james_stein)
   sq = sum(d**2)
   if (sq == 0.0_dp) then
      self%beta = 0.0_dp
   else
      ev = eigvalsh(cov)
      b = (sum(ev) - 2.0_dp*maxval(ev))/sq/n
      self%beta = min(max(b, 0.0_dp), 1.0_dp)
   end if
   self%alpha = 1.0_dp - self%beta
case (shrunk_mu_bayes_stein)
   self%beta = (p + 2)/(n*dot_product(d, matmul(cov_inv, d)) + (p + 2))
   self%alpha = 1.0_dp - self%beta
case (shrunk_mu_bodnar_okhrin)
   u = dot_product(sample_mu, matmul(cov_inv, sample_mu))
   v = dot_product(sample_mu, matmul(cov_inv, self%mu_target))
   w = dot_product(self%mu_target, matmul(cov_inv, self%mu_target))
   self%alpha = ((u - real(p, dp)/(n - p))*w - v**2)/(u*w - v**2)
   self%beta = (1.0_dp - self%alpha)*v/w
end select
self%mu = self%alpha*sample_mu + self%beta*self%mu_target
end subroutine shrunk_mu_fit

subroutine equilibrium_mu_fit(self, x, stat, y, sample_weight, active_mask)
class(equilibrium_mu), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: y(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
logical, intent(in), optional :: active_mask(:, :)
real(kind=dp), allocatable :: w(:)
integer :: p
if (present(stat)) stat = skf_ok
if (.not. allocated(self%covariance_estimator)) &
   allocate (empirical_covariance :: self%covariance_estimator)
call self%covariance_estimator%fit(x, stat, y, sample_weight, active_mask)
if (failed(stat)) return
p = size(x, 2)
self%n_features_in = p
if (allocated(self%weights)) then
   if (size(self%weights) /= p) then
      call raise_error(skf_value_error, 'weights must have n_assets elements', stat)
      return
   end if
   w = self%weights
else
   allocate (w(p))
   w = 1.0_dp/p
end if
self%mu = self%risk_aversion*matmul(self%covariance_estimator%covariance, w)
end subroutine equilibrium_mu_fit

end module skf_expected_returns

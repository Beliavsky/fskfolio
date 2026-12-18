!> Translation of skfolio/moments/expected_returns/_base.py, skfolio/moments/covariance/_base.py,
!> skfolio/moments/covariance/_utils.py and skfolio/moments/variance/_base.py: the abstract
!> estimator types of the moments (expected returns, covariance, variance), the shared
!> covariance post-processing (sanity check, peeling of non-finite blocks, nearest positive
!> definite repair), the Gaussian score and Mahalanobis distance of fitted covariances, the
!> repair of partial exponentially weighted updates, and small shared helpers
!> (apply_window_size, half_life_to_decay_factor).
module skf_moments_base
use skf_kinds, only: dp, nan, is_nan, is_finite, raise_error, skf_warn, skf_ok, skf_value_error
use skf_linalg, only: cholesky
use skf_stats, only: cov_nearest, safe_cholesky, squared_mahalanobis_dist, &
   squared_mahalanobis_dist_from_cholesky, is_cholesky_dec, failed
implicit none
private
public :: base_mu_estimator, base_covariance_estimator, base_variance_estimator, &
   window_start, half_life_to_decay_factor, repair_partial_ew_update, is_ew_state_psd, &
   reduce_to_finite_active_block, ew_min_observations

!> base type of the expected returns estimators (skfolio BaseMu)
type, abstract :: base_mu_estimator
   real(kind=dp), allocatable :: mu(:)   !< estimated expected returns (n_assets)
   integer :: n_features_in = 0          !< number of assets seen during fit
contains
   procedure(mu_fit), deferred :: fit
end type base_mu_estimator

!> base type of the covariance estimators (skfolio BaseCovariance). assume_centered is
!> declared by each estimator, since its default differs between them.
type, abstract :: base_covariance_estimator
   logical :: nearest = .true.              !< replace by the nearest positive definite matrix
   logical :: higham = .false.              !< use Higham (2002) instead of eigenvalue clipping
   integer :: higham_max_iteration = 100    !< maximum iterations of Higham's algorithm
   real(kind=dp), allocatable :: covariance(:, :) !< estimated covariance
   real(kind=dp), allocatable :: location(:) !< estimated location (mean), if the estimator has one
   integer :: n_features_in = 0             !< number of assets seen during fit
contains
   procedure(covariance_fit), deferred :: fit
   procedure :: set_covariance
   procedure :: sanity_check
   procedure :: score
   procedure :: mahalanobis
end type base_covariance_estimator

!> base type of the variance estimators (skfolio BaseVariance)
type, abstract :: base_variance_estimator
   real(kind=dp), allocatable :: variance(:) !< estimated variances
   real(kind=dp), allocatable :: location(:) !< estimated location
   integer :: n_features_in = 0
contains
   procedure(variance_fit), deferred :: fit
end type base_variance_estimator

abstract interface
   !> fit on returns x(n_observations, n_assets); y is ignored (API consistency),
   !> sample_weight and active_mask are routed to estimators that use them
   subroutine mu_fit(self, x, stat, y, sample_weight, active_mask)
      import :: base_mu_estimator, dp
      class(base_mu_estimator), intent(inout) :: self
      real(kind=dp), intent(in) :: x(:, :)
      integer, intent(out), optional :: stat
      real(kind=dp), intent(in), optional :: y(:, :)
      real(kind=dp), intent(in), optional :: sample_weight(:)
      logical, intent(in), optional :: active_mask(:, :)
   end subroutine mu_fit

   !> fit on returns x(n_observations, n_assets). Optional inputs used by some estimators:
   !> sample_weight (EmpiricalCovariance), active_mask (EW estimators), estimation_mask
   !> (RegimeAdjustedEWCovariance), implied_vol (ImpliedCovariance); y is ignored.
   subroutine covariance_fit(self, x, stat, y, sample_weight, active_mask, estimation_mask, &
      implied_vol)
      import :: base_covariance_estimator, dp
      class(base_covariance_estimator), intent(inout) :: self
      real(kind=dp), intent(in) :: x(:, :)
      integer, intent(out), optional :: stat
      real(kind=dp), intent(in), optional :: y(:, :)
      real(kind=dp), intent(in), optional :: sample_weight(:)
      logical, intent(in), optional :: active_mask(:, :), estimation_mask(:, :)
      real(kind=dp), intent(in), optional :: implied_vol(:, :)
   end subroutine covariance_fit

   subroutine variance_fit(self, x, stat, y, active_mask, estimation_mask)
      import :: base_variance_estimator, dp
      class(base_variance_estimator), intent(inout) :: self
      real(kind=dp), intent(in) :: x(:, :)
      integer, intent(out), optional :: stat
      real(kind=dp), intent(in), optional :: y(:, :)
      logical, intent(in), optional :: active_mask(:, :), estimation_mask(:, :)
   end subroutine variance_fit
end interface

contains

!> first row kept by apply_window_size: the last window_size rows (all if window_size <= 0,
!> i.e. None, or window_size >= n)
pure integer function window_start(n, window_size)
integer, intent(in) :: n, window_size
window_start = 1
if (window_size > 0 .and. window_size < n) window_start = n - window_size + 1
end function window_start

!> decay factor lambda = 2^(-1/half_life)
real(kind=dp) function half_life_to_decay_factor(half_life, stat) result(decay)
real(kind=dp), intent(in) :: half_life
integer, intent(out), optional :: stat
if (present(stat)) stat = skf_ok
decay = 0.0_dp
if (.not. (is_finite(half_life) .and. half_life > 0.0_dp)) then
   call raise_error(skf_value_error, 'half_life must be a finite positive number', stat)
   return
end if
decay = 2.0_dp**(-1.0_dp/half_life)
if (decay == 1.0_dp) call raise_error(skf_value_error, &
   'half_life is too large: its new observation weight rounds to zero.', stat)
end function half_life_to_decay_factor

!> validated minimum number of observations of the EW estimators: min_observations if
!> positive (None is 0), otherwise max(1, int(half_life))
integer function ew_min_observations(min_observations, half_life, stat) result(m)
integer, intent(in) :: min_observations
real(kind=dp), intent(in) :: half_life
integer, intent(out), optional :: stat
if (present(stat)) stat = skf_ok
if (.not. half_life > 0.0_dp) then
   call raise_error(skf_value_error, 'half_life must be positive', stat)
   m = 1
   return
end if
if (min_observations == 0) then
   m = max(1, int(half_life))
else if (min_observations < 1) then
   call raise_error(skf_value_error, 'min_observations must be >= 1', stat)
   m = 1
else
   m = min_observations
end if
end function ew_min_observations

!> error if a finite variance is below 1e-15 (NaN variances are skipped)
subroutine sanity_check(self, covariance, stat)
class(base_covariance_estimator), intent(in) :: self
real(kind=dp), intent(in) :: covariance(:, :)
integer, intent(out), optional :: stat
character(len=:), allocatable :: msg
character(len=12) :: buf
integer :: i
if (present(stat)) stat = skf_ok
msg = ''
do i = 1, size(covariance, 1)
   if (is_finite(covariance(i, i)) .and. covariance(i, i) < 1.0e-15_dp) then
      write (buf, '(i0)') i
      msg = msg//' '//trim(buf)
   end if
end do
if (len(msg) > 0) call raise_error(skf_value_error, &
   'The following assets indices have a non positive variance:'//msg, stat)
end subroutine sanity_check

!> checks, nearest positive definite repair of the finite active block (if nearest) and
!> storage of the covariance (skfolio BaseCovariance._set_covariance)
subroutine set_covariance(self, covariance, stat)
class(base_covariance_estimator), intent(inout) :: self
real(kind=dp), intent(in) :: covariance(:, :)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: cov(:, :), sub(:, :)
logical, allocatable :: active(:)
integer, allocatable :: idx(:)
integer :: i, n
logical :: finite_block
if (present(stat)) stat = skf_ok
call self%sanity_check(covariance, stat)
if (failed(stat)) return
cov = covariance
n = size(cov, 1)
allocate (active(n))
do i = 1, n
   active(i) = is_finite(cov(i, i))
end do
idx = pack([(i, i=1, n)], active)
finite_block = .true.
if (size(idx) > 0) finite_block = all(is_finite(cov(idx, idx)))
if (.not. finite_block) then
   call skf_warn('Covariance has a non-finite entry between two assets with finite '// &
      'variances (e.g. no overlapping returns). Peeling assets until the active block is '// &
      'fully finite.')
   call reduce_to_finite_active_block(cov)
   do i = 1, n
      active(i) = is_finite(cov(i, i))
   end do
   idx = pack([(i, i=1, n)], active)
end if
if (self%nearest .and. size(idx) > 0) then
   if (size(idx) == n) then
      cov = cov_nearest(cov, higham=self%higham, &
         higham_max_iteration=self%higham_max_iteration, warn=.true., stat=stat)
      if (failed(stat)) return
   else
      sub = cov_nearest(cov(idx, idx), higham=self%higham, &
         higham_max_iteration=self%higham_max_iteration, warn=.true., stat=stat)
      if (failed(stat)) return
      cov(idx, idx) = sub
   end if
end if
call move_alloc(cov, self%covariance)
end subroutine set_covariance

!> drop assets (largest count of non-finite entries with other active assets first, ties
!> to the smallest index) until the finite-diagonal block is fully finite; dropped assets
!> get NaN rows and columns
subroutine reduce_to_finite_active_block(covariance)
real(kind=dp), intent(inout) :: covariance(:, :)
logical, allocatable :: active(:), nonfinite(:, :)
integer, allocatable :: idx(:), damage(:)
integer :: i, n
n = size(covariance, 1)
allocate (active(n))
do i = 1, n
   active(i) = is_finite(covariance(i, i))
end do
nonfinite = .not. is_finite(covariance)
do
   idx = pack([(i, i=1, n)], active)
   if (size(idx) == 0) exit
   damage = count(nonfinite(idx, idx), dim=2)
   if (maxval(damage) == 0) exit
   active(idx(maxloc(damage, dim=1))) = .false.
end do
do i = 1, n
   if (.not. active(i)) then
      covariance(i, :) = nan()
      covariance(:, i) = nan()
   end if
end do
end subroutine reduce_to_finite_active_block

!> assets usable for inference (finite fitted variance and finite location) and the
!> matching covariance block and mean
subroutine inference_block(self, mask, cov, mean, has_mean, stat)
class(base_covariance_estimator), intent(in) :: self
logical, allocatable, intent(out) :: mask(:)
real(kind=dp), allocatable, intent(out) :: cov(:, :), mean(:)
logical, intent(out) :: has_mean
integer, intent(out), optional :: stat
integer, allocatable :: idx(:)
integer :: i, n
if (present(stat)) stat = skf_ok
n = size(self%covariance, 1)
allocate (mask(n))
do i = 1, n
   mask(i) = is_finite(self%covariance(i, i))
end do
has_mean = allocated(self%location)
if (has_mean) mask = mask .and. is_finite(self%location)
if (.not. any(mask)) then
   call raise_error(skf_value_error, 'No finite fitted assets available for inference.', stat)
   return
end if
idx = pack([(i, i=1, n)], mask)
cov = self%covariance(idx, idx)
if (has_mean) then
   mean = self%location(idx)
else
   allocate (mean(size(idx)))
   mean = 0.0_dp
end if
end subroutine inference_block

!> mean Gaussian log-likelihood of the rows of x_test under the fitted model; NaN entries
!> are handled by scoring each row on its observed coordinates
real(kind=dp) function score(self, x_test, stat) result(s)
class(base_covariance_estimator), intent(in) :: self
real(kind=dp), intent(in) :: x_test(:, :)
integer, intent(out), optional :: stat
logical, allocatable :: mask(:), obs(:)
real(kind=dp), allocatable :: cov(:, :), mean(:), x(:, :), l(:, :), d2(:), rows(:)
integer, allocatable :: idx(:), oi(:)
logical :: has_mean
real(kind=dp) :: log2pi, logdet_
integer :: i, t, nr
s = nan()
log2pi = log(2.0_dp*acos(-1.0_dp))
call inference_block(self, mask, cov, mean, has_mean, stat)
if (failed(stat)) return
idx = pack([(i, i=1, size(mask))], mask)
x = x_test(:, idx)
if (all(is_finite(x))) then
   l = safe_cholesky(cov, stat=stat)
   if (failed(stat)) return
   d2 = squared_mahalanobis_dist_from_cholesky(x, l, mean)
   logdet_ = 0.0_dp
   do i = 1, size(l, 1)
      logdet_ = logdet_ + log(l(i, i))
   end do
   s = 0.5_dp*(-2.0_dp*logdet_ - sum(d2)/size(d2) - size(idx)*log2pi)
   return
end if
allocate (rows(size(x, 1)))
rows = nan()
do t = 1, size(x, 1)
   obs = is_finite(x(t, :))
   if (.not. any(obs)) cycle
   oi = pack([(i, i=1, size(obs))], obs)
   l = safe_cholesky(cov(oi, oi), stat=stat)
   if (failed(stat)) return
   d2 = squared_mahalanobis_dist_from_cholesky(reshape(x(t, oi), [1, size(oi)]), l, mean(oi))
   logdet_ = 0.0_dp
   do i = 1, size(l, 1)
      logdet_ = logdet_ + log(l(i, i))
   end do
   rows(t) = 0.5_dp*(-2.0_dp*logdet_ - d2(1) - size(oi)*log2pi)
end do
nr = count(.not. is_nan(rows))
if (nr == 0) then
   call raise_error(skf_value_error, 'X_test has no row with any finite retained observation.', &
      stat)
   return
end if
s = sum(rows, mask=.not. is_nan(rows))/nr
end function score

!> squared Mahalanobis distances of the rows of x under the fitted covariance and location;
!> rows with NaN are evaluated on their observed coordinates (NaN if none)
function mahalanobis(self, x, stat) result(d2)
class(base_covariance_estimator), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: d2(:)
logical, allocatable :: mask(:), obs(:)
real(kind=dp), allocatable :: cov(:, :), mean(:), xm(:, :)
integer, allocatable :: idx(:), oi(:)
logical :: has_mean
integer :: i, t
allocate (d2(size(x, 1)))
d2 = nan()
call inference_block(self, mask, cov, mean, has_mean, stat)
if (failed(stat)) return
idx = pack([(i, i=1, size(mask))], mask)
xm = x(:, idx)
if (all(is_finite(xm))) then
   d2 = squared_mahalanobis_dist(xm, cov, mean, stat=stat)
   return
end if
do t = 1, size(xm, 1)
   obs = is_finite(xm(t, :))
   if (.not. any(obs)) cycle
   oi = pack([(i, i=1, size(obs))], obs)
   d2(t) = squared_mahalanobis_dist(xm(t, oi), cov(oi, oi), mean(oi), stat=stat)
   if (failed(stat)) return
end do
if (all(is_nan(d2))) call raise_error(skf_value_error, &
   'X has no row with any finite retained observation.', stat)
end function mahalanobis

!> repair an indefinite partial exponentially weighted update: if the state restricted to
!> assets with history is not positive semidefinite, scale the cross block between valid
!> assets and missing assets with history by sqrt(decay)
subroutine repair_partial_ew_update(state, valid, obs_count, decay)
real(kind=dp), intent(inout) :: state(:, :)
logical, intent(in) :: valid(:)
integer, intent(in) :: obs_count(:)
real(kind=dp), intent(in) :: decay
logical, allocatable :: has_obs(:), missing(:)
integer, allocatable :: vi(:), mi(:)
integer :: i, n
n = size(valid)
has_obs = obs_count > 0
missing = has_obs .and. .not. valid
if (.not. any(missing) .or. .not. any(valid)) return
if (is_ew_state_psd(state, has_obs)) return
vi = pack([(i, i=1, n)], valid)
mi = pack([(i, i=1, n)], missing)
state(vi, mi) = state(vi, mi)*sqrt(decay)
state(mi, vi) = transpose(state(vi, mi))
end subroutine repair_partial_ew_update

!> Cholesky test of the EW state block of assets with observations, after a relative
!> diagonal shift of 64 n eps (floored at tiny)
logical function is_ew_state_psd(state, has_observations) result(ok)
real(kind=dp), intent(in) :: state(:, :)
logical, intent(in) :: has_observations(:)
real(kind=dp), allocatable :: block(:, :)
integer, allocatable :: idx(:)
real(kind=dp) :: tol
integer :: i
idx = pack([(i, i=1, size(has_observations))], has_observations)
block = state(idx, idx)
tol = 64*epsilon(1.0_dp)*size(idx)
do i = 1, size(idx)
   block(i, i) = max(block(i, i)*(1.0_dp + tol), tiny(1.0_dp))
end do
ok = is_cholesky_dec(block)
end function is_ew_state_psd

end module skf_moments_base

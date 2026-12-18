!> Translation of skfolio/prior/_empirical.py: EmpiricalPrior, the prior made of a mu estimator
!> and a covariance estimator (empirical ones by default), optionally on log returns scaled to
!> an investment horizon (is_log_normal), with the return scenarios kept for the optimizers
!> (missing returns of investable assets are filled with zeros).
module skf_empirical_prior
use skf_kinds, only: dp, is_nan, is_finite, raise_error, skf_value_error, skf_warn
use skf_prior_base, only: base_prior, return_distribution, make_return_distribution
use skf_moments_base, only: base_mu_estimator, base_covariance_estimator
use skf_expected_returns, only: empirical_mu, ew_mu
use skf_covariance, only: empirical_covariance
use skf_covariance_ew, only: ew_covariance
use skf_covariance_regime, only: regime_adjusted_ew_covariance
implicit none
private
public :: empirical_prior

type, extends(base_prior) :: empirical_prior
   class(base_mu_estimator), allocatable :: mu_estimator           !< default EmpiricalMu
   class(base_covariance_estimator), allocatable :: covariance_estimator !< default Empirical
   logical :: is_log_normal = .false.
   real(kind=dp) :: investment_horizon = 0.0_dp   !< required (> 0) when is_log_normal
   integer :: max_history = 0                     !< 0: keep all observations (partial_fit)
   real(kind=dp), allocatable :: returns_buffer(:, :)
contains
   procedure :: fit => ep_fit
   procedure :: partial_fit => ep_partial_fit
end type empirical_prior

contains

subroutine ep_fit(self, x, y, stat)
class(empirical_prior), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out), optional :: stat
if (allocated(self%returns_buffer)) deallocate (self%returns_buffer)
call fit_impl(self, x, y, stat, .false.)
end subroutine ep_fit

!> incremental fit: the moment estimators (EW ones) are updated with partial_fit on the new
!> observations; the return scenarios keep the last max_history observations
subroutine ep_partial_fit(self, x, y, stat)
class(empirical_prior), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out), optional :: stat
call fit_impl(self, x, y, stat, .true.)
end subroutine ep_partial_fit

subroutine fit_impl(self, x, y, stat, partial)
class(empirical_prior), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out), optional :: stat
logical, intent(in) :: partial
real(kind=dp), allocatable :: xf(:, :), mu(:), cov(:, :), rets(:, :), buf(:, :)
integer :: i, j, n
if (present(stat)) stat = 0
if (self%is_log_normal) then
   if (.not. (self%investment_horizon > 0.0_dp)) call raise_error(skf_value_error, &
      '`investment_horizon` must be provided when `is_log_normal` is `True`', stat)
else if (self%investment_horizon /= 0.0_dp) then
   call raise_error(skf_value_error, &
      '`investment_horizon` must be `None` when `is_log_normal` is `False`', stat)
end if
if (self%max_history < 0) call raise_error(skf_value_error, &
   '`max_history` must be a positive integer or None', stat)
if (.not. allocated(self%mu_estimator)) allocate (empirical_mu :: self%mu_estimator)
if (.not. allocated(self%covariance_estimator)) &
   allocate (empirical_covariance :: self%covariance_estimator)
! returns history
if (partial .and. allocated(self%returns_buffer)) then
   buf = vstack(self%returns_buffer, x)
else
   buf = x
end if
if (self%max_history > 0 .and. size(buf, 1) > self%max_history) &
   buf = buf(size(buf, 1) - self%max_history + 1:, :)
self%returns_buffer = buf
xf = x
if (self%is_log_normal) xf = log(1.0_dp + xf)
if (partial) then
   select type (e => self%mu_estimator)
   type is (ew_mu)
      call e%partial_fit(xf)
   class default
      call raise_error(skf_value_error, 'partial_fit requires an estimator supporting it '// &
         '(EWMu)', stat)
      return
   end select
   select type (e => self%covariance_estimator)
   type is (ew_covariance)
      call e%partial_fit(xf)
   type is (regime_adjusted_ew_covariance)
      call e%partial_fit(xf)
   class default
      call raise_error(skf_value_error, 'partial_fit requires an estimator supporting it '// &
         '(EWCovariance, RegimeAdjustedEWCovariance)', stat)
      return
   end select
else
   call self%mu_estimator%fit(xf)
   call self%covariance_estimator%fit(xf)
end if
mu = self%mu_estimator%mu
cov = self%covariance_estimator%covariance
if (self%is_log_normal) then
   mu = mu*self%investment_horizon
   cov = cov*self%investment_horizon
   n = size(mu)
   do i = 1, n
      mu(i) = exp(mu(i) + 0.5_dp*cov(i, i))
   end do
   do j = 1, n
      do i = 1, n
         cov(i, j) = mu(i)*mu(j)*(exp(cov(i, j)) - 1.0_dp)
      end do
   end do
   mu = mu - 1.0_dp
end if
rets = buf
do j = 1, size(rets, 2)
   if (is_finite(mu(j)) .and. is_finite(cov(j, j))) then
      if (any(is_nan(rets(:, j)))) then
         if (count(is_nan(rets(:, j))) > 0.05_dp*size(rets, 1)) call skf_warn( &
            'More than 5% of the return scenarios of an asset are zero-filled missing observations')
         where (is_nan(rets(:, j))) rets(:, j) = 0.0_dp
      end if
   end if
end do
self%return_distribution = make_return_distribution(mu, cov, rets)
contains
function vstack(a, b) result(c)
real(kind=dp), intent(in) :: a(:, :), b(:, :)
real(kind=dp), allocatable :: c(:, :)
allocate (c(size(a, 1) + size(b, 1), size(a, 2)))
c(1:size(a, 1), :) = a
c(size(a, 1) + 1:, :) = b
end function vstack
end subroutine fit_impl

end module skf_empirical_prior

!> Translation of skfolio/prior/_base.py and prior/_model/_return_distribution.py:
!> the ReturnDistribution produced by prior estimators and their abstract base type.
module skf_prior_base
use skf_kinds, only: dp, is_finite, raise_error, skf_value_error
use skf_covariance_sqrt, only: covariance_sqrt, make_covariance_sqrt
implicit none
private
public :: return_distribution, base_prior, base_factor_structure, make_return_distribution

!> abstract factor structure attached to a return distribution (implemented by the factor
!> model of skf_factor_model): a square root of the covariance B such that cov = B B'
type, abstract :: base_factor_structure
contains
   procedure(sqrt_iface), deferred :: covariance_sqrt
   procedure(select_iface), deferred :: select_assets
   procedure(sqrt_struct_iface), deferred :: covariance_sqrt_struct
   procedure(n_assets_iface), deferred :: n_assets
end type base_factor_structure

abstract interface
   function sqrt_iface(self) result(b)
      import :: base_factor_structure, dp
      class(base_factor_structure), intent(in) :: self
      real(kind=dp), allocatable :: b(:, :)
   end function sqrt_iface
   !> the structure restricted to the assets where mask is true; slim drops the heavy
   !> time-series diagnostics not needed by optimizers
   subroutine select_iface(self, mask, out, slim)
      import :: base_factor_structure
      class(base_factor_structure), intent(in) :: self
      logical, intent(in) :: mask(:)
      class(base_factor_structure), allocatable, intent(out) :: out
      logical, intent(in), optional :: slim
   end subroutine select_iface
   !> structured square root (CovarianceSqrt) exploiting the factor structure
   function sqrt_struct_iface(self) result(cs)
      import :: base_factor_structure, covariance_sqrt
      class(base_factor_structure), intent(in) :: self
      type(covariance_sqrt) :: cs
   end function sqrt_struct_iface
   integer function n_assets_iface(self)
      import :: base_factor_structure
      class(base_factor_structure), intent(in) :: self
   end function n_assets_iface
end interface

!> estimated distribution of the asset returns: expected returns, covariance, return scenarios
!> with optional scenario probabilities (sample_weight) and optional factor structure
type :: return_distribution
   real(kind=dp), allocatable :: mu(:)
   real(kind=dp), allocatable :: covariance(:, :)
   real(kind=dp), allocatable :: returns(:, :)
   real(kind=dp), allocatable :: sample_weight(:)
   class(base_factor_structure), allocatable :: factor_model
contains
   procedure :: n_assets => rd_n_assets
   procedure :: investable_mask => rd_investable_mask
   procedure :: n_investable_assets => rd_n_investable_assets
   procedure :: investable_subset => rd_investable_subset
   procedure :: covariance_sqrt => rd_covariance_sqrt
   procedure :: covariance_sqrt_struct => rd_covariance_sqrt_struct
   procedure :: validate => rd_validate
end type return_distribution

!> base type of the prior estimators (EmpiricalPrior, BlackLitterman, FactorModel, ...)
type, abstract :: base_prior
   type(return_distribution) :: return_distribution
contains
   procedure(prior_fit_iface), deferred :: fit
end type base_prior

abstract interface
   !> fit on asset returns x(n_observations, n_assets), with optional factor returns y
   subroutine prior_fit_iface(self, x, y, stat)
      import :: base_prior, dp
      class(base_prior), intent(inout) :: self
      real(kind=dp), intent(in) :: x(:, :)
      real(kind=dp), intent(in), optional :: y(:, :)
      integer, intent(out), optional :: stat
   end subroutine prior_fit_iface
end interface

contains

!> a validated return distribution (sample weights normalized)
function make_return_distribution(mu, covariance, returns, sample_weight) result(rd)
real(kind=dp), intent(in) :: mu(:), covariance(:, :), returns(:, :)
real(kind=dp), intent(in), optional :: sample_weight(:)
type(return_distribution) :: rd
rd%mu = mu
rd%covariance = covariance
rd%returns = returns
if (present(sample_weight)) rd%sample_weight = sample_weight
call rd%validate()
end function make_return_distribution

!> check shapes and normalize the sample weights
subroutine rd_validate(self)
class(return_distribution), intent(inout) :: self
integer :: n
n = size(self%mu)
if (size(self%covariance, 1) /= n .or. size(self%covariance, 2) /= n) &
   call raise_error(skf_value_error, '`covariance` must be of shape (n_assets, n_assets)')
if (size(self%returns, 2) /= n) &
   call raise_error(skf_value_error, '`returns` must be of shape (n_observations, n_assets)')
if (allocated(self%sample_weight)) then
   if (size(self%sample_weight) /= size(self%returns, 1)) call raise_error(skf_value_error, &
      'sample_weight must have one weight per observation')
   if (any(self%sample_weight < 0.0_dp)) call raise_error(skf_value_error, &
      'sample_weight must be non-negative')
   if (abs(sum(self%sample_weight) - 1.0_dp) > 1.001e-5_dp) call raise_error(skf_value_error, &
      'sample_weight must sum to one')
   self%sample_weight = self%sample_weight/sum(self%sample_weight)
end if
if (allocated(self%factor_model)) then
   if (self%factor_model%n_assets() /= n) call raise_error(skf_value_error, &
      '`factor_model` must be defined on the same asset universe as `mu` and `covariance`.')
end if
end subroutine rd_validate

integer function rd_n_assets(self)
class(return_distribution), intent(in) :: self
rd_n_assets = 0
if (allocated(self%mu)) rd_n_assets = size(self%mu)
end function rd_n_assets

!> assets with finite mu and variance (all true when every asset is investable)
function rd_investable_mask(self) result(mask)
class(return_distribution), intent(in) :: self
logical, allocatable :: mask(:)
integer :: i
allocate (mask(size(self%mu)))
do i = 1, size(self%mu)
   mask(i) = is_finite(self%mu(i)) .and. is_finite(self%covariance(i, i))
end do
if (.not. any(mask)) call raise_error(skf_value_error, &
   'All assets are non-investable (NaN in `mu` and/or `covariance` for every asset).')
end function rd_investable_mask

integer function rd_n_investable_assets(self)
class(return_distribution), intent(in) :: self
rd_n_investable_assets = count(self%investable_mask())
end function rd_n_investable_assets

!> the distribution restricted to the investable assets; with slim, heavy diagnostic fields
!> of the factor model (exposures, idiosyncratic returns and variances, benchmark weights)
!> are dropped
function rd_investable_subset(self, slim) result(sub)
class(return_distribution), intent(in) :: self
logical, intent(in), optional :: slim
type(return_distribution) :: sub
logical, allocatable :: mask(:)
integer, allocatable :: idx(:)
integer :: i
logical :: sl
sl = .false.
if (present(slim)) sl = slim
mask = self%investable_mask()
if (all(mask)) then
   if (.not. sl .or. .not. allocated(self%factor_model)) then
      sub = self
   else
      sub%mu = self%mu
      sub%covariance = self%covariance
      sub%returns = self%returns
      if (allocated(self%sample_weight)) sub%sample_weight = self%sample_weight
      call self%factor_model%select_assets(mask, sub%factor_model, slim=.true.)
   end if
   return
end if
idx = pack([(i, i=1, size(mask))], mask)
sub%mu = self%mu(idx)
sub%covariance = self%covariance(idx, idx)
sub%returns = self%returns(:, idx)
if (allocated(self%sample_weight)) sub%sample_weight = self%sample_weight
if (allocated(self%factor_model)) call self%factor_model%select_assets(mask, sub%factor_model, &
   slim=sl)
end function rd_investable_subset

!> structured covariance square root (skfolio's ReturnDistribution.covariance_sqrt): from the
!> factor model when present, otherwise the (ridge-regularized) Cholesky factor
function rd_covariance_sqrt_struct(self) result(cs)
use skf_stats, only: safe_cholesky
class(return_distribution), intent(in) :: self
type(covariance_sqrt) :: cs
if (allocated(self%factor_model)) then
   cs = self%factor_model%covariance_sqrt_struct()
   return
end if
cs = make_covariance_sqrt(a1=safe_cholesky(self%covariance))
end function rd_covariance_sqrt_struct

!> a square root B of the covariance (cov = B B'): from the factor structure when present,
!> otherwise the Cholesky factor (with a small diagonal jitter when it is singular)
function rd_covariance_sqrt(self) result(b)
use skf_linalg, only: cholesky
class(return_distribution), intent(in) :: self
real(kind=dp), allocatable :: b(:, :)
real(kind=dp), allocatable :: c(:, :)
real(kind=dp) :: jitter
logical :: ok
integer :: n, i, k
if (allocated(self%factor_model)) then
   b = self%factor_model%covariance_sqrt()
   return
end if
n = size(self%mu)
allocate (b(n, n))
c = self%covariance
call cholesky(c, b, ok)
jitter = 1.0e-12_dp*max(1.0_dp, maxval([(abs(c(i, i)), i=1, n)]))
k = 0
do while (.not. ok .and. k < 20)
   do i = 1, n
      c(i, i) = c(i, i) + jitter
   end do
   call cholesky(c, b, ok)
   jitter = 10.0_dp*jitter
   k = k + 1
end do
if (.not. ok) call raise_error(skf_value_error, 'covariance is not positive semi-definite')
end function rd_covariance_sqrt

end module skf_prior_base

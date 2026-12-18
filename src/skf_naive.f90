!> Translation of skfolio/optimization/naive/_naive.py: the naive allocations EqualWeighted,
!> InverseVolatility (inverse of the prior's volatilities, default prior EmpiricalPrior) and
!> Random (uniform Dirichlet weights from skf_random's generator, seeded by random_state;
!> numpy's draws cannot be reproduced).
module skf_naive
use skf_kinds, only: dp, is_finite, skf_value_error
use skf_optimization_base, only: base_optimization
use skf_prior_base, only: base_prior
use skf_empirical_prior, only: empirical_prior
use skf_random, only: random_generator
implicit none
private
public :: equal_weighted, inverse_volatility, random

!> equal weights 1/n_assets
type, extends(base_optimization) :: equal_weighted
contains
   procedure :: fit_impl => ew_fit_impl
   procedure :: class_name => ew_class_name
end type equal_weighted

!> weights proportional to the inverse volatilities of the prior's covariance
type, extends(base_optimization) :: inverse_volatility
   class(base_prior), allocatable :: prior_estimator  !< default EmpiricalPrior(); fitted in place
contains
   procedure :: fit_impl => iv_fit_impl
   procedure :: class_name => iv_class_name
end type inverse_volatility

!> random weights drawn uniformly over the simplex (Dirichlet(1, ..., 1))
type, extends(base_optimization) :: random
   !> seed of the generator, applied at the first fit (negative: seeded from the clock)
   integer :: random_state = -1
   type(random_generator) :: rng
   logical :: seeded = .false.
contains
   procedure :: fit_impl => rnd_fit_impl
   procedure :: class_name => rnd_class_name
end type random

contains

function ew_class_name(self) result(s)
class(equal_weighted), intent(in) :: self
character(len=:), allocatable :: s
s = 'EqualWeighted'
end function ew_class_name

function iv_class_name(self) result(s)
class(inverse_volatility), intent(in) :: self
character(len=:), allocatable :: s
s = 'InverseVolatility'
end function iv_class_name

function rnd_class_name(self) result(s)
class(random), intent(in) :: self
character(len=:), allocatable :: s
s = 'Random'
end function rnd_class_name

subroutine ew_fit_impl(self, x, y, stat, errmsg)
class(equal_weighted), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
integer :: n
stat = 0
n = size(x, 2)
allocate (self%weights(n))
self%weights = 1.0_dp/real(n, dp)
end subroutine ew_fit_impl

subroutine iv_fit_impl(self, x, y, stat, errmsg)
class(inverse_volatility), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
real(kind=dp), allocatable :: w(:)
integer :: i, n
stat = 0
if (.not. allocated(self%prior_estimator)) allocate (self%prior_estimator, &
   source=empirical_prior())
call self%prior_estimator%fit(x, y, stat)
if (stat /= 0) then
   errmsg = 'prior estimator fit failed'
   return
end if
n = size(self%prior_estimator%return_distribution%covariance, 1)
allocate (w(n))
do i = 1, n
   w(i) = 1.0_dp/sqrt(self%prior_estimator%return_distribution%covariance(i, i))
end do
w = w/sum(w)
if (.not. all(is_finite(w))) then
   stat = skf_value_error
   errmsg = 'Allocation produced non-finite weights.'
   return
end if
self%weights = w
end subroutine iv_fit_impl

subroutine rnd_fit_impl(self, x, y, stat, errmsg)
class(random), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
real(kind=dp), allocatable :: alpha(:)
stat = 0
if (.not. self%seeded) then
   call self%rng%seed(self%random_state)
   self%seeded = .true.
end if
allocate (alpha(size(x, 2)))
alpha = 1.0_dp
self%weights = self%rng%dirichlet(alpha)
end subroutine rnd_fit_impl

end module skf_naive

!> Translation of skfolio/prior/_opinion_pooling.py: Opinion Pooling, the combination of the
!> scenario probabilities of several expert prior estimators (typically EntropyPooling) by
!> linear pooling (weighted average) or logarithmic pooling (normalized weighted geometric
!> mean), with optional robust opinion probabilities penalizing the divergence of each expert
!> from the consensus. When the opinion probabilities sum to less than one, the remaining
!> mass is given to the uniform distribution.
module skf_opinion_pooling
use skf_kinds, only: dp, is_finite, raise_error, skf_value_error
use skf_prior_base, only: base_prior, make_return_distribution
implicit none
private
public :: opinion_pooling, prior_holder

!> a named expert prior estimator
type :: prior_holder
   character(len=:), allocatable :: name
   class(base_prior), allocatable :: estimator
end type prior_holder

type, extends(base_prior) :: opinion_pooling
   type(prior_holder), allocatable :: estimators(:)
   real(kind=dp), allocatable :: opinion_probabilities(:)  !< default equal
   class(base_prior), allocatable :: prior_estimator       !< optional common prior
   logical :: is_linear_pooling = .true.
   real(kind=dp) :: divergence_penalty = 0.0_dp
   ! fitted
   real(kind=dp), allocatable :: fitted_opinion_probabilities(:) !< opinion_probabilities_
contains
   procedure :: fit => op_fit
end type opinion_pooling

contains

subroutine op_fit(self, x, y, stat)
class(opinion_pooling), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: returns(:, :), op(:), sw(:, :), w(:), u(:), mu(:), cov(:, :)
logical, allocatable :: active(:)
real(kind=dp) :: total, mx, d
integer :: ne, n, i, j, ierr, p
if (present(stat)) stat = 0
if (.not. allocated(self%estimators)) then
   call raise_error(skf_value_error, "Invalid 'estimators' attribute, 'estimators' should be "//&
      'a nonempty sequence of (string, estimator) tuples.', stat)
   return
end if
ne = size(self%estimators)
if (ne == 0) then
   call raise_error(skf_value_error, "Invalid 'estimators' attribute, 'estimators' should be "//&
      'a nonempty sequence of (string, estimator) tuples.', stat)
   return
end if
if (allocated(self%opinion_probabilities)) then
   op = self%opinion_probabilities
   if (size(op) /= ne) then
      call raise_error(skf_value_error, '`opinion_probabilities` length does not match '// &
         'number of estimators.', stat)
      return
   end if
   if (.not. all(is_finite(op)) .or. any(op < 0.0_dp) .or. any(op > 1.0_dp)) then
      call raise_error(skf_value_error, &
         'The entries of `opinion_probabilities` must be between 0 and 1', stat)
      return
   end if
   if (sum(op) > 1.0_dp .and. .not. isclose(sum(op), 1.0_dp)) then
      call raise_error(skf_value_error, 'The entries of `opinion_probabilities` must sum to '//&
         'at most 1; any remaining mass (1-sum) is allocated to the uniform prior.', stat)
      return
   end if
else
   allocate (op(ne))
   op = 1.0_dp/ne
end if
if (allocated(self%prior_estimator)) then
   call self%prior_estimator%fit(x, y, ierr)
   if (ierr /= 0) then
      call raise_error(ierr, 'OpinionPooling: prior estimator fit failed', stat)
      return
   end if
   returns = self%prior_estimator%return_distribution%returns
else
   returns = x
end if
n = size(returns, 1)
p = size(returns, 2)
allocate (sw(ne + 1, n))
do i = 1, ne
   call self%estimators(i)%estimator%fit(returns, stat=ierr)
   if (ierr /= 0) then
      call raise_error(ierr, 'OpinionPooling: estimator '//self%estimators(i)%name// &
         ' fit failed', stat)
      return
   end if
   if (.not. allocated(self%estimators(i)%estimator%return_distribution%sample_weight)) then
      call raise_error(skf_value_error, 'Estimator '//self%estimators(i)%name//' did not '// &
         'produce a `return_distribution_.sample_weight`. OpinionPooling requires each '// &
         'estimator to expose sample weights (e.g. via EntropyPooling).', stat)
      return
   end if
   sw(i, :) = self%estimators(i)%estimator%return_distribution%sample_weight
end do
total = sum(op)
if (isclose(total, 1.0_dp)) then
   op = op/total
   sw = sw(1:ne, :)
else
   op = [op, 1.0_dp - total]
   sw(ne + 1, :) = 1.0_dp/n
end if
! robust opinion probabilities
if (self%divergence_penalty < 0.0_dp) then
   call raise_error(skf_value_error, '`divergence_penalty` cannot be negative', stat)
   return
end if
active = op /= 0.0_dp
if (self%divergence_penalty /= 0.0_dp) then
   w = matmul(op, sw)
   allocate (u(size(op)))
   u = -huge(1.0_dp)
   do i = 1, size(op)
      if (.not. active(i)) cycle
      d = 0.0_dp
      do j = 1, n
         if (sw(i, j) > 0.0_dp) d = d + sw(i, j)*log(sw(i, j)/w(j))
      end do
      u(i) = log(op(i)) - self%divergence_penalty*d
   end do
   mx = maxval(u, mask=active)
   op = 0.0_dp
   where (active) op = exp(u - mx)
   op = op/sum(op)
end if
if (self%is_linear_pooling) then
   w = matmul(op, sw)
else
   if (allocated(u)) deallocate (u)
   allocate (u(n))
   u = 0.0_dp
   do i = 1, size(op)
      if (.not. active(i)) cycle
      u = u + op(i)*log(sw(i, :))
   end do
   mx = maxval(u)
   w = exp(u - mx)
   w = w/sum(w)
end if
self%fitted_opinion_probabilities = op
mu = matmul(w, returns)
allocate (cov(p, p))
d = 1.0_dp - sum(w**2)
do j = 1, p
   do i = 1, j
      cov(i, j) = sum(w*(returns(:, i) - mu(i))*(returns(:, j) - mu(j)))/d
      cov(j, i) = cov(i, j)
   end do
end do
self%return_distribution = make_return_distribution(mu, cov, returns, w)
contains
logical function isclose(a, b)
real(kind=dp), intent(in) :: a, b
isclose = abs(a - b) <= 1.0e-8_dp + 1.0e-5_dp*abs(b)
end function isclose
end subroutine op_fit

end module skf_opinion_pooling

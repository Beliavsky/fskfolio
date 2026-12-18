!> Translation of skfolio/prior/_model/_covariance_sqrt.py: CovarianceSqrt, a matrix square root
!> decomposition of a covariance matrix Sigma = sum_i A_i A_i' + diag(d)^2, suitable for
!> second-order cone constraints || (A_1' w, ..., A_m' w, d * w) ||_2 <= v.
module skf_covariance_sqrt
use skf_kinds, only: dp, raise_error, skf_value_error
implicit none
private
public :: covariance_sqrt, sqrt_component, make_covariance_sqrt

!> one low-rank component A_i of shape (n, k_i)
type :: sqrt_component
   real(kind=dp), allocatable :: a(:, :)
end type sqrt_component

!> Sigma = sum_i A_i A_i' + diag(diagonal)^2
type :: covariance_sqrt
   type(sqrt_component), allocatable :: components(:)
   real(kind=dp), allocatable :: diagonal(:)   !< not allocated when there is no diagonal part
contains
   procedure :: n_assets => cs_n_assets
   procedure :: validate => cs_validate
   procedure :: dense => cs_dense
   procedure :: covariance => cs_covariance
   procedure :: norm => cs_norm
end type covariance_sqrt

contains

!> build and validate a covariance square root from up to two components and a diagonal
function make_covariance_sqrt(a1, a2, diagonal, stat) result(cs)
real(kind=dp), intent(in), optional :: a1(:, :), a2(:, :), diagonal(:)
integer, intent(out), optional :: stat
type(covariance_sqrt) :: cs
integer :: m
m = 0
if (present(a1)) m = m + 1
if (present(a2)) m = m + 1
allocate (cs%components(m))
m = 0
if (present(a1)) then
   m = m + 1
   cs%components(m)%a = a1
end if
if (present(a2)) then
   m = m + 1
   cs%components(m)%a = a2
end if
if (present(diagonal)) cs%diagonal = diagonal
call cs%validate(stat)
end function make_covariance_sqrt

subroutine cs_validate(self, stat)
class(covariance_sqrt), intent(in) :: self
integer, intent(out), optional :: stat
integer :: i, n
if (present(stat)) stat = 0
n = -1
if (.not. allocated(self%components)) then
   if (.not. allocated(self%diagonal)) call raise_error(skf_value_error, &
      'At least one covariance square root component is required.', stat)
   return
end if
if (size(self%components) == 0 .and. .not. allocated(self%diagonal)) then
   call raise_error(skf_value_error, &
      'At least one covariance square root component is required.', stat)
   return
end if
do i = 1, size(self%components)
   if (size(self%components(i)%a, 1) == 0 .or. size(self%components(i)%a, 2) == 0) then
      call raise_error(skf_value_error, 'Covariance square root components cannot be empty.', &
         stat)
      return
   end if
   if (n < 0) then
      n = size(self%components(i)%a, 1)
   else if (size(self%components(i)%a, 1) /= n) then
      call raise_error(skf_value_error, &
         'Covariance square root components must have matching row counts.', stat)
      return
   end if
end do
if (allocated(self%diagonal)) then
   if (size(self%diagonal) == 0) then
      call raise_error(skf_value_error, 'Covariance square root diagonal cannot be empty.', stat)
   else if (n >= 0 .and. size(self%diagonal) /= n) then
      call raise_error(skf_value_error, &
         'Covariance square root diagonal must match component row counts.', stat)
   end if
end if
end subroutine cs_validate

integer function cs_n_assets(self)
class(covariance_sqrt), intent(in) :: self
cs_n_assets = 0
if (allocated(self%components)) then
   if (size(self%components) > 0) then
      cs_n_assets = size(self%components(1)%a, 1)
      return
   end if
end if
if (allocated(self%diagonal)) cs_n_assets = size(self%diagonal)
end function cs_n_assets

!> dense square root B = [A_1, ..., A_m, diag(d)] with Sigma = B B'
function cs_dense(self) result(b)
class(covariance_sqrt), intent(in) :: self
real(kind=dp), allocatable :: b(:, :)
integer :: n, k, i, j
n = self%n_assets()
k = 0
if (allocated(self%components)) then
   do i = 1, size(self%components)
      k = k + size(self%components(i)%a, 2)
   end do
end if
if (allocated(self%diagonal)) k = k + n
allocate (b(n, k))
b = 0.0_dp
k = 0
if (allocated(self%components)) then
   do i = 1, size(self%components)
      b(:, k + 1:k + size(self%components(i)%a, 2)) = self%components(i)%a
      k = k + size(self%components(i)%a, 2)
   end do
end if
if (allocated(self%diagonal)) then
   do j = 1, n
      b(j, k + j) = self%diagonal(j)
   end do
end if
end function cs_dense

!> the covariance matrix sum_i A_i A_i' + diag(d)^2
function cs_covariance(self) result(c)
class(covariance_sqrt), intent(in) :: self
real(kind=dp), allocatable :: c(:, :)
integer :: n, i
n = self%n_assets()
allocate (c(n, n))
c = 0.0_dp
if (allocated(self%components)) then
   do i = 1, size(self%components)
      c = c + matmul(self%components(i)%a, transpose(self%components(i)%a))
   end do
end if
if (allocated(self%diagonal)) then
   do i = 1, n
      c(i, i) = c(i, i) + self%diagonal(i)**2
   end do
end if
end function cs_covariance

!> sqrt(w' Sigma w) computed from the square root
real(kind=dp) function cs_norm(self, w) result(s)
class(covariance_sqrt), intent(in) :: self
real(kind=dp), intent(in) :: w(:)
integer :: i
s = 0.0_dp
if (allocated(self%components)) then
   do i = 1, size(self%components)
      s = s + sum(matmul(w, self%components(i)%a)**2)
   end do
end if
if (allocated(self%diagonal)) s = s + sum((self%diagonal*w)**2)
s = sqrt(s)
end function cs_norm

end module skf_covariance_sqrt

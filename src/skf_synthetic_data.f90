!> Translation of skfolio/prior/_synthetic_data.py: SyntheticData, a prior built from
!> synthetic return scenarios sampled from a fitted distribution estimator (a VineCopula, by
!> default, optionally with conditioning for stress tests); the return distribution is the
!> EmpiricalPrior of the n_samples synthetic scenarios. Assets with (nearly) constant synthetic
!> returns get a 1e-6 Gaussian noise, as in skfolio.
!>
!> Random numbers come from skf_random (not numpy's streams): results are reproducible for a
!> given random_state of the vine copula within fskfolio only.
module skf_synthetic_data
use skf_kinds, only: dp, raise_error
use skf_prior_base, only: base_prior
use skf_empirical_prior, only: empirical_prior
use skf_vine_copula, only: vine_copula
use skf_distribution_base, only: conditioning_item
use skf_random, only: random_generator, check_random_state
implicit none
private
public :: synthetic_data

type, extends(base_prior) :: synthetic_data
   type(vine_copula) :: distribution_estimator          !< default VineCopula()
   integer :: n_samples = 1000
   type(conditioning_item), allocatable :: conditioning(:)  !< sample_args conditioning
   real(kind=dp), allocatable :: samples(:, :)          !< the synthetic scenarios
contains
   procedure :: fit => sd_fit
end type synthetic_data

contains

subroutine sd_fit(self, x, y, stat)
class(synthetic_data), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out), optional :: stat
type(empirical_prior) :: post
type(random_generator) :: g
real(kind=dp), allocatable :: s(:, :), noise(:)
real(kind=dp) :: m, v
integer :: j, ierr, n
if (present(stat)) stat = 0
if (present(y)) continue
call self%distribution_estimator%fit(x, ierr)
if (ierr /= 0) then
   call raise_error(ierr, 'SyntheticData: distribution estimator fit failed', stat)
   return
end if
if (allocated(self%conditioning)) then
   s = self%distribution_estimator%sample(self%n_samples, conditioning=self%conditioning)
else
   s = self%distribution_estimator%sample(self%n_samples)
end if
n = size(s, 1)
do j = 1, size(s, 2)
   m = sum(s(:, j))/n
   v = sum((s(:, j) - m)**2)/n
   if (v < 1.0e-14_dp) then
      if (.not. allocated(noise)) then
         g = check_random_state(self%distribution_estimator%random_state)
         allocate (noise(n))
      end if
      noise = g%normal_vector(n)
      s(:, j) = s(:, j) + 1.0e-6_dp*noise
   end if
end do
self%samples = s
call post%fit(s, stat=ierr)
if (ierr /= 0) then
   call raise_error(ierr, 'SyntheticData: empirical prior fit failed', stat)
   return
end if
self%return_distribution = post%return_distribution
end subroutine sd_fit

end module skf_synthetic_data

!> Translation of skfolio/prior/_black_litterman.py: the Black & Litterman prior, combining a
!> prior distribution (default EmpiricalPrior with EquilibriumMu) with analyst views.
!>
!> Views are strings such as "AAPL == 0.00125" or "Equity - Bond == 0.0001" parsed with
!> skf_equations (groups(n_groups, n_assets) give the names usable in views; by default the
!> asset names). Alternatively, the picking matrix P (n_views, n_assets) and the view vector Q
!> can be given directly (picking_matrix and view_values components), in which case views is
!> ignored. Omega is diag(tau P Sigma P') or, with view_confidences, Idzorek's method with
!> Walters' closed form solution.
module skf_black_litterman
use skf_kinds, only: dp, raise_error, skf_value_error
use skf_prior_base, only: base_prior, make_return_distribution
use skf_empirical_prior, only: empirical_prior
use skf_expected_returns, only: equilibrium_mu
use skf_equations, only: equations_to_matrix
use skf_linalg, only: solve
implicit none
private
public :: black_litterman

real(kind=dp), parameter :: zero_confidence_epsilon = 1.0e-16_dp

type, extends(base_prior) :: black_litterman
   character(len=:), allocatable :: views(:)          !< view equations
   character(len=:), allocatable :: groups(:, :)      !< (n_groups, n_assets), optional
   character(len=:), allocatable :: asset_names(:)    !< used as groups when groups is absent
   class(base_prior), allocatable :: prior_estimator  !< default EmpiricalPrior(EquilibriumMu)
   real(kind=dp) :: tau = 0.05_dp
   real(kind=dp), allocatable :: view_confidences(:)  !< optional, in [0, 1]
   real(kind=dp) :: risk_free_rate = 0.0_dp
   ! fitted / direct inputs
   real(kind=dp), allocatable :: picking_matrix(:, :) !< P (n_views, n_assets)
   real(kind=dp), allocatable :: view_values(:)       !< Q (n_views) (skfolio's views_)
   logical :: direct_views = .false.  !< use picking_matrix and view_values as given
contains
   procedure :: fit => bl_fit
end type black_litterman

contains

subroutine bl_fit(self, x, y, stat)
class(black_litterman), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: mu(:), cov(:, :), p(:, :), q(:), omega(:, :), v(:, :), a(:, :), &
   b(:), a_ineq(:, :), b_ineq(:), alphas(:), vc(:), post_mu(:), post_cov(:, :), d(:, :)
character(len=:), allocatable :: g(:, :), errmsg
integer :: n, k, i, ierr
if (present(stat)) stat = 0
if (.not. allocated(self%prior_estimator)) then
   allocate (empirical_prior :: self%prior_estimator)
   select type (pe => self%prior_estimator)
   type is (empirical_prior)
      allocate (equilibrium_mu :: pe%mu_estimator)
   end select
end if
call self%prior_estimator%fit(x, y, stat)
if (present(stat)) then
   if (stat /= 0) return
end if
associate (rd => self%prior_estimator%return_distribution)
   mu = rd%mu
   cov = rd%covariance
   n = size(rd%returns, 2)
end associate
if (self%direct_views) then
   if (.not. (allocated(self%picking_matrix) .and. allocated(self%view_values))) then
      call raise_error(skf_value_error, 'direct_views requires picking_matrix and view_values', &
         stat)
      return
   end if
   p = self%picking_matrix
   q = self%view_values
else
   if (.not. allocated(self%views)) then
      call raise_error(skf_value_error, '`views` must be provided', stat)
      return
   end if
   if (allocated(self%groups)) then
      g = self%groups
   else if (allocated(self%asset_names)) then
      allocate (character(len=len(self%asset_names)) :: g(1, size(self%asset_names)))
      g(1, :) = self%asset_names
   else
      call raise_error(skf_value_error, 'You must provide either `groups` or `asset_names`', &
         stat)
      return
   end if
   if (size(g, 2) /= n) then
      call raise_error(skf_value_error, 'groups must have n_assets columns', stat)
      return
   end if
   call equations_to_matrix(g, self%views, p, q, a_ineq, b_ineq, sum_to_one=.true., &
      raise_if_group_missing=.true., names=['groups', 'views '], stat=ierr, errmsg=errmsg)
   if (ierr /= 0) then
      call raise_error(ierr, errmsg, stat)
      return
   end if
   if (size(b_ineq) /= 0) then
      call raise_error(skf_value_error, 'Inequalities (<=, >=) are not supported in views', stat)
      return
   end if
   self%picking_matrix = p
   self%view_values = q
end if
k = size(p, 1)
d = matmul(p, matmul(cov, transpose(p)))
allocate (omega(k, k))
omega = 0.0_dp
if (.not. allocated(self%view_confidences)) then
   do i = 1, k
      omega(i, i) = self%tau*d(i, i)
   end do
else
   vc = self%view_confidences
   if (size(vc) /= k) then
      call raise_error(skf_value_error, 'view_confidences must have one value per view', stat)
      return
   end if
   if (any(vc < 0.0_dp) .or. any(vc > 1.0_dp)) then
      call raise_error(skf_value_error, 'all values of view_confidences must be between 0 and 1',&
         stat)
      return
   end if
   where (vc == 0.0_dp) vc = zero_confidence_epsilon
   alphas = 1.0_dp/vc - 1.0_dp
   do i = 1, k
      omega(i, i) = self%tau*alphas(i)*d(i, i)
   end do
end if
v = self%tau*matmul(cov, transpose(p))
a = matmul(p, v) + omega
b = q - matmul(p, mu)
post_mu = mu + matmul(v, solve(a, b)) + self%risk_free_rate
post_cov = cov + self%tau*cov - matmul(v, solve(a, transpose(v)))
associate (rd => self%prior_estimator%return_distribution)
   if (allocated(rd%sample_weight)) then
      self%return_distribution = make_return_distribution(post_mu, post_cov, rd%returns, &
         rd%sample_weight)
   else
      self%return_distribution = make_return_distribution(post_mu, post_cov, rd%returns)
   end if
end associate
end subroutine bl_fit

end module skf_black_litterman

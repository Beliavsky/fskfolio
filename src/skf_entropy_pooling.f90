!> Translation of skfolio/prior/_entropy_pooling.py: Entropy Pooling (Meucci), the posterior
!> scenario probabilities closest in relative entropy to the prior probabilities that satisfy
!> views on means, variances, correlations, skewness, kurtosis, Value-at-Risk and CVaR,
!> expressed as strings parsed with skf_equations (e.g. "AAPL >= 0.0015",
!> "JPM == prior(JPM) * 1.2", "(AAPL, MSFT) == 0.4").
!>
!> As in skfolio, views are added in three steps (mean/VaR/CVaR, then variance, then
!> correlation/skew/kurtosis) whose non-linear moments are linearized with the moments of the
!> previous step, fixing the mean and variance of the assets involved with relaxed equality
!> constraints.
!>
!> Solvers: skfolio's default ('TNC') minimizes the smooth Fenchel dual of the problem with
!> SciPy's truncated Newton method. Here the same dual (same constraint scaling, bounds and
!> posterior formula) is minimized by a projected Newton method with the exact Hessian
!> (ep_solver_dual, default), which converges to the same unique optimum to tighter tolerance.
!> ep_solver_clarabel solves the primal (KL divergence with exponential cones, the fixed moment
!> constraints relaxed with an L1 penalty of 1e5) with Clarabel, as skfolio's solver='CLARABEL'.
!> CVaR views are solved by Brent's root finding on the VaR level for one view and by Powell's
!> method on the VaR levels for several views, as in skfolio.
module skf_entropy_pooling
use skf_kinds, only: dp, nan, is_finite, raise_error, skf_value_error, skf_optimization_error, &
   skf_warn
use skf_prior_base, only: base_prior, make_return_distribution
use skf_empirical_prior, only: empirical_prior
use skf_equations, only: equations_to_matrix
use skf_measures, only: skew, kurtosis, cvar, value_at_risk
use skf_linalg, only: cholesky
use skf_linalg_extra, only: solve_lower, solve_upper
use skf_optimize, only: scalar_function, multivariate_function, optimize_result, brentq
use skf_powell, only: powell_bounded
use skf_clarabel, only: clarabel_settings
implicit none
private
public :: entropy_pooling, ep_solver_dual, ep_solver_clarabel, replace_prior_views, &
   default_asset_names

integer, parameter :: ep_solver_dual = 1, ep_solver_clarabel = 2
character(len=:), allocatable, save :: last_error
integer, parameter :: c_eq = 1, c_ineq = 2, c_fixed = 3, c_cvar = 4
integer, parameter :: m_mean = 1, m_variance = 2, m_skew = 3, m_kurtosis = 4, m_var = 5, &
   m_cvar = 6

type :: cblock
   logical :: active = .false.
   real(kind=dp), allocatable :: a(:, :)  !< (n_observations, n_constraints)
   real(kind=dp), allocatable :: b(:)
end type cblock

type, extends(base_prior) :: entropy_pooling
   class(base_prior), allocatable :: prior_estimator  !< default EmpiricalPrior()
   character(len=:), allocatable :: mean_views(:), variance_views(:), correlation_views(:), &
      skew_views(:), kurtosis_views(:), value_at_risk_views(:), cvar_views(:)
   real(kind=dp) :: value_at_risk_beta = 0.95_dp
   real(kind=dp) :: cvar_beta = 0.95_dp
   character(len=:), allocatable :: groups(:, :)      !< (n_groups, n_assets), optional
   character(len=:), allocatable :: asset_names(:)    !< default x0, x1, ...
   integer :: solver = ep_solver_dual
   integer :: max_iter = 500          !< projected Newton iterations (dual solver)
   real(kind=dp) :: gtol = 1.0e-12_dp !< projected gradient tolerance (dual solver)
   type(clarabel_settings) :: clarabel_params !< settings of the primal solver (solver_params)
   ! fitted
   real(kind=dp) :: relative_entropy = 0.0_dp
   real(kind=dp) :: effective_number_of_scenarios = 0.0_dp
   ! work data
   real(kind=dp), allocatable, private :: r(:, :), mu(:), cov(:, :), prior_sw(:)
   character(len=:), allocatable, private :: g(:, :)
   logical, allocatable, private :: is_fixed_mean(:), is_fixed_variance(:)
   type(cblock), private :: blocks(4)
contains
   procedure :: fit => ep_fit
end type entropy_pooling

!> CVaR objective of the VaR levels (closure over the estimator)
type, extends(scalar_function) :: cvar_root_fn
   class(entropy_pooling), pointer :: ep => null()
   real(kind=dp), allocatable :: asset_returns(:, :), views(:)
   integer :: ierr = 0
contains
   procedure :: eval => cvar_root_eval
end type cvar_root_fn

type, extends(multivariate_function) :: cvar_multi_fn
   type(cvar_root_fn), pointer :: base => null()
contains
   procedure :: eval => cvar_multi_eval
end type cvar_multi_fn

contains

!> record an error (code and message) for ep_fit to report
subroutine ep_error(code, msg, stat)
integer, intent(in) :: code
character(len=*), intent(in) :: msg
integer, intent(out), optional :: stat
integer :: c
c = code
last_error = msg
if (present(stat)) then
   stat = c
else
   call raise_error(c, msg)
end if
end subroutine ep_error

!> skfolio's default asset names x0, x1, ...
function default_asset_names(n) result(names)
integer, intent(in) :: n
character(len=12), allocatable :: names(:)
integer :: i
allocate (names(n))
do i = 1, n
   write (names(i), '(a,i0)') 'x', i - 1
end do
end function default_asset_names

subroutine ep_fit(self, x, y, stat)
class(entropy_pooling), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: w(:), mean(:), var(:), covp(:, :), d(:)
integer :: n, p, i, j, ierr
if (present(stat)) stat = 0
if (.not. allocated(self%prior_estimator)) allocate (empirical_prior :: self%prior_estimator)
call self%prior_estimator%fit(x, y, ierr)
if (ierr /= 0) then
   call raise_error(ierr, 'EntropyPooling: prior estimator fit failed', stat)
   return
end if
associate (rd => self%prior_estimator%return_distribution)
   self%r = rd%returns
   self%mu = rd%mu
   self%cov = rd%covariance
   n = size(self%r, 1)
   p = size(self%r, 2)
   if (allocated(rd%sample_weight)) then
      self%prior_sw = rd%sample_weight
   else
      allocate (self%prior_sw(n))
      self%prior_sw = 1.0_dp/n
   end if
end associate
if (allocated(self%groups)) then
   self%g = self%groups
   if (size(self%g, 2) /= p) then
      call raise_error(skf_value_error, 'groups must have n_assets columns', stat)
      return
   end if
else if (allocated(self%asset_names)) then
   allocate (character(len=len(self%asset_names)) :: self%g(1, p))
   self%g(1, :) = self%asset_names
else
   allocate (character(len=12) :: self%g(1, p))
   self%g(1, :) = default_asset_names(p)
end if
allocate (self%is_fixed_mean(p), self%is_fixed_variance(p))
self%is_fixed_mean = .false.
self%is_fixed_variance = .false.
do i = 1, 4
   self%blocks(i)%active = .false.
   if (allocated(self%blocks(i)%a)) deallocate (self%blocks(i)%a, self%blocks(i)%b)
end do
ierr = 0
! step 1: mean, VaR and CVaR
call add_mean_views(self, ierr)
if (ierr == 0) call add_value_at_risk_views(self, ierr)
if (ierr == 0) call solve_with_cvar(self, w, ierr)
! step 2: variance
if (ierr == 0 .and. allocated(self%variance_views)) then
   mean = wmean(self%r, w)
   call add_variance_views(self, mean, ierr)
   if (ierr == 0) call solve_with_cvar(self, w, ierr)
end if
! step 3: correlation, skew and kurtosis
if (ierr == 0 .and. (allocated(self%correlation_views) .or. allocated(self%skew_views) .or. &
   allocated(self%kurtosis_views))) then
   mean = wmean(self%r, w)
   allocate (var(p))
   do j = 1, p
      var(j) = sum(w*(self%r(:, j) - mean(j))**2)
   end do
   call add_correlation_views(self, mean, var, ierr)
   if (ierr == 0) call add_moment_views(self, m_skew, mean, var, ierr)
   if (ierr == 0) call add_moment_views(self, m_kurtosis, mean, var, ierr)
   if (ierr == 0) call solve_with_cvar(self, w, ierr)
end if
if (ierr /= 0) then
   call raise_error(ierr, last_error, stat)
   return
end if
self%relative_entropy = 0.0_dp
self%effective_number_of_scenarios = 0.0_dp
do i = 1, n
   if (w(i) > 0.0_dp) then
      self%relative_entropy = self%relative_entropy + w(i)*log(w(i)/self%prior_sw(i))
      self%effective_number_of_scenarios = self%effective_number_of_scenarios - w(i)*log(w(i))
   end if
end do
self%effective_number_of_scenarios = exp(self%effective_number_of_scenarios)
mean = wmean(self%r, w)
allocate (covp(p, p))
d = [1.0_dp - sum(w**2)]
do j = 1, p
   do i = 1, j
      covp(i, j) = sum(w*(self%r(:, i) - mean(i))*(self%r(:, j) - mean(j)))/d(1)
      covp(j, i) = covp(i, j)
   end do
end do
self%return_distribution = make_return_distribution(mean, covp, self%r, w)
deallocate (self%mu, self%cov, self%prior_sw)
end subroutine ep_fit

function wmean(r, w) result(m)
real(kind=dp), intent(in) :: r(:, :), w(:)
real(kind=dp), allocatable :: m(:)
m = matmul(w, r)
end function wmean

!> append columns a (n_obs, k) and b (k) to a constraint block, rescaled to unit column norms
subroutine add_constraint(self, a, b, kind)
class(entropy_pooling), intent(inout) :: self
real(kind=dp), intent(in) :: a(:, :), b(:)
integer, intent(in) :: kind
real(kind=dp), allocatable :: an(:, :), bn(:), na(:, :), nb(:)
integer :: j, m
if (size(b) == 0) return
an = a
bn = b
do j = 1, size(b)
   associate (s => sqrt(sum(a(:, j)**2)))
      an(:, j) = a(:, j)/s
      bn(j) = b(j)/s
   end associate
end do
associate (blk => self%blocks(kind))
   if (.not. blk%active) then
      blk%a = an
      blk%b = bn
      blk%active = .true.
   else
      m = size(blk%b)
      allocate (na(size(an, 1), m + size(bn)))
      na(:, 1:m) = blk%a
      na(:, m + 1:) = an
      nb = [blk%b, bn]
      call move_alloc(na, blk%a)
      call move_alloc(nb, blk%b)
   end if
end associate
end subroutine add_constraint

!> the views of a measure converted to (a_eq, b_eq, a_ineq, b_ineq), with prior(ASSET)
!> expressions replaced by the prior values
subroutine process_views(self, views, measure, a_eq, b_eq, a_ineq, b_ineq, ierr)
class(entropy_pooling), intent(inout) :: self
character(len=*), intent(in) :: views(:)
integer, intent(in) :: measure
real(kind=dp), allocatable, intent(out) :: a_eq(:, :), b_eq(:), a_ineq(:, :), b_ineq(:)
integer, intent(out) :: ierr
real(kind=dp), allocatable :: pv(:)
character(len=:), allocatable :: newv(:), msg
integer :: i
allocate (pv(size(self%g, 2)))
do i = 1, size(pv)
   select case (measure)
   case (m_mean)
      pv(i) = self%mu(i)
   case (m_variance)
      pv(i) = self%cov(i, i)
   case (m_skew)
      pv(i) = skew(self%r(:, i), sample_weight=self%prior_sw)
   case (m_kurtosis)
      pv(i) = kurtosis(self%r(:, i), sample_weight=self%prior_sw)
   case (m_var)
      pv(i) = value_at_risk(self%r(:, i), beta=self%value_at_risk_beta, &
         sample_weight=self%prior_sw)
   case (m_cvar)
      pv(i) = cvar(self%r(:, i), beta=self%cvar_beta, sample_weight=self%prior_sw)
   end select
end do
call replace_prior_views(views, self%g(1, :), pv, newv, ierr, msg)
if (ierr /= 0) then
   call ep_error(ierr, msg, ierr)
   return
end if
call equations_to_matrix(self%g, newv, a_eq, b_eq, a_ineq, b_ineq, &
   raise_if_group_missing=.true., names=['groups', 'views '], stat=ierr, errmsg=msg)
if (ierr /= 0) call ep_error(ierr, msg, ierr)
end subroutine process_views

subroutine add_mean_views(self, ierr)
class(entropy_pooling), intent(inout) :: self
integer, intent(out) :: ierr
real(kind=dp), allocatable :: a_eq(:, :), b_eq(:), a_ineq(:, :), b_ineq(:)
ierr = 0
if (.not. allocated(self%mean_views)) return
call process_views(self, self%mean_views, m_mean, a_eq, b_eq, a_ineq, b_ineq, ierr)
if (ierr /= 0) return
if (size(b_eq) > 0) call add_constraint(self, matmul(self%r, transpose(a_eq)), b_eq, c_eq)
if (size(b_ineq) > 0) call add_constraint(self, matmul(self%r, transpose(a_ineq)), b_ineq, &
   c_ineq)
end subroutine add_mean_views

subroutine add_variance_views(self, mean, ierr)
class(entropy_pooling), intent(inout) :: self
real(kind=dp), intent(in) :: mean(:)
integer, intent(out) :: ierr
real(kind=dp), allocatable :: a_eq(:, :), b_eq(:), a_ineq(:, :), b_ineq(:), d2(:, :)
logical, allocatable :: fix(:)
integer :: j
ierr = 0
call process_views(self, self%variance_views, m_variance, a_eq, b_eq, a_ineq, b_ineq, ierr)
if (ierr /= 0) return
d2 = self%r
do j = 1, size(d2, 2)
   d2(:, j) = (self%r(:, j) - mean(j))**2
end do
allocate (fix(size(mean)))
fix = .false.
if (size(b_eq) > 0) then
   call add_constraint(self, matmul(d2, transpose(a_eq)), b_eq, c_eq)
   fix = fix .or. any(a_eq /= 0.0_dp, dim=1)
end if
if (size(b_ineq) > 0) then
   call add_constraint(self, matmul(d2, transpose(a_ineq)), b_ineq, c_ineq)
   fix = fix .or. any(a_ineq /= 0.0_dp, dim=1)
end if
call fix_mean(self, fix, mean)
end subroutine add_variance_views

!> skew (measure = m_skew) or kurtosis (m_kurtosis) views
subroutine add_moment_views(self, measure, mean, var, ierr)
class(entropy_pooling), intent(inout) :: self
integer, intent(in) :: measure
real(kind=dp), intent(in) :: mean(:), var(:)
integer, intent(out) :: ierr
real(kind=dp), allocatable :: a_eq(:, :), b_eq(:), a_ineq(:, :), b_ineq(:), m(:, :)
logical, allocatable :: fix(:)
integer :: j
ierr = 0
if (measure == m_skew) then
   if (.not. allocated(self%skew_views)) return
   call process_views(self, self%skew_views, m_skew, a_eq, b_eq, a_ineq, b_ineq, ierr)
else
   if (.not. allocated(self%kurtosis_views)) return
   call process_views(self, self%kurtosis_views, m_kurtosis, a_eq, b_eq, a_ineq, b_ineq, ierr)
end if
if (ierr /= 0) return
m = self%r
do j = 1, size(m, 2)
   if (measure == m_skew) then
      m(:, j) = (self%r(:, j)**3 - mean(j)**3 - 3*mean(j)*var(j))/var(j)**1.5_dp
   else
      m(:, j) = (self%r(:, j)**4 - 4*mean(j)*self%r(:, j)**3 + 6*mean(j)**2*self%r(:, j)**2 &
         - 3*mean(j)**4)/var(j)**2
   end if
end do
allocate (fix(size(mean)))
fix = .false.
if (size(b_eq) > 0) then
   call add_constraint(self, matmul(m, transpose(a_eq)), b_eq, c_eq)
   fix = fix .or. any(a_eq /= 0.0_dp, dim=1)
end if
if (size(b_ineq) > 0) then
   call add_constraint(self, matmul(m, transpose(a_ineq)), b_ineq, c_ineq)
   fix = fix .or. any(a_ineq /= 0.0_dp, dim=1)
end if
call fix_mean(self, fix, mean)
call fix_variance(self, fix, mean, var)
end subroutine add_moment_views

subroutine add_value_at_risk_views(self, ierr)
class(entropy_pooling), intent(inout) :: self
integer, intent(out) :: ierr
real(kind=dp), allocatable :: a_eq(:, :), b_eq(:), a_ineq(:, :), b_ineq(:), ind(:, :)
integer :: kind, i, j, n
real(kind=dp) :: bi, sgn
ierr = 0
if (.not. allocated(self%value_at_risk_views)) return
call process_views(self, self%value_at_risk_views, m_var, a_eq, b_eq, a_ineq, b_ineq, ierr)
if (ierr /= 0) return
if (any(count(a_eq /= 0.0_dp, dim=2) /= 1) .or. any(count(a_ineq /= 0.0_dp, dim=2) /= 1)) then
   call ep_error(skf_value_error, &
      'You cannot mix multiple assets in a single Value-at-Risk view.', ierr)
   return
end if
if (any(b_eq < 0.0_dp)) ierr = 1
do i = 1, size(b_ineq)
   if (any(a_ineq(i, :)*b_ineq(i) < 0.0_dp)) ierr = 1
end do
if (ierr /= 0) then
   call ep_error(skf_value_error, 'Value-at-Risk views must be strictly positive.', ierr)
   return
end if
n = size(self%r, 1)
allocate (ind(n, 1))
do kind = c_eq, c_ineq
   do i = 1, merge(size(b_eq), size(b_ineq), kind == c_eq)
      if (kind == c_eq) then
         j = findloc(a_eq(i, :) /= 0.0_dp, .true., dim=1)
         bi = b_eq(i)
      else
         j = findloc(a_ineq(i, :) /= 0.0_dp, .true., dim=1)
         bi = b_ineq(i)
      end if
      ind(:, 1) = merge(1.0_dp, 0.0_dp, self%r(:, j) <= -abs(bi))
      if (all(ind(:, 1) == 0.0_dp)) then
         call ep_error(skf_value_error, 'A Value-at-Risk view is excessively extreme. '// &
            'Consider lowering the view or adjusting your prior distribution to include '// &
            'more extreme values.', ierr)
         return
      end if
      sgn = 1.0_dp
      if (kind == c_ineq .and. .not. bi > 0.0_dp) sgn = -1.0_dp
      call add_constraint(self, sgn*ind, [sgn*(1.0_dp - self%value_at_risk_beta)], kind)
   end do
end do
end subroutine add_value_at_risk_views

subroutine add_correlation_views(self, mean, var, ierr)
class(entropy_pooling), intent(inout) :: self
real(kind=dp), intent(in) :: mean(:), var(:)
integer, intent(out) :: ierr
logical, allocatable :: fix(:)
real(kind=dp) :: corr, bi, sgn, mult, const
integer :: v, i, j, k, l, op
logical :: has_prior
character(len=:), allocatable :: msg
ierr = 0
if (.not. allocated(self%correlation_views)) return
allocate (fix(size(mean)))
fix = .false.
do v = 1, size(self%correlation_views)
   call parse_correlation_view(trim(self%correlation_views(v)), self%g(1, :), i, j, op, &
      has_prior, k, l, mult, const, ierr, msg)
   if (ierr /= 0) then
      call ep_error(ierr, msg, ierr)
      return
   end if
   corr = const
   if (has_prior) then
      corr = corr + self%cov(k, l)/sqrt(self%cov(k, k)*self%cov(l, l))*mult
      corr = min(max(corr, -1.0_dp + 1.0e-8_dp), 1.0_dp - 1.0e-8_dp)
   end if
   if (.not. (corr >= -1.0_dp .and. corr <= 1.0_dp)) then
      call ep_error(skf_value_error, 'Correlation views must be between -1 and 1.', ierr)
      return
   end if
   bi = mean(i)*mean(j) + corr*sqrt(var(i)*var(j))
   ! op: 1 ==, 2 >=, 3 <=, 4 >, 5 <
   sgn = merge(1.0_dp, -1.0_dp, op == 1 .or. op == 3 .or. op == 5)
   call add_constraint(self, sgn*reshape(self%r(:, i)*self%r(:, j), [size(self%r, 1), 1]), &
      [sgn*bi], merge(c_eq, c_ineq, op == 1))
   fix(i) = .true.
   fix(j) = .true.
end do
call fix_mean(self, fix, mean)
call fix_variance(self, fix, mean, var)
end subroutine add_correlation_views

subroutine fix_mean(self, fix, mean)
class(entropy_pooling), intent(inout) :: self
logical, intent(in) :: fix(:)
real(kind=dp), intent(in) :: mean(:)
logical, allocatable :: f(:)
integer, allocatable :: idx(:)
integer :: i
f = fix .and. .not. self%is_fixed_mean
if (.not. any(f)) return
idx = pack([(i, i=1, size(f))], f)
call add_constraint(self, self%r(:, idx), mean(idx), c_fixed)
self%is_fixed_mean = self%is_fixed_mean .or. f
end subroutine fix_mean

subroutine fix_variance(self, fix, mean, var)
class(entropy_pooling), intent(inout) :: self
logical, intent(in) :: fix(:)
real(kind=dp), intent(in) :: mean(:), var(:)
logical, allocatable :: f(:)
integer, allocatable :: idx(:)
real(kind=dp), allocatable :: a(:, :)
integer :: i
f = fix .and. .not. self%is_fixed_variance
if (.not. any(f)) return
idx = pack([(i, i=1, size(f))], f)
allocate (a(size(self%r, 1), size(idx)))
do i = 1, size(idx)
   a(:, i) = (self%r(:, idx(i)) - mean(idx(i)))**2
end do
call add_constraint(self, a, var(idx), c_fixed)
self%is_fixed_variance = self%is_fixed_variance .or. f
end subroutine fix_variance

! ------------------------------------------------------------------- CVaR views

subroutine solve_with_cvar(self, w, ierr)
class(entropy_pooling), target, intent(inout) :: self
real(kind=dp), allocatable, intent(out) :: w(:)
integer, intent(out) :: ierr
real(kind=dp), allocatable :: a_eq(:, :), b_eq(:), a_ineq(:, :), b_ineq(:), minret(:), &
   lo(:), hi(:)
type(cvar_root_fn), target :: fn
type(cvar_multi_fn) :: mfn
type(optimize_result) :: res
real(kind=dp) :: root, err
integer :: nv, i, k
ierr = 0
if (.not. allocated(self%cvar_views)) then
   call solve(self, w, ierr)
   return
end if
call process_views(self, self%cvar_views, m_cvar, a_eq, b_eq, a_ineq, b_ineq, ierr)
if (ierr /= 0) return
if (size(b_ineq) /= 0) then
   call ep_error(skf_value_error, &
      'CVaR view inequalities are not supported, use equalities views `==`', ierr)
   return
end if
if (any(count(a_eq /= 0.0_dp, dim=2) /= 1)) then
   call ep_error(skf_value_error, 'You cannot mix multiple assets in a single CVaR view', &
      ierr)
   return
end if
if (any(b_eq < 0.0_dp)) then
   call ep_error(skf_value_error, 'CVaR view must be strictly positive', ierr)
   return
end if
nv = size(b_eq)
! asset columns with a view, in asset order (as skfolio)
allocate (fn%asset_returns(count(sum(a_eq, dim=1) /= 0.0_dp), size(self%r, 1)))
k = 0
do i = 1, size(a_eq, 2)
   if (sum(a_eq(:, i)) /= 0.0_dp) then
      k = k + 1
      fn%asset_returns(k, :) = self%r(:, i)
   end if
end do
fn%views = b_eq
fn%ep => self
minret = -minval(fn%asset_returns, dim=2)
if (any(fn%views >= minret)) then
   call ep_error(skf_value_error, 'A CVaR view is excessively extreme and cannot exceed '// &
      'the worst realization. Consider lowering the view or adjusting your prior '// &
      'distribution to include more extreme values.', ierr)
   return
end if
if (nv == 1) then
   root = brentq(fn, 1.0e-3_dp, fn%views(1) - 1.0e-8_dp, xtol=1.0e-4_dp, maxiter=50, ierr=k)
   if (fn%ierr /= 0) then
      ierr = fn%ierr
      return
   end if
   if (k /= 0) then
      call ep_error(skf_optimization_error, 'Failed to solve the CVaR view problem. '// &
         'Consider relaxing your constraints or substituting with VaR views.', ierr)
      return
   end if
   call cvar_func(fn, [root], w, err)
else
   mfn%base => fn
   lo = [(1.0e-3_dp, i=1, nv)]
   hi = fn%views - 1.0e-8_dp
   res = powell_bounded(mfn, 0.5_dp*fn%views, lo, hi, xtol=1.0e-4_dp, maxiter=80)
   if (fn%ierr /= 0) then
      ierr = fn%ierr
      return
   end if
   if (.not. res%success) then
      call ep_error(skf_optimization_error, 'Failed to solve the multi-CVaR view '// &
         'problem. Consider relaxing your constraints, using a single CVaR view, or '// &
         'substituting with VaR views.', ierr)
      return
   end if
   call cvar_func(fn, res%x, w, err)
end if
if (fn%ierr /= 0) ierr = fn%ierr
end subroutine solve_with_cvar

!> solve the EP with CVaR constraints for VaR levels etas; err is the CVaR beta error (one
!> view) or the RMSE of the CVaR errors (several views)
subroutine cvar_func(fn, etas, w, err)
class(cvar_root_fn), intent(inout) :: fn
real(kind=dp), intent(in) :: etas(:)
real(kind=dp), allocatable, intent(out) :: w(:)
real(kind=dp), intent(out) :: err
real(kind=dp), allocatable :: pos(:), cv(:)
integer :: i, nv, ierr
associate (ep => fn%ep)
   nv = size(fn%views)
   ep%blocks(c_cvar)%active = .false.
   if (allocated(ep%blocks(c_cvar)%a)) deallocate (ep%blocks(c_cvar)%a, ep%blocks(c_cvar)%b)
   do i = 1, nv
      if (.not. (etas(i) > 0.0_dp .and. etas(i) < fn%views(i))) then
         call ep_error(skf_value_error, 'eta must be between 0 and the CVaR view', fn%ierr)
         err = nan()
         allocate (w(size(ep%r, 1)))
         w = nan()
         return
      end if
      pos = max(-fn%asset_returns(i, :) - etas(i), 0.0_dp)
      call add_constraint(ep, reshape(pos/(1.0_dp - ep%cvar_beta), [size(pos), 1]), &
         [fn%views(i) - etas(i)], c_cvar)
   end do
   call solve(ep, w, ierr)
   if (ierr /= 0) then
      fn%ierr = ierr
      err = nan()
      return
   end if
   if (nv == 1) then
      err = sum(w, mask=pos /= 0.0_dp) - (1.0_dp - ep%cvar_beta)
   else
      allocate (cv(nv))
      do i = 1, nv
         cv(i) = cvar(fn%asset_returns(i, :), beta=ep%cvar_beta, sample_weight=w)
      end do
      err = sqrt(sum((cv - fn%views)**2))/sqrt(real(nv, dp))
   end if
end associate
end subroutine cvar_func

function cvar_root_eval(self, x) result(f)
class(cvar_root_fn), intent(inout) :: self
real(kind=dp), intent(in) :: x
real(kind=dp) :: f
real(kind=dp), allocatable :: w(:)
if (self%ierr /= 0) then
   f = nan()
   return
end if
call cvar_func(self, [x], w, f)
end function cvar_root_eval

function cvar_multi_eval(self, x) result(f)
class(cvar_multi_fn), intent(inout) :: self
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: f
real(kind=dp), allocatable :: w(:)
if (self%base%ierr /= 0) then
   f = nan()
   return
end if
call cvar_func(self%base, x, w, f)
end function cvar_multi_eval

! ------------------------------------------------------------------- solvers

subroutine solve(self, w, ierr)
class(entropy_pooling), intent(inout) :: self
real(kind=dp), allocatable, intent(out) :: w(:)
integer, intent(out) :: ierr
ierr = 0
if (.not. any(self%blocks%active)) then
   w = self%prior_sw
   return
end if
if (self%solver == ep_solver_clarabel) then
   call solve_primal(self, w, ierr)
else
   call solve_dual(self, w, ierr)
end if
end subroutine solve

!> stacked constraint matrix (with sum(p) == 1 first, scaled by 1/sqrt(n)), right-hand side
!> and dual bounds (equality: free, inequality: >= 0, fixed: [-1000, 1000])
subroutine stacked(self, a, b, lo, hi)
class(entropy_pooling), intent(in) :: self
real(kind=dp), allocatable, intent(out) :: a(:, :), b(:), lo(:), hi(:)
integer :: n, m, k, c, j
real(kind=dp), parameter :: big = huge(1.0_dp)
n = size(self%r, 1)
m = 1
do c = 1, 4
   if (self%blocks(c)%active) m = m + size(self%blocks(c)%b)
end do
allocate (a(n, m), b(m), lo(m), hi(m))
a(:, 1) = 1.0_dp/sqrt(real(n, dp))
b(1) = 1.0_dp/sqrt(real(n, dp))
lo(1) = -big
hi(1) = big
k = 1
do c = 1, 4
   if (.not. self%blocks(c)%active) cycle
   do j = 1, size(self%blocks(c)%b)
      k = k + 1
      a(:, k) = self%blocks(c)%a(:, j)
      b(k) = self%blocks(c)%b(j)
      select case (c)
      case (c_ineq)
         lo(k) = 0.0_dp
         hi(k) = big
      case (c_fixed)
         lo(k) = -1000.0_dp
         hi(k) = 1000.0_dp
      case default
         lo(k) = -big
         hi(k) = big
      end select
   end do
end do
end subroutine stacked

!> minimize the dual f(x) = sum p exp(-a x - 1) + x'b on the box [lo, hi] by projected Newton
subroutine solve_dual(self, w, ierr)
class(entropy_pooling), intent(inout) :: self
real(kind=dp), allocatable, intent(out) :: w(:)
integer, intent(out) :: ierr
real(kind=dp), allocatable :: a(:, :), b(:), lo(:), hi(:), x(:), g(:), z(:), xn(:), d(:), &
   h(:, :), l(:, :), hf(:, :), gf(:), pg(:)
integer, allocatable :: free(:)
logical, allocatable :: bound(:)
real(kind=dp) :: f, fn, alpha, pgn, ridge, eps_a
logical :: ok, accepted
integer :: it, m, i, j, ls, nstall
ierr = 0
call stacked(self, a, b, lo, hi)
m = size(b)
allocate (x(m), d(m))
x = 0.0_dp
nstall = 0
call evaluate(x, f, g, z)
do it = 1, self%max_iter
   pg = x - min(max(x - g, lo), hi)
   pgn = maxval(abs(pg))
   if (pgn <= self%gtol) exit
   eps_a = min(1.0e-10_dp, pgn)
   bound = (x <= lo + eps_a .and. g > 0.0_dp) .or. (x >= hi - eps_a .and. g < 0.0_dp)
   allocate (h(m, m))
   do j = 1, m
      do i = 1, j
         h(i, j) = sum(a(:, i)*z*a(:, j))
         h(j, i) = h(i, j)
      end do
   end do
   free = pack([(i, i=1, m)], .not. bound)
   d = 0.0_dp
   do i = 1, m
      if (bound(i)) d(i) = -g(i)/max(h(i, i), tiny(1.0_dp))
   end do
   if (size(free) > 0) then
      hf = h(free, free)
      gf = g(free)
      allocate (l(size(free), size(free)))
      call cholesky(hf, l, ok)
      ridge = 1.0e-14_dp*max(1.0_dp, maxval([(abs(hf(i, i)), i=1, size(free))]))
      do while (.not. ok)
         do i = 1, size(free)
            hf(i, i) = hf(i, i) + ridge
         end do
         call cholesky(hf, l, ok)
         ridge = 10.0_dp*ridge
      end do
      d(free) = -solve_upper(transpose(l), solve_lower(l, gf))
      deallocate (l)
   end if
   deallocate (h)
   alpha = 1.0_dp
   accepted = .false.
   do ls = 1, 60
      xn = min(max(x + alpha*d, lo), hi)
      call evaluate(xn, fn)
      if (fn <= f + 1.0e-4_dp*sum(g*(xn - x))) then
         accepted = .true.
         exit
      end if
      alpha = 0.5_dp*alpha
   end do
   if (.not. accepted) exit
   ! stalled: no measurable decrease (e.g. dual directions made flat by redundant views,
   ! whose relaxed multipliers drift toward their bounds without changing the posterior)
   if (f - fn <= 4.0_dp*epsilon(1.0_dp)*abs(f)) then
      nstall = nstall + 1
   else
      nstall = 0
   end if
   x = xn
   call evaluate(x, f, g, z)
   if (nstall >= 3) then
      pg = x - min(max(x - g, lo), hi)
      pgn = maxval(abs(pg))
      exit
   end if
end do
if (.not. (pgn <= max(self%gtol, 1.0e-7_dp))) then
   call ep_error(skf_optimization_error, 'Dual problem of the entropy pooling failed. '// &
      'This typically occurs when the specified views conflict or are overly extreme.', ierr)
   return
end if
w = self%prior_sw*exp(-1.0_dp - matmul(a, x))
w = min(max(w, 0.0_dp), 1.0_dp)
w = w/sum(w)
contains
subroutine evaluate(xv, fv, gv, zv)
real(kind=dp), intent(in) :: xv(:)
real(kind=dp), intent(out) :: fv
real(kind=dp), allocatable, intent(out), optional :: gv(:), zv(:)
real(kind=dp), allocatable :: zz(:)
zz = self%prior_sw*exp(-matmul(a, xv) - 1.0_dp)
fv = sum(zz) + sum(xv*b)
if (present(gv)) gv = b - matmul(zz, a)
if (present(zv)) zv = zz
end subroutine evaluate
end subroutine solve_dual

!> primal problem with Clarabel: minimize sum kl_div(p, q) + 1e5 |slack|_1 subject to
!> sum p = 1, p' A_eq = b_eq, p' A_ineq <= b_ineq, p' A_cvar = b_cvar, p' A_fix - b_fix = slack
subroutine solve_primal(self, w, ierr)
use skf_clarabel, only: clarabel_solve, clarabel_solution, cone_spec, &
   cone_zero, cone_nonneg, cone_exp, status_solved, status_almost_solved
use skf_sparse, only: csc_matrix, csc_from_triplets
class(entropy_pooling), intent(inout) :: self
real(kind=dp), allocatable, intent(out) :: w(:)
integer, intent(out) :: ierr
type(csc_matrix) :: pm, am
type(clarabel_solution) :: sol
type(clarabel_settings) :: settings
type(cone_spec), allocatable :: cones(:)
real(kind=dp), allocatable :: q(:), bv(:), vals(:)
integer, allocatable :: ri(:), ci(:)
integer :: n, nf, nvar, row, nnz, i, j, c, neq, nin, k, nc
n = size(self%r, 1)
ierr = 0
nf = 0
if (self%blocks(c_fixed)%active) nf = size(self%blocks(c_fixed)%b)
! variables: p (n), t (n), slack (nf), u (nf) with |slack| <= u
nvar = 2*n + 2*nf
allocate (q(nvar))
q = 0.0_dp
q(n + 1:2*n) = 1.0_dp       ! sum t (sum p - sum q is constant)
q(2*n + nf + 1:) = 1.0e5_dp
neq = 1 + nf
if (self%blocks(c_eq)%active) neq = neq + size(self%blocks(c_eq)%b)
if (self%blocks(c_cvar)%active) neq = neq + size(self%blocks(c_cvar)%b)
nin = 2*nf
if (self%blocks(c_ineq)%active) nin = nin + size(self%blocks(c_ineq)%b)
nnz = n*(neq + nin) + 4*nf + 2*n
allocate (ri(nnz), ci(nnz), vals(nnz), bv(neq + nin + 3*n))
k = 0
row = 0
! equalities (zero cone): A x = b  (s = b - A x = 0)
row = row + 1
do i = 1, n
   call push(row, i, 1.0_dp)
end do
bv(row) = 1.0_dp
do c = 1, 4
   if (.not. self%blocks(c)%active) cycle
   if (c == c_ineq) cycle
   do j = 1, size(self%blocks(c)%b)
      row = row + 1
      do i = 1, n
         call push(row, i, self%blocks(c)%a(i, j))
      end do
      if (c == c_fixed) call push(row, 2*n + j, -1.0_dp)
      bv(row) = self%blocks(c)%b(j)
   end do
end do
! inequalities (nonnegative cone): p' a <= b, slack - u <= 0, -slack - u <= 0
if (self%blocks(c_ineq)%active) then
   do j = 1, size(self%blocks(c_ineq)%b)
      row = row + 1
      do i = 1, n
         call push(row, i, self%blocks(c_ineq)%a(i, j))
      end do
      bv(row) = self%blocks(c_ineq)%b(j)
   end do
end if
do j = 1, nf
   row = row + 1
   call push(row, 2*n + j, 1.0_dp)
   call push(row, 2*n + nf + j, -1.0_dp)
   bv(row) = 0.0_dp
   row = row + 1
   call push(row, 2*n + j, -1.0_dp)
   call push(row, 2*n + nf + j, -1.0_dp)
   bv(row) = 0.0_dp
end do
! exponential cones: (-t_i, p_i, q_i) in K_exp, i.e. p log(p / q) <= t
do i = 1, n
   row = row + 1
   call push(row, n + i, 1.0_dp)
   bv(row) = 0.0_dp
   row = row + 1
   call push(row, i, -1.0_dp)
   bv(row) = 0.0_dp
   row = row + 1
   bv(row) = self%prior_sw(i)
end do
nc = 2 + n
allocate (cones(nc))
cones(1)%kind = cone_zero
cones(1)%dim = neq
cones(2)%kind = cone_nonneg
cones(2)%dim = nin
do i = 1, n
   cones(2 + i)%kind = cone_exp
   cones(2 + i)%dim = 3
end do
if (nin == 0) cones = [cones(1), cones(3:)]
pm = csc_from_triplets(nvar, nvar, [integer ::], [integer ::], [real(kind=dp) ::])
am = csc_from_triplets(row, nvar, ri(1:k), ci(1:k), vals(1:k))
settings = self%clarabel_params
settings%verbose = .false.
call clarabel_solve(pm, q, am, bv(1:row), cones, sol, settings)
if (sol%status /= status_solved .and. sol%status /= status_almost_solved) then
   call ep_error(skf_optimization_error, 'Primal problem with Solver CLARABEL failed. '// &
      'This typically occurs when the specified views conflict or are overly extreme.', ierr)
   return
end if
if (sol%status /= status_solved) call skf_warn('Solution may be inaccurate.')
w = min(max(sol%x(1:n), 0.0_dp), 1.0_dp)
w = w/sum(w)
contains
subroutine push(r, col, v)
integer, intent(in) :: r, col
real(kind=dp), intent(in) :: v
if (v == 0.0_dp) return
k = k + 1
ri(k) = r
ci(k) = col
vals(k) = v
end subroutine push
end subroutine solve_primal

! ------------------------------------------------------------------- view parsing

!> replace the "[a *] prior(ASSET) [* b]" patterns of the views by the prior value of ASSET
!> (formatted like skfolio with 16 decimals); assets are names(i) with values(i)
subroutine replace_prior_views(views, names, values, out, ierr, msg)
character(len=*), intent(in) :: views(:), names(:)
real(kind=dp), intent(in) :: values(:)
character(len=:), allocatable, intent(out) :: out(:)
integer, intent(out) :: ierr
character(len=:), allocatable, intent(out) :: msg
character(len=:), allocatable :: s, r(:)
integer :: v, maxlen
ierr = 0
maxlen = 1
allocate (character(len=4*len(views) + 64) :: r(size(views)))
do v = 1, size(views)
   s = trim(views(v))
   call replace_one(s)
   if (ierr /= 0) return
   r(v) = s
   maxlen = max(maxlen, len(s))
end do
allocate (character(len=maxlen) :: out(size(views)))
do v = 1, size(views)
   out(v) = trim(r(v))
end do
contains
subroutine replace_one(s)
character(len=:), allocatable, intent(inout) :: s
integer :: p, q, k, st, en, i0, j, ia
real(kind=dp) :: pre, post
character(len=:), allocatable :: asset
character(len=40) :: buf
p = 1
do
   k = index(s(p:), 'prior(')
   if (k == 0) exit
   k = p + k - 1
   q = index(s(k:), ')')
   if (q == 0) then
      ierr = skf_value_error
      msg = "Unresolved 'prior' expression found in view."
      return
   end if
   q = k + q - 1
   asset = trim(adjustl(s(k + 6:q - 1)))
   ia = 0
   do j = 1, size(names)
      if (trim(names(j)) == asset) then
         ia = j
         exit
      end if
   end do
   if (ia == 0) then
      ierr = skf_value_error
      msg = "Unresolved 'prior' expression found in view. Asset '"//asset// &
         "' is not available in prior_values."
      return
   end if
   st = k
   en = q
   pre = 1.0_dp
   post = 1.0_dp
   ! optional pre-multiplier "<num> *"
   i0 = k - 1
   do while (i0 >= 1)
      if (s(i0:i0) /= ' ') exit
      i0 = i0 - 1
   end do
   if (i0 >= 1) then
      if (s(i0:i0) == '*') then
         i0 = i0 - 1
         do while (i0 >= 1)
            if (s(i0:i0) /= ' ') exit
            i0 = i0 - 1
         end do
         j = i0
         do while (j >= 1)
            if (scan(s(j:j), '0123456789.') == 0) exit
            j = j - 1
         end do
         if (j < i0) then
            read (s(j + 1:i0), *) pre
            st = j + 1
         end if
      end if
   end if
   ! optional post-multiplier "* <num>"
   i0 = q + 1
   do while (i0 <= len(s))
      if (s(i0:i0) /= ' ') exit
      i0 = i0 + 1
   end do
   if (i0 <= len(s)) then
      if (s(i0:i0) == '*') then
         i0 = i0 + 1
         do while (i0 <= len(s))
            if (s(i0:i0) /= ' ') exit
            i0 = i0 + 1
         end do
         j = i0
         do while (j <= len(s))
            if (scan(s(j:j), '0123456789.') == 0) exit
            j = j + 1
         end do
         if (j > i0) then
            read (s(i0:j - 1), *) post
            en = j - 1
         end if
      end if
   end if
   buf = format16(values(ia)*pre*post)
   s = s(1:st - 1)//trim(buf)//s(en + 1:)
   p = st + len_trim(buf)
end do
end subroutine replace_one
end subroutine replace_prior_views

!> Python's f"{v:.16f}".rstrip("0").rstrip(".")
function format16(v) result(s)
real(kind=dp), intent(in) :: v
character(len=40) :: s
integer :: k
write (s, '(f40.16)') v
s = adjustl(s)
k = len_trim(s)
do while (k > 1 .and. s(k:k) == '0')
   k = k - 1
end do
if (s(k:k) == '.') k = k - 1
s = s(1:k)
if (s == '-0') s = '-0'
end function format16

!> parse "(A, B) op expr" with expr a number or "[a *] prior(C, D) [* b] [+ c]"
subroutine parse_correlation_view(view, names, i, j, op, has_prior, k, l, mult, const, ierr, &
   msg)
character(len=*), intent(in) :: view, names(:)
integer, intent(out) :: i, j, op, k, l
logical, intent(out) :: has_prior
real(kind=dp), intent(out) :: mult, const
integer, intent(out) :: ierr
character(len=:), allocatable, intent(out) :: msg
character(len=:), allocatable :: s, rest, e, pre_s, post_s, c_s
integer :: p, q, c, ios
real(kind=dp) :: pre, post
ierr = 0
i = 0
j = 0
k = 0
l = 0
op = 0
mult = 1.0_dp
const = 0.0_dp
has_prior = .false.
msg = 'Invalid correlation view format or unknown asset in view: '//view
s = adjustl(view)
if (s(1:1) /= '(') go to 900
q = index(s, ')')
if (q == 0) go to 900
call pair(s(2:q - 1), i, j)
if (i == 0 .or. j == 0) go to 900
rest = adjustl(s(q + 1:))
if (rest(1:min(2, len(rest))) == '==') then
   op = 1
   e = rest(3:)
else if (rest(1:min(2, len(rest))) == '>=') then
   op = 2
   e = rest(3:)
else if (rest(1:min(2, len(rest))) == '<=') then
   op = 3
   e = rest(3:)
else if (rest(1:1) == '>') then
   op = 4
   e = rest(2:)
else if (rest(1:1) == '<') then
   op = 5
   e = rest(2:)
else
   go to 900
end if
e = trim(adjustl(e))
if (len(e) == 0) go to 900
p = index(e, 'prior(')
if (p == 0) then
   read (e, *, iostat=ios) const
   if (ios /= 0) then
      msg = "Could not convert constant '"//e//"' to float in view: "//view
      go to 900
   end if
   return
end if
has_prior = .true.
msg = 'Invalid prior expression format or unknown asset in expression: '//e
pre_s = trim(adjustl(e(1:p - 1)))
pre = 1.0_dp
if (len(pre_s) > 0) then
   if (pre_s(len(pre_s):len(pre_s)) /= '*') go to 900
   read (pre_s(1:len(pre_s) - 1), *, iostat=ios) pre
   if (ios /= 0) go to 900
end if
q = index(e(p:), ')')
if (q == 0) go to 900
q = p + q - 1
call pair(e(p + 6:q - 1), k, l)
if (k == 0 .or. l == 0) go to 900
post_s = trim(adjustl(e(q + 1:)))
post = 1.0_dp
c = index(post_s, '+')
if (c > 0) then
   c_s = trim(adjustl(post_s(c + 1:)))
   post_s = trim(adjustl(post_s(1:c - 1)))
   read (c_s, *, iostat=ios) const
   if (ios /= 0) go to 900
end if
if (len(post_s) > 0) then
   if (post_s(1:1) /= '*') go to 900
   read (post_s(2:), *, iostat=ios) post
   if (ios /= 0) go to 900
end if
mult = pre*post
return
900 ierr = skf_value_error
contains
subroutine pair(t, a, b)
character(len=*), intent(in) :: t
integer, intent(out) :: a, b
integer :: cm, m
a = 0
b = 0
cm = index(t, ',')
if (cm == 0) return
do m = 1, size(names)
   if (trim(names(m)) == trim(adjustl(t(1:cm - 1)))) a = m
   if (trim(names(m)) == trim(adjustl(t(cm + 1:)))) b = m
end do
end subroutine pair
end subroutine parse_correlation_view

end module skf_entropy_pooling

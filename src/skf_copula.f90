!> Bivariate copulas.
!> Translation of skfolio/distribution/copula (_utils.py, _gaussian.py, _student_t.py,
!> _independent.py, _clayton.py, _gumbel.py, _joe.py, _selection.py).
!>
!> Data are pseudo-observations u(n_observations, 2) in [0, 1]. The Archimedean copulas
!> (Clayton, Gumbel, Joe) share the abstract type archimedean_copula, which implements the
!> rotations (0, 90, 180 and 270 degrees) around the unrotated formulas of each family.
!> The plotting functions are not translated.
module skf_copula
use skf_kinds, only: dp, nan, is_nan, raise_error, skf_value_error, skf_optimization_error, &
   skf_warn, fixed
use skf_special, only: ndtr, ndtri, stdtr, stdtrit, gammaln, digamma, bvn_cdf, kendall_tau, &
   pi, euler_gamma, log1p, expm1
use skf_optimize, only: scalar_function, multivariate_function, optimize_result, &
   minimize_scalar_bounded, minimize_box, brentq
use skf_quadpack, only: quad
use skf_distribution_base, only: base_bivariate_copula, copula_holder, validate_copula_x, &
   selection_criterion_aic, selection_criterion_bic
implicit none
private
public :: copula_rotation_r0, copula_rotation_r90, copula_rotation_r180, copula_rotation_r270, &
   rotation_name, compute_pseudo_observations, empirical_tail_concentration, &
   apply_copula_rotation, gaussian_copula, student_t_copula, independent_copula, &
   archimedean_copula, clayton_copula, gumbel_copula, joe_copula, select_bivariate_copula, &
   default_copula_candidates, rankdata

!> CopulaRotation
integer, parameter :: copula_rotation_r0 = 0    !< no rotation
integer, parameter :: copula_rotation_r90 = 1   !< 90 degrees
integer, parameter :: copula_rotation_r180 = 2  !< 180 degrees (survival copula)
integer, parameter :: copula_rotation_r270 = 3  !< 270 degrees

real(kind=dp), parameter :: rho_lower = -0.999_dp, rho_upper = 0.999_dp   ! _RHO_BOUNDS
real(kind=dp), parameter :: dof_lower = 2.0_dp, dof_upper = 50.0_dp       ! _DOF_BOUNDS

!> GaussianCopula
type, extends(base_bivariate_copula) :: gaussian_copula
   real(kind=dp) :: rho = 0.0_dp   !< fitted correlation (rho_)
contains
   procedure :: fit => gaussian_fit
   procedure :: cdf => gaussian_cdf
   procedure :: survival_probability => gaussian_survival
   procedure :: partial_derivative => gaussian_pd
   procedure :: inverse_partial_derivative => gaussian_ipd
   procedure :: score_samples => gaussian_score_samples
   procedure :: lower_tail_dependence => zero_tail
   procedure :: upper_tail_dependence => zero_tail
   procedure :: n_params => gaussian_n_params
   procedure :: fitted_repr => gaussian_repr
end type gaussian_copula

!> StudentTCopula
type, extends(base_bivariate_copula) :: student_t_copula
   real(kind=dp) :: rho = 0.0_dp   !< fitted correlation (rho_)
   real(kind=dp) :: dof = 0.0_dp   !< fitted degrees of freedom (dof_)
contains
   procedure :: fit => student_t_fit
   procedure :: cdf => student_t_cdf
   procedure :: survival_probability => student_t_survival
   procedure :: partial_derivative => student_t_pd
   procedure :: inverse_partial_derivative => student_t_ipd
   procedure :: score_samples => student_t_score_samples
   procedure :: lower_tail_dependence => student_t_tail
   procedure :: upper_tail_dependence => student_t_tail
   procedure :: n_params => two_params
   procedure :: fitted_repr => student_t_repr
end type student_t_copula

!> IndependentCopula
type, extends(base_bivariate_copula) :: independent_copula
contains
   procedure :: fit => independent_fit
   procedure :: cdf => independent_cdf
   procedure :: survival_probability => independent_survival
   procedure :: partial_derivative => independent_pd
   procedure :: inverse_partial_derivative => independent_pd
   procedure :: score_samples => independent_score_samples
   procedure :: lower_tail_dependence => independent_tail
   procedure :: upper_tail_dependence => independent_tail
   procedure :: n_params => independent_n_params
   procedure :: fitted_repr => independent_repr
end type independent_copula

!> one-parameter Archimedean copula with rotations
type, abstract, extends(base_bivariate_copula) :: archimedean_copula
   real(kind=dp) :: theta = 0.0_dp                  !< fitted parameter (theta_)
   integer :: rotation = copula_rotation_r0          !< fitted rotation (rotation_)
   real(kind=dp) :: theta_lower = 0.0_dp, theta_upper = 0.0_dp   !< _THETA_BOUNDS
contains
   procedure(arch_base_eval), deferred :: base_cdf
   procedure(arch_base_pd), deferred :: base_pd
   procedure(arch_base_pd), deferred :: base_ipd
   procedure(arch_base_scores), deferred :: base_scores
   procedure(arch_theta_from_tau), deferred :: theta_from_tau
   procedure :: base_tail_dependence => gumbel_joe_tail
   procedure :: lower_tail_at_r0 => false_fn
   procedure :: fit => arch_fit
   procedure :: cdf => arch_cdf
   procedure :: partial_derivative => arch_pd
   procedure :: inverse_partial_derivative => arch_ipd
   procedure :: score_samples => arch_score_samples
   procedure :: lower_tail_dependence => arch_lower_tail
   procedure :: upper_tail_dependence => arch_upper_tail
   procedure :: n_params => arch_n_params
   procedure :: fitted_repr => arch_repr
end type archimedean_copula

!> ClaytonCopula: theta in [1e-4, 50], lower tail dependence at 0 degrees
type, extends(archimedean_copula) :: clayton_copula
contains
   procedure :: base_cdf => clayton_cdf
   procedure :: base_pd => clayton_pd
   procedure :: base_ipd => clayton_ipd
   procedure :: base_scores => clayton_scores
   procedure :: theta_from_tau => clayton_theta
   procedure :: base_tail_dependence => clayton_tail
   procedure :: lower_tail_at_r0 => true_fn
end type clayton_copula

!> GumbelCopula: theta in [1.0001, 80], upper tail dependence at 0 degrees
type, extends(archimedean_copula) :: gumbel_copula
contains
   procedure :: base_cdf => gumbel_cdf
   procedure :: base_pd => gumbel_pd
   procedure :: base_ipd => gumbel_ipd
   procedure :: base_scores => gumbel_scores
   procedure :: theta_from_tau => gumbel_theta
end type gumbel_copula

!> JoeCopula: theta in [1.005, 20], upper tail dependence at 0 degrees
type, extends(archimedean_copula) :: joe_copula
contains
   procedure :: base_cdf => joe_cdf
   procedure :: base_pd => joe_pd
   procedure :: base_ipd => joe_ipd
   procedure :: base_scores => joe_scores
   procedure :: theta_from_tau => joe_theta
end type joe_copula

interface clayton_copula
   module procedure new_clayton
end interface clayton_copula
interface gumbel_copula
   module procedure new_gumbel
end interface gumbel_copula
interface joe_copula
   module procedure new_joe
end interface joe_copula

abstract interface
   function arch_base_eval(self, x) result(y)
      import :: archimedean_copula, dp
      class(archimedean_copula), intent(in) :: self
      real(kind=dp), intent(in) :: x(:, :)
      real(kind=dp) :: y(size(x, 1))
   end function arch_base_eval
   function arch_base_pd(self, x, first_margin) result(y)
      import :: archimedean_copula, dp
      class(archimedean_copula), intent(in) :: self
      real(kind=dp), intent(in) :: x(:, :)
      logical, intent(in) :: first_margin
      real(kind=dp) :: y(size(x, 1))
   end function arch_base_pd
   function arch_base_scores(self, x, theta) result(y)
      import :: archimedean_copula, dp
      class(archimedean_copula), intent(in) :: self
      real(kind=dp), intent(in) :: x(:, :), theta
      real(kind=dp) :: y(size(x, 1))
   end function arch_base_scores
   real(kind=dp) function arch_theta_from_tau(self, tau)
      import :: archimedean_copula, dp
      class(archimedean_copula), intent(in) :: self
      real(kind=dp), intent(in) :: tau
   end function arch_theta_from_tau
end interface

!> negative log-likelihood of the Gaussian copula in rho
type, extends(scalar_function) :: gaussian_nll
   real(kind=dp), allocatable :: x(:, :)
contains
   procedure :: eval => gaussian_nll_eval
end type gaussian_nll

!> negative log-likelihood of the Student t copula in dof (fixed rho)
type, extends(scalar_function) :: student_t_dof_nll
   real(kind=dp), allocatable :: x(:, :)
   real(kind=dp) :: rho = 0.0_dp
contains
   procedure :: eval => student_t_dof_nll_eval
end type student_t_dof_nll

!> negative log-likelihood of the Student t copula in (dof, rho)
type, extends(multivariate_function) :: student_t_nll
   real(kind=dp), allocatable :: x(:, :)
contains
   procedure :: eval => student_t_nll_eval
end type student_t_nll

!> negative log-likelihood of an Archimedean copula in theta
type, extends(scalar_function) :: arch_nll
   real(kind=dp), allocatable :: x(:, :)
   class(archimedean_copula), allocatable :: copula
contains
   procedure :: eval => arch_nll_eval
end type arch_nll

!> Joe: difference between the theoretical and the empirical Kendall's tau
type, extends(scalar_function) :: joe_tau_diff
   real(kind=dp) :: tau = 0.0_dp
contains
   procedure :: eval => joe_tau_diff_eval
end type joe_tau_diff

!> integrand of the Student t copula cdf
type, extends(scalar_function) :: t_cdf_integrand
   real(kind=dp) :: a = 0.0_dp, b = 0.0_dp, exponent = 0.0_dp
contains
   procedure :: eval => t_cdf_integrand_eval
end type t_cdf_integrand

contains

! ================================================================ utilities

!> name of a rotation as skfolio prints it ('0°', '90°', ...)
function rotation_name(rotation) result(s)
integer, intent(in) :: rotation
character(len=:), allocatable :: s
character(len=*), parameter :: deg = char(194) // char(176)
select case (rotation)
case (copula_rotation_r90)
   s = '90' // deg
case (copula_rotation_r180)
   s = '180' // deg
case (copula_rotation_r270)
   s = '270' // deg
case default
   s = '0' // deg
end select
end function rotation_name

!> ranks of v with ties given their average rank (scipy.stats.rankdata, method='average')
function rankdata(v) result(r)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: r(size(v))
integer, allocatable :: idx(:)
integer :: i, j, k, n
n = size(v)
idx = sort_index(v)
i = 1
do while (i <= n)
   j = i
   do while (j < n)
      if (v(idx(j + 1)) /= v(idx(i))) exit
      j = j + 1
   end do
   do k = i, j
      r(idx(k)) = 0.5_dp*real(i + j, dp)
   end do
   i = j + 1
end do
end function rankdata

!> stable ascending order of v (merge sort)
function sort_index(v) result(idx)
real(kind=dp), intent(in) :: v(:)
integer, allocatable :: idx(:)
integer, allocatable :: work(:)
integer :: i, n
n = size(v)
allocate (idx(n), work(n))
idx = [(i, i=1, n)]
call msort(1, n)
contains
   recursive subroutine msort(lo, hi)
   integer, intent(in) :: lo, hi
   integer :: mid, i, j, k
   if (hi <= lo) return
   mid = (lo + hi)/2
   call msort(lo, mid)
   call msort(mid + 1, hi)
   i = lo
   j = mid + 1
   k = lo
   do while (i <= mid .and. j <= hi)
      if (v(idx(j)) < v(idx(i))) then
         work(k) = idx(j)
         j = j + 1
      else
         work(k) = idx(i)
         i = i + 1
      end if
      k = k + 1
   end do
   work(k:k + mid - i) = idx(i:mid)
   k = k + mid - i + 1
   work(k:hi) = idx(j:hi)
   idx(lo:hi) = work(lo:hi)
   end subroutine msort
end function sort_index

!> pseudo-observations rank/(n + 1) of each column (compute_pseudo_observations)
function compute_pseudo_observations(x) result(u)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: u(size(x, 1), size(x, 2))
integer :: j
do j = 1, size(x, 2)
   u(:, j) = rankdata(x(:, j))/real(size(x, 1) + 1, dp)
end do
end function compute_pseudo_observations

!> empirical tail concentration of pseudo-observations x(n, 2) at the given quantiles
function empirical_tail_concentration(x, quantiles) result(c)
real(kind=dp), intent(in) :: x(:, :), quantiles(:)
real(kind=dp) :: c(size(quantiles))
integer :: i, cnt
real(kind=dp) :: q
if (size(x, 2) /= 2) call raise_error(skf_value_error, &
   'X must be a 2D array with exactly 2 columns.')
if (.not. all(x >= 0.0_dp .and. x <= 1.0_dp)) call raise_error(skf_value_error, &
   'X must be pseudo-observation in the interval `[0, 1]`')
do i = 1, size(quantiles)
   q = quantiles(i)
   if (q <= 0.5_dp) then
      cnt = count(x(:, 1) <= q)
      c(i) = 0.0_dp
      if (cnt /= 0) c(i) = real(count(x(:, 1) <= q .and. x(:, 2) <= q), dp)/real(cnt, dp)
   else
      cnt = count(x(:, 1) >= q)
      c(i) = 0.0_dp
      if (cnt /= 0) c(i) = real(count(x(:, 1) >= q .and. x(:, 2) >= q), dp)/real(cnt, dp)
   end if
end do
end function empirical_tail_concentration

!> rotate the data so that the unrotated copula applies (_apply_copula_rotation)
pure function apply_copula_rotation(x, rotation) result(y)
real(kind=dp), intent(in) :: x(:, :)
integer, intent(in) :: rotation
real(kind=dp) :: y(size(x, 1), 2)
select case (rotation)
case (copula_rotation_r90)
   y(:, 1) = x(:, 2)
   y(:, 2) = 1.0_dp - x(:, 1)
case (copula_rotation_r180)
   y = 1.0_dp - x
case (copula_rotation_r270)
   y(:, 1) = 1.0_dp - x(:, 2)
   y(:, 2) = x(:, 1)
case default
   y = x
end select
end function apply_copula_rotation

!> swap the columns when first_margin is true (_apply_margin_swap)
pure function margin_swap(x, first_margin) result(y)
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in) :: first_margin
real(kind=dp) :: y(size(x, 1), 2)
if (first_margin) then
   y(:, 1) = x(:, 2)
   y(:, 2) = x(:, 1)
else
   y = x
end if
end function margin_swap

logical function opt_true(first_margin)
logical, intent(in), optional :: first_margin
opt_true = .false.
if (present(first_margin)) opt_true = first_margin
end function opt_true

!> Kendall's tau of the data unless given as a parameter
real(kind=dp) function tau_of(self, x)
class(base_bivariate_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
if (allocated(self%kendall_tau)) then
   tau_of = self%kendall_tau
else
   call kendall_tau(x(:, 1), x(:, 2), tau_of)
end if
end function tau_of

integer function gaussian_n_params(self)
class(gaussian_copula), intent(in) :: self
gaussian_n_params = 1
end function gaussian_n_params

integer function arch_n_params(self)
class(archimedean_copula), intent(in) :: self
arch_n_params = 1
end function arch_n_params

integer function two_params(self)
class(student_t_copula), intent(in) :: self
two_params = 2
end function two_params

real(kind=dp) function zero_tail(self)
class(gaussian_copula), intent(in) :: self
zero_tail = 0.0_dp
end function zero_tail

! ================================================================ Gaussian copula

!> fit rho = sin(pi tau / 2) (itau) or by maximum likelihood (bounded scalar minimization)
subroutine gaussian_fit(self, x, stat)
class(gaussian_copula), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: u(:, :)
type(gaussian_nll) :: obj
type(optimize_result) :: res
integer :: st
u = validate_copula_x(x, stat=st)
if (present(stat)) stat = st
if (st /= 0) return
if (self%itau) then
   self%rho = min(max(sin(pi*tau_of(self, u)/2.0_dp), rho_lower), rho_upper)
else
   obj%x = u
   res = minimize_scalar_bounded(obj, rho_lower, rho_upper, xatol=self%tolerance)
   if (.not. res%success) then
      call raise_error(skf_optimization_error, 'Optimization failed', stat)
      return
   end if
   self%rho = res%x(1)
end if
self%fitted = .true.
end subroutine gaussian_fit

function gaussian_scores(x, rho) result(ld)
real(kind=dp), intent(in) :: x(:, :), rho
real(kind=dp) :: ld(size(x, 1))
real(kind=dp) :: ui(size(x, 1)), vi(size(x, 1))
if (.not. (rho >= -1.0_dp .and. rho <= 1.0_dp)) &
   call raise_error(skf_value_error, 'rho must be between -1 and 1.')
ui = ndtri(x(:, 1))
vi = ndtri(x(:, 2))
ld = -0.5_dp*log1p(-rho**2) - rho*(0.5_dp*rho*(ui**2 + vi**2) - ui*vi)/(1.0_dp - rho**2)
end function gaussian_scores

function gaussian_nll_eval(self, x) result(f)
class(gaussian_nll), intent(inout) :: self
real(kind=dp), intent(in) :: x
real(kind=dp) :: f
f = -sum(gaussian_scores(self%x, x))
end function gaussian_nll_eval

function gaussian_cdf_base(x, rho) result(c)
real(kind=dp), intent(in) :: x(:, :), rho
real(kind=dp) :: c(size(x, 1))
real(kind=dp) :: smaller, larger, lower
integer :: i
do i = 1, size(x, 1)
   smaller = minval(x(i, :))
   larger = maxval(x(i, :))
   c(i) = smaller
   if (smaller > 0.0_dp .and. larger < 1.0_dp) &
      c(i) = bvn_cdf(ndtri(x(i, 1)), ndtri(x(i, 2)), rho)
   lower = max(smaller - (1.0_dp - larger), 0.0_dp)
   c(i) = min(max(c(i), lower), smaller)
end do
end function gaussian_cdf_base

function gaussian_cdf(self, x) result(y)
class(gaussian_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: y(size(x, 1))
y = gaussian_cdf_base(validate_copula_x(x, clip=.false.), self%rho)
end function gaussian_cdf

function gaussian_survival(self, x) result(y)
class(gaussian_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: y(size(x, 1))
y = gaussian_cdf_base(1.0_dp - validate_copula_x(x, clip=.false.), self%rho)
end function gaussian_survival

!> h-function: C(u | v) (first_margin false) or C(v | u) (first_margin true)
function gaussian_pd(self, x, first_margin) result(p)
class(gaussian_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in), optional :: first_margin
real(kind=dp) :: p(size(x, 1))
real(kind=dp) :: y(size(x, 1), 2)
y = margin_swap(validate_copula_x(x), opt_true(first_margin))
p = ndtr((ndtri(y(:, 1)) - self%rho*ndtri(y(:, 2)))/sqrt(1.0_dp - self%rho**2))
end function gaussian_pd

function gaussian_ipd(self, x, first_margin) result(u)
class(gaussian_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in), optional :: first_margin
real(kind=dp) :: u(size(x, 1))
real(kind=dp) :: y(size(x, 1), 2)
y = margin_swap(validate_copula_x(x), opt_true(first_margin))
u = ndtr(ndtri(y(:, 1))*sqrt(1.0_dp - self%rho**2) + self%rho*ndtri(y(:, 2)))
end function gaussian_ipd

function gaussian_score_samples(self, x) result(y)
class(gaussian_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: y(size(x, 1))
y = gaussian_scores(validate_copula_x(x), self%rho)
end function gaussian_score_samples

function gaussian_repr(self) result(s)
class(gaussian_copula), intent(in) :: self
character(len=:), allocatable :: s
s = 'GaussianCopula(rho=' // fixed(self%rho, 3) // ')'
end function gaussian_repr

! ================================================================ Student t copula

!> itau: rho from Kendall's tau and dof by bounded scalar MLE on [2, 50]; otherwise joint MLE
!> of (dof, rho) (skfolio uses L-BFGS-B; a bounded Nelder-Mead finds the same optimum)
subroutine student_t_fit(self, x, stat)
class(student_t_copula), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: u(:, :)
type(student_t_dof_nll) :: obj1
type(student_t_nll) :: obj2
type(optimize_result) :: res
real(kind=dp) :: rho_tau
integer :: st
u = validate_copula_x(x, stat=st)
if (present(stat)) stat = st
if (st /= 0) return
rho_tau = min(max(sin(pi*tau_of(self, u)/2.0_dp), rho_lower), rho_upper)
if (self%itau) then
   obj1%x = u
   obj1%rho = rho_tau
   res = minimize_scalar_bounded(obj1, dof_lower, dof_upper, xatol=self%tolerance)
   if (.not. res%success) then
      call raise_error(skf_optimization_error, 'Optimization failed', stat)
      return
   end if
   self%dof = res%x(1)
   self%rho = rho_tau
else
   obj2%x = u
   res = minimize_box(obj2, [3.0_dp, rho_tau], [dof_lower, rho_lower], [dof_upper, rho_upper], &
      tol=1.0e-10_dp)
   if (.not. res%success) then
      call raise_error(skf_optimization_error, 'Optimization failed', stat)
      return
   end if
   self%dof = res%x(1)
   self%rho = res%x(2)
end if
self%fitted = .true.
end subroutine student_t_fit

function student_t_scores(x, rho, dof) result(ld)
real(kind=dp), intent(in) :: x(:, :), rho, dof
real(kind=dp) :: ld(size(x, 1))
real(kind=dp) :: a, c
real(kind=dp) :: xi(size(x, 1)), yi(size(x, 1))
if (.not. (rho >= -1.0_dp .and. rho <= 1.0_dp)) &
   call raise_error(skf_value_error, 'rho must be between -1 and 1.')
if (.not. (dof >= 1.0_dp .and. dof <= 50.0_dp)) &
   call raise_error(skf_value_error, 'Degrees of freedom `dof` must be between 1 and 50.')
xi = stdtrit(dof, x(:, 1))
yi = stdtrit(dof, x(:, 2))
a = 1.0_dp - rho**2
c = gammaln((dof + 2.0_dp)/2.0_dp) + gammaln(dof/2.0_dp) - 2.0_dp*gammaln((dof + 1.0_dp)/2.0_dp)
ld = c - log(a)/2.0_dp + (dof + 1.0_dp)/2.0_dp*(log1p(xi**2/dof) + log1p(yi**2/dof)) &
   - (dof + 2.0_dp)/2.0_dp*log1p((xi**2 - 2.0_dp*rho*xi*yi + yi**2)/a/dof)
end function student_t_scores

function student_t_dof_nll_eval(self, x) result(f)
class(student_t_dof_nll), intent(inout) :: self
real(kind=dp), intent(in) :: x
real(kind=dp) :: f
f = -sum(student_t_scores(self%x, self%rho, x))
end function student_t_dof_nll_eval

function student_t_nll_eval(self, x) result(f)
class(student_t_nll), intent(inout) :: self
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: f
f = -sum(student_t_scores(self%x, x(2), x(1)))
end function student_t_nll_eval

function t_cdf_integrand_eval(self, x) result(f)
class(t_cdf_integrand), intent(inout) :: self
real(kind=dp), intent(in) :: x
real(kind=dp) :: f, s, c
s = self%a/sin(x/2.0_dp)
c = self%b/cos(x/2.0_dp)
f = exp(self%exponent*log1p(s*s + c*c))/(2.0_dp*pi)
end function t_cdf_integrand_eval

!> Student t copula cdf by the one-dimensional angular integral used by skfolio
function student_t_cdf_base(x, rho, dof) result(c)
real(kind=dp), intent(in) :: x(:, :), rho, dof
real(kind=dp) :: c(size(x, 1))
type(t_cdf_integrand) :: g
real(kind=dp) :: smaller, larger, lower, upper_angle, scale, q1, q2, width, res
real(kind=dp), allocatable :: points(:)
integer :: i, ier
upper_angle = acos(-rho)
scale = 2.0_dp*sqrt(dof)
g%exponent = -dof/2.0_dp
do i = 1, size(x, 1)
   smaller = minval(x(i, :))
   larger = maxval(x(i, :))
   lower = max(smaller - (1.0_dp - larger), 0.0_dp)
   c(i) = smaller
   if (.not. (smaller > 0.0_dp .and. larger < 1.0_dp)) cycle
   q1 = stdtrit(dof, x(i, 1))
   q2 = stdtrit(dof, x(i, 2))
   g%a = (q1 + q2)/scale
   g%b = (q1 - q2)/scale
   width = 2.0_dp*atan2(abs(g%a), hypot(1.0_dp, g%b))
   allocate (points(0))
   if (width > 0.0_dp) then
      do while (width < upper_angle)
         points = [points, width]
         width = width*8.0_dp
      end do
   end if
   res = quad(g, 0.0_dp, upper_angle, epsabs=1.0e-8_dp*smaller, epsrel=1.0e-8_dp, &
      limit=200, points=points, ier=ier)
   deallocate (points)
   if (ier > 0) call skf_warn('Student-t copula CDF integration did not fully converge')
   c(i) = min(max(lower + res, lower), smaller)
end do
end function student_t_cdf_base

function student_t_cdf(self, x) result(y)
class(student_t_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: y(size(x, 1))
y = student_t_cdf_base(validate_copula_x(x, clip=.false.), self%rho, self%dof)
end function student_t_cdf

function student_t_survival(self, x) result(y)
class(student_t_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: y(size(x, 1))
y = student_t_cdf_base(1.0_dp - validate_copula_x(x, clip=.false.), self%rho, self%dof)
end function student_t_survival

function student_t_pd(self, x, first_margin) result(p)
class(student_t_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in), optional :: first_margin
real(kind=dp) :: p(size(x, 1))
real(kind=dp) :: y(size(x, 1), 2), ui(size(x, 1)), vi(size(x, 1)), z(size(x, 1))
y = margin_swap(validate_copula_x(x), opt_true(first_margin))
ui = stdtrit(self%dof, y(:, 1))
vi = stdtrit(self%dof, y(:, 2))
z = (ui - self%rho*vi)/sqrt((1.0_dp - self%rho**2)*(self%dof + vi**2)/(self%dof + 1.0_dp))
p = stdtr(self%dof + 1.0_dp, z)
end function student_t_pd

function student_t_ipd(self, x, first_margin) result(u)
class(student_t_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in), optional :: first_margin
real(kind=dp) :: u(size(x, 1))
real(kind=dp) :: y(size(x, 1), 2), pi_(size(x, 1)), vi(size(x, 1))
y = margin_swap(validate_copula_x(x), opt_true(first_margin))
pi_ = stdtrit(self%dof + 1.0_dp, y(:, 1))
vi = stdtrit(self%dof, y(:, 2))
u = stdtr(self%dof, pi_*sqrt((self%dof + vi**2)/(self%dof + 1.0_dp)*(1.0_dp - self%rho**2)) &
   + self%rho*vi)
end function student_t_ipd

function student_t_score_samples(self, x) result(y)
class(student_t_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: y(size(x, 1))
y = student_t_scores(validate_copula_x(x), self%rho, self%dof)
end function student_t_score_samples

real(kind=dp) function student_t_tail(self)
class(student_t_copula), intent(in) :: self
student_t_tail = 2.0_dp*stdtr(self%dof + 1.0_dp, &
   -sqrt((self%dof + 1.0_dp)*(1.0_dp - self%rho)/(1.0_dp + self%rho)))
end function student_t_tail

function student_t_repr(self) result(s)
class(student_t_copula), intent(in) :: self
character(len=:), allocatable :: s
s = 'StudentTCopula(rho=' // fixed(self%rho, 3) // ', dof=' // fixed(self%dof, 2) // ')'
end function student_t_repr

! ================================================================ independent copula

subroutine independent_fit(self, x, stat)
class(independent_copula), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: u(:, :)
integer :: st
u = validate_copula_x(x, stat=st)
if (present(stat)) stat = st
if (st == 0) self%fitted = .true.
end subroutine independent_fit

function independent_cdf(self, x) result(y)
class(independent_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: y(size(x, 1))
real(kind=dp) :: u(size(x, 1), 2)
u = validate_copula_x(x, clip=.false.)
y = u(:, 1)*u(:, 2)
end function independent_cdf

function independent_survival(self, x) result(y)
class(independent_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: y(size(x, 1))
real(kind=dp) :: u(size(x, 1), 2)
u = validate_copula_x(x, clip=.false.)
y = (1.0_dp - u(:, 1))*(1.0_dp - u(:, 2))
end function independent_survival

!> h-function and its inverse: u (or v when first_margin is true)
function independent_pd(self, x, first_margin) result(p)
class(independent_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in), optional :: first_margin
real(kind=dp) :: p(size(x, 1))
real(kind=dp) :: u(size(x, 1), 2)
u = validate_copula_x(x)
if (opt_true(first_margin)) then
   p = u(:, 2)
else
   p = u(:, 1)
end if
end function independent_pd

function independent_score_samples(self, x) result(y)
class(independent_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: y(size(x, 1))
real(kind=dp) :: u(size(x, 1), 2)
u = validate_copula_x(x)
y = 0.0_dp
end function independent_score_samples

real(kind=dp) function independent_tail(self)
class(independent_copula), intent(in) :: self
independent_tail = 0.0_dp
end function independent_tail

integer function independent_n_params(self)
class(independent_copula), intent(in) :: self
independent_n_params = 0
end function independent_n_params

function independent_repr(self) result(s)
class(independent_copula), intent(in) :: self
character(len=:), allocatable :: s
s = 'IndependentCopula()'
end function independent_repr

! ================================================================ Archimedean copulas

function arch_nll_eval(self, x) result(f)
class(arch_nll), intent(inout) :: self
real(kind=dp), intent(in) :: x
real(kind=dp) :: f
f = -sum(self%copula%base_scores(self%x, x))
end function arch_nll_eval

!> itau: theta from Kendall's tau and the rotation with the highest likelihood; otherwise
!> bounded MLE of theta for each rotation, keeping the best (_select_theta_and_rotation_mle)
subroutine arch_fit(self, x, stat)
class(archimedean_copula), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: u(:, :)
type(arch_nll) :: obj
type(optimize_result) :: res
real(kind=dp) :: best, v
integer :: st, rot
logical :: found
u = validate_copula_x(x, stat=st)
if (present(stat)) stat = st
if (st /= 0) return
allocate (obj%copula, source=self)
if (self%itau) then
   self%theta = self%theta_from_tau(tau_of(self, u))
   best = huge(1.0_dp)
   do rot = copula_rotation_r0, copula_rotation_r270
      obj%x = apply_copula_rotation(u, rot)
      v = obj%eval(self%theta)
      if (rot == copula_rotation_r0 .or. v < best) then
         best = v
         self%rotation = rot
      end if
   end do
else
   found = .false.
   best = huge(1.0_dp)
   do rot = copula_rotation_r0, copula_rotation_r270
      obj%x = apply_copula_rotation(u, rot)
      res = minimize_scalar_bounded(obj, self%theta_lower, self%theta_upper, &
         xatol=self%tolerance)
      if (.not. res%success) then
         call skf_warn('Optimization failed for rotation ' // rotation_name(rot))
         cycle
      end if
      if (.not. found .or. res%fun < best) then
         found = .true.
         best = res%fun
         self%theta = res%x(1)
         self%rotation = rot
      end if
   end do
   if (.not. found) then
      call raise_error(skf_optimization_error, 'Optimization failed for all rotations', stat)
      return
   end if
end if
self%fitted = .true.
end subroutine arch_fit

!> cdf with rotation (_apply_rotation_cdf)
function arch_cdf(self, x) result(c)
class(archimedean_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: c(size(x, 1))
real(kind=dp) :: u(size(x, 1), 2), r(size(x, 1), 2), ub(size(x, 1)), lb(size(x, 1))
logical :: interior(size(x, 1))
real(kind=dp), allocatable :: ri(:, :), ci(:)
integer :: i, k
u = validate_copula_x(x, clip=.false.)
ub = min(u(:, 1), u(:, 2))
lb = max(ub - (1.0_dp - max(u(:, 1), u(:, 2))), 0.0_dp)
r = apply_copula_rotation(u, self%rotation)
c = min(r(:, 1), r(:, 2))
interior = c > 0.0_dp .and. max(r(:, 1), r(:, 2)) < 1.0_dp
if (any(interior)) then
   allocate (ri(count(interior), 2))
   ri(:, 1) = pack(r(:, 1), interior)
   ri(:, 2) = pack(r(:, 2), interior)
   ci = self%base_cdf(ri)
   k = 0
   do i = 1, size(c)
      if (interior(i)) then
         k = k + 1
         c(i) = ci(k)
      end if
   end do
end if
select case (self%rotation)
case (copula_rotation_r90)
   c = u(:, 2) - c
case (copula_rotation_r180)
   c = u(:, 1) + u(:, 2) - 1.0_dp + c
case (copula_rotation_r270)
   c = u(:, 1) - c
end select
c = min(max(c, lb), ub)
end function arch_cdf

!> partial derivatives (or their inverses) with rotation
!> (_apply_rotation_partial_derivatives)
function rotated_pd(self, x, first_margin, inverse) result(z)
class(archimedean_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in) :: first_margin, inverse
real(kind=dp) :: z(size(x, 1))
real(kind=dp) :: r(size(x, 1), 2)
r = apply_copula_rotation(x, self%rotation)
select case (self%rotation)
case (copula_rotation_r0)
   z = h(r, first_margin)
case (copula_rotation_r90)
   if (first_margin) then
      z = h(r, .not. first_margin)
   else
      z = 1.0_dp - h(r, .not. first_margin)
   end if
case (copula_rotation_r180)
   z = 1.0_dp - h(r, first_margin)
case default
   if (first_margin) then
      z = 1.0_dp - h(r, .not. first_margin)
   else
      z = h(r, .not. first_margin)
   end if
end select
contains
   function h(y, fm) result(v)
   real(kind=dp), intent(in) :: y(:, :)
   logical, intent(in) :: fm
   real(kind=dp) :: v(size(y, 1))
   if (inverse) then
      v = self%base_ipd(y, fm)
   else
      v = self%base_pd(y, fm)
   end if
   end function h
end function rotated_pd

function arch_pd(self, x, first_margin) result(p)
class(archimedean_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in), optional :: first_margin
real(kind=dp) :: p(size(x, 1))
p = rotated_pd(self, validate_copula_x(x), opt_true(first_margin), .false.)
end function arch_pd

function arch_ipd(self, x, first_margin) result(p)
class(archimedean_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in), optional :: first_margin
real(kind=dp) :: p(size(x, 1))
p = rotated_pd(self, validate_copula_x(x), opt_true(first_margin), .true.)
end function arch_ipd

function arch_score_samples(self, x) result(y)
class(archimedean_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: y(size(x, 1))
y = self%base_scores(apply_copula_rotation(validate_copula_x(x), self%rotation), self%theta)
end function arch_score_samples

real(kind=dp) function arch_lower_tail(self)
class(archimedean_copula), intent(in) :: self
arch_lower_tail = 0.0_dp
if (self%lower_tail_at_r0()) then
   if (self%rotation == copula_rotation_r0) arch_lower_tail = self%base_tail_dependence()
else
   if (self%rotation == copula_rotation_r180) arch_lower_tail = self%base_tail_dependence()
end if
end function arch_lower_tail

real(kind=dp) function arch_upper_tail(self)
class(archimedean_copula), intent(in) :: self
arch_upper_tail = 0.0_dp
if (self%lower_tail_at_r0()) then
   if (self%rotation == copula_rotation_r180) arch_upper_tail = self%base_tail_dependence()
else
   if (self%rotation == copula_rotation_r0) arch_upper_tail = self%base_tail_dependence()
end if
end function arch_upper_tail

function arch_repr(self) result(s)
class(archimedean_copula), intent(in) :: self
character(len=:), allocatable :: s
select type (self)
type is (clayton_copula)
   s = 'ClaytonCopula'
type is (gumbel_copula)
   s = 'GumbelCopula'
type is (joe_copula)
   s = 'JoeCopula'
class default
   s = 'ArchimedeanCopula'
end select
s = s // '(theta=' // fixed(self%theta, 2) // ', rot=' // rotation_name(self%rotation) // ')'
end function arch_repr

logical function true_fn(self)
class(clayton_copula), intent(in) :: self
true_fn = .true.
end function true_fn

logical function false_fn(self)
class(archimedean_copula), intent(in) :: self
false_fn = .false.
end function false_fn

real(kind=dp) function gumbel_joe_tail(self)
class(archimedean_copula), intent(in) :: self
gumbel_joe_tail = 2.0_dp - 2.0_dp**(1.0_dp/self%theta)
end function gumbel_joe_tail

! ---------------------------------------------------------------- Clayton

function new_clayton(itau, kendall_tau, tolerance, random_state) result(c)
logical, intent(in), optional :: itau
real(kind=dp), intent(in), optional :: kendall_tau, tolerance
integer, intent(in), optional :: random_state
type(clayton_copula) :: c
c%theta_lower = 1.0e-4_dp
c%theta_upper = 50.0_dp
call set_common(c, itau, kendall_tau, tolerance, random_state)
end function new_clayton

subroutine set_common(c, itau, kendall_tau, tolerance, random_state)
class(base_bivariate_copula), intent(inout) :: c
logical, intent(in), optional :: itau
real(kind=dp), intent(in), optional :: kendall_tau, tolerance
integer, intent(in), optional :: random_state
if (present(itau)) c%itau = itau
if (present(kendall_tau)) c%kendall_tau = kendall_tau
if (present(tolerance)) c%tolerance = tolerance
if (present(random_state)) c%random_state = random_state
end subroutine set_common

real(kind=dp) function clayton_theta(self, tau)
class(clayton_copula), intent(in) :: self
real(kind=dp), intent(in) :: tau
real(kind=dp) :: t
t = min(abs(tau), 0.9999_dp)
clayton_theta = min(max(2.0_dp*t/(1.0_dp - t), self%theta_lower), self%theta_upper)
end function clayton_theta

function clayton_scores(self, x, theta) result(ld)
class(clayton_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :), theta
real(kind=dp) :: ld(size(x, 1))
real(kind=dp) :: lx(size(x, 1)), ly(size(x, 1))
if (theta <= 0.0_dp) call raise_error(skf_value_error, &
   'Theta must be greater than 1 for the Clayton copula.')
lx = log(x(:, 1))
ly = log(x(:, 2))
ld = log1p(theta) - (2.0_dp + 1.0_dp/theta)*log1p(expm1(-theta*lx) + expm1(-theta*ly)) &
   - (1.0_dp + theta)*(lx + ly)
end function clayton_scores

function clayton_cdf(self, x) result(c)
class(clayton_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: c(size(x, 1))
real(kind=dp) :: s(size(x, 1)), ls(size(x, 1)), ll(size(x, 1)), term(size(x, 1))
s = min(x(:, 1), x(:, 2))
ls = log(s)
ll = log(max(x(:, 1), x(:, 2)))
term = exp(self%theta*(ls - ll))*(-expm1(self%theta*ll))
c = s*exp(-log1p(term)/self%theta)
end function clayton_cdf

function clayton_pd(self, x, first_margin) result(p)
class(clayton_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in) :: first_margin
real(kind=dp) :: p(size(x, 1))
real(kind=dp) :: y(size(x, 1), 2)
y = margin_swap(x, first_margin)
p = (1.0_dp + y(:, 2)**self%theta*(y(:, 1)**(-self%theta) - 1.0_dp))** &
   (-(1.0_dp + 1.0_dp/self%theta))
end function clayton_pd

function clayton_ipd(self, x, first_margin) result(p)
class(clayton_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in) :: first_margin
real(kind=dp) :: p(size(x, 1))
real(kind=dp) :: y(size(x, 1), 2)
y = margin_swap(x, first_margin)
p = (1.0_dp + y(:, 2)**(-self%theta)*(y(:, 1)**(-self%theta/(self%theta + 1.0_dp)) &
   - 1.0_dp))**(-1.0_dp/self%theta)
end function clayton_ipd

real(kind=dp) function clayton_tail(self)
class(clayton_copula), intent(in) :: self
clayton_tail = 2.0_dp**(-1.0_dp/self%theta)
end function clayton_tail

! ---------------------------------------------------------------- Gumbel

function new_gumbel(itau, kendall_tau, tolerance, random_state) result(c)
logical, intent(in), optional :: itau
real(kind=dp), intent(in), optional :: kendall_tau, tolerance
integer, intent(in), optional :: random_state
type(gumbel_copula) :: c
c%theta_lower = 1.0001_dp
c%theta_upper = 80.0_dp
call set_common(c, itau, kendall_tau, tolerance, random_state)
end function new_gumbel

real(kind=dp) function gumbel_theta(self, tau)
class(gumbel_copula), intent(in) :: self
real(kind=dp), intent(in) :: tau
real(kind=dp) :: t
t = min(abs(tau), 0.9999_dp)
gumbel_theta = min(max(1.0_dp/(1.0_dp - t), self%theta_lower), self%theta_upper)
end function gumbel_theta

function gumbel_scores(self, x, theta) result(ld)
class(gumbel_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :), theta
real(kind=dp) :: ld(size(x, 1))
real(kind=dp) :: z(size(x, 1), 2), s(size(x, 1))
if (theta <= 1.0_dp) call raise_error(skf_value_error, &
   'Theta must be greater than 1 for the Gumbel copula.')
z = -log(x)
s = (z(:, 1)**theta + z(:, 2)**theta)**(1.0_dp/theta)
s = max(s, 1.0e-10_dp)
ld = -s + log(s + theta - 1.0_dp) + (1.0_dp - 2.0_dp*theta)*log(s) &
   + (theta - 1.0_dp)*log(z(:, 1)*z(:, 2)) + (z(:, 1) + z(:, 2))
end function gumbel_scores

function gumbel_cdf(self, x) result(c)
class(gumbel_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: c(size(x, 1))
real(kind=dp) :: z(size(x, 1), 2), s(size(x, 1)), l(size(x, 1))
z = -log(x)
s = min(z(:, 1), z(:, 2))
l = max(z(:, 1), z(:, 2))
c = exp(-(l*exp(log1p((s/l)**self%theta)/self%theta)))
end function gumbel_cdf

function gumbel_pd(self, x, first_margin) result(p)
class(gumbel_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in) :: first_margin
real(kind=dp) :: p(size(x, 1))
real(kind=dp) :: y(size(x, 1), 2), a(size(x, 1)), b(size(x, 1)), t
t = self%theta
y = margin_swap(x, first_margin)
a = -log(y(:, 1))
b = -log(y(:, 2))
p = exp(-(a**t + b**t)**(1.0_dp/t))*((a/b)**t + 1.0_dp)**(1.0_dp/t - 1.0_dp)/y(:, 2)
end function gumbel_pd

!> inverse h-function by the vectorized fixed-point iteration of skfolio (stops when the
!> largest change over all rows is below 1e-8)
function gumbel_ipd(self, x, first_margin) result(u)
class(gumbel_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in) :: first_margin
real(kind=dp) :: u(size(x, 1))
real(kind=dp) :: y(size(x, 1), 2), p(size(x, 1)), v(size(x, 1)), s(size(x, 1)), &
   xx(size(x, 1)), xn(size(x, 1)), t, diff
integer :: it
t = self%theta
y = margin_swap(x, first_margin)
p = -log(y(:, 1))
v = -log(y(:, 2))
s = v + p + log(v)*(t - 1.0_dp)
xx = v
do it = 1, 50
   xn = xx*(s - (t - 1.0_dp)*(log(xx) - 1.0_dp))/(t + xx - 1.0_dp)
   xn = max(xn, xx)
   diff = maxval(abs(xn - xx))
   xx = xn
   if (diff < 1.0e-8_dp) exit
end do
u = exp(-(xx**t - v**t)**(1.0_dp/t))
end function gumbel_ipd

! ---------------------------------------------------------------- Joe

function new_joe(itau, kendall_tau, tolerance, random_state) result(c)
logical, intent(in), optional :: itau
real(kind=dp), intent(in), optional :: kendall_tau, tolerance
integer, intent(in), optional :: random_state
type(joe_copula) :: c
c%theta_lower = 1.005_dp
c%theta_upper = 20.0_dp
call set_common(c, itau, kendall_tau, tolerance, random_state)
end function new_joe

function joe_tau_diff_eval(self, x) result(f)
class(joe_tau_diff), intent(inout) :: self
real(kind=dp), intent(in) :: x
real(kind=dp) :: f
f = 1.0_dp + 2.0_dp/(2.0_dp - x)*((1.0_dp - euler_gamma) - digamma(2.0_dp/x + 1.0_dp)) &
   - self%tau
end function joe_tau_diff_eval

!> theta solving tau(theta) = |tau| by brentq on the theta bounds (or the closest bound)
real(kind=dp) function joe_theta(self, tau)
class(joe_copula), intent(in) :: self
real(kind=dp), intent(in) :: tau
type(joe_tau_diff) :: g
real(kind=dp) :: fa, fb
g%tau = abs(tau)
fa = g%eval(self%theta_lower)
fb = g%eval(self%theta_upper)
if (fa*fb > 0.0_dp) then
   if (abs(fa) < abs(fb)) then
      joe_theta = self%theta_lower
   else
      joe_theta = self%theta_upper
   end if
else
   joe_theta = brentq(g, self%theta_lower, self%theta_upper)
end if
end function joe_theta

function joe_scores(self, x, theta) result(ld)
class(joe_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :), theta
real(kind=dp) :: ld(size(x, 1))
real(kind=dp) :: a(size(x, 1)), b(size(x, 1)), ab(size(x, 1)), d(size(x, 1))
if (theta <= 1.0_dp) call raise_error(skf_value_error, &
   'Theta must be greater than 1 for the Joe copula.')
a = log1p(-x(:, 1))
b = log1p(-x(:, 2))
ab = a + b
d = exp(a*theta) + exp(b*theta) - exp(ab*theta)
ld = (1.0_dp/theta - 2.0_dp)*log(d) + ab*(theta - 1.0_dp) + log(theta - 1.0_dp + d)
end function joe_scores

function joe_cdf(self, x) result(c)
class(joe_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: c(size(x, 1))
real(kind=dp) :: z(size(x, 1), 2), w(size(x, 1)), t
t = self%theta
z = (1.0_dp - x)**t
c = 1.0_dp - (z(:, 1) + z(:, 2) - z(:, 1)*z(:, 2))**(1.0_dp/t)
w = (-expm1(t*log1p(-x(:, 1))))*(-expm1(t*log1p(-x(:, 2))))
where (w < 0.5_dp) c = -expm1(log1p(-w)/t)
end function joe_cdf

function joe_pd(self, x, first_margin) result(p)
class(joe_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in) :: first_margin
real(kind=dp) :: p(size(x, 1))
real(kind=dp) :: y(size(x, 1), 2), a(size(x, 1)), b(size(x, 1)), t
t = self%theta
y = margin_swap(x, first_margin)
a = (1.0_dp - y(:, 1))**t
b = (1.0_dp - y(:, 2))**t
p = (1.0_dp + a/b - a)**(1.0_dp/t - 1.0_dp)*(1.0_dp - a)
end function joe_pd

!> inverse h-function by skfolio's vectorized Newton iteration
function joe_ipd(self, x, first_margin) result(u)
class(joe_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in) :: first_margin
real(kind=dp) :: u(size(x, 1))
real(kind=dp) :: y(size(x, 1), 2), p(size(x, 1)), v(size(x, 1)), yy(size(x, 1)), &
   xx(size(x, 1)), k(size(x, 1)), w(size(x, 1)), xn(size(x, 1)), t, diff
integer :: it
t = self%theta
y = margin_swap(x, first_margin)
p = y(:, 1)
v = y(:, 2)
yy = (1.0_dp - v)**t
xx = ((1.0_dp - v)*((1.0_dp - p)**(1.0_dp/t - 1.0_dp) - 1.0_dp)/yy + 1.0_dp)**(t/(1.0_dp - t))
do it = 1, 50
   k = (xx - 1.0_dp)*yy
   w = ((1.0_dp/yy - 1.0_dp)*xx + 1.0_dp)**(1.0_dp/t)
   xn = xx - t*(k - xx)*(p*(-k + xx) + k*w)/((yy - 1.0_dp)*k - t*yy)/w
   xn = min(max(xn, 0.0_dp), 1.0_dp)
   diff = maxval(abs(xn - xx))
   xx = xn
   if (diff < 1.0e-8_dp) exit
end do
u = 1.0_dp - xx**(1.0_dp/t)
end function joe_ipd

! ================================================================ selection

!> [GaussianCopula(), StudentTCopula(), ClaytonCopula(), GumbelCopula(), JoeCopula()]
function default_copula_candidates() result(c)
type(copula_holder), allocatable :: c(:)
allocate (c(5))
allocate (c(1)%copula, source=gaussian_copula())
allocate (c(2)%copula, source=student_t_copula())
allocate (c(3)%copula, source=clayton_copula())
allocate (c(4)%copula, source=gumbel_copula())
allocate (c(5)%copula, source=joe_copula())
end function default_copula_candidates

!> select_bivariate_copula: the independent copula when Kendall's tau test p-value is at
!> least independence_level (default 0.05), otherwise the candidate (default
!> default_copula_candidates()) with the lowest AIC or BIC; candidates fitted by itau receive
!> the precomputed Kendall's tau
subroutine select_bivariate_copula(x, selected, candidates, selection_criterion, &
   independence_level)
real(kind=dp), intent(in) :: x(:, :)
class(base_bivariate_copula), allocatable, intent(out) :: selected
type(copula_holder), intent(in), optional :: candidates(:)
integer, intent(in), optional :: selection_criterion
real(kind=dp), intent(in), optional :: independence_level
type(copula_holder), allocatable :: c(:)
class(base_bivariate_copula), allocatable :: cop
real(kind=dp) :: tau, pval, level, v, best
integer :: crit, i
crit = selection_criterion_aic
if (present(selection_criterion)) crit = selection_criterion
level = 0.05_dp
if (present(independence_level)) level = independence_level
if (size(x, 2) /= 2) call raise_error(skf_value_error, &
   'X must contain two columns for Bivariate Copula')
call kendall_tau(x(:, 1), x(:, 2), tau, pval)
if (pval >= level) then
   allocate (independent_copula :: selected)
   call selected%fit(x)
   return
end if
if (present(candidates)) then
   c = candidates
else
   c = default_copula_candidates()
end if
best = huge(1.0_dp)
do i = 1, size(c)
   allocate (cop, source=c(i)%copula)
   cop%fitted = .false.
   if (cop%itau .and. .not. allocated(cop%kendall_tau)) cop%kendall_tau = tau
   call cop%fit(x)
   if (crit == selection_criterion_bic) then
      v = cop%bic(x)
   else
      v = cop%aic(x)
   end if
   if (.not. allocated(selected) .or. v < best) then
      best = v
      if (allocated(selected)) deallocate (selected)
      call move_alloc(cop, selected)
   else
      deallocate (cop)
   end if
end do
end subroutine select_bivariate_copula

end module skf_copula

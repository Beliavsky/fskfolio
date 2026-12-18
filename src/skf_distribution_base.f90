!> Base types of the distribution estimators.
!> Translation of skfolio/distribution/_base.py, univariate/_base.py, copula/_base.py and
!> multivariate/_base.py.
!>
!> - base_univariate_dist: univariate distributions fitted by maximum likelihood (skfolio's
!>   BaseUnivariateDist). skfolio's optional `loc` and `scale` parameters (None = estimated)
!>   are the allocatable components fixed_loc and fixed_scale (unallocated = None); the fitted
!>   `loc_` and `scale_` are loc and scale.
!> - base_bivariate_copula: bivariate copulas on [0, 1]^2 (BaseBivariateCopula); data are
!>   u(n_observations, 2).
!> - base_multivariate_dist: multivariate distributions (BaseMultivariateDist).
!> Plotting methods are not translated.
module skf_distribution_base
use skf_kinds, only: dp, raise_error, skf_value_error
use skf_random, only: random_generator, check_random_state
implicit none
private
public :: base_distribution, base_univariate_dist, base_bivariate_copula, base_multivariate_dist, &
   univariate_holder, copula_holder, conditioning_item, selection_criterion_aic, &
   selection_criterion_bic, uniform_marginal_epsilon, validate_copula_x, information_criterion, &
   conditioning_value, conditioning_bounds, conditioning_array

!> SelectionCriterion
integer, parameter :: selection_criterion_aic = 1  !< Akaike Information Criterion
integer, parameter :: selection_criterion_bic = 2  !< Bayesian Information Criterion

!> copula inputs are clipped to [eps, 1 - eps] (UNIFORM_MARGINAL_EPSILON)
real(kind=dp), parameter :: uniform_marginal_epsilon = 1.0e-9_dp

!> kinds of conditioning in base_multivariate_dist%sample
integer, parameter :: conditioning_value = 1   !< a fixed value
integer, parameter :: conditioning_bounds = 2  !< a (min, max) interval
integer, parameter :: conditioning_array = 3   !< one value per sample

!> BaseDistribution
type, abstract :: base_distribution
   integer :: random_state = -1   !< seed of the random generator used by sample (< 0: None)
   logical :: fitted = .false.    !< true once fit has succeeded
contains
   procedure(n_params_interface), deferred :: n_params
   procedure(repr_interface), deferred :: fitted_repr
end type base_distribution

!> BaseUnivariateDist
type, abstract, extends(base_distribution) :: base_univariate_dist
   real(kind=dp), allocatable :: fixed_loc    !< parameter loc: fixed location (None if unset)
   real(kind=dp), allocatable :: fixed_scale  !< parameter scale: fixed scale (None if unset)
   real(kind=dp) :: loc = 0.0_dp              !< fitted location (loc_)
   real(kind=dp) :: scale = 1.0_dp            !< fitted scale (scale_)
contains
   procedure(univariate_fit_interface), deferred :: fit
   procedure(univariate_eval_interface), deferred :: logpdf
   procedure(univariate_eval_interface), deferred :: cdf
   procedure(univariate_eval_interface), deferred :: ppf
   procedure(n_shapes_interface), deferred :: n_scipy_params
   procedure :: n_params => univariate_n_params
   procedure :: score_samples => univariate_score_samples
   procedure :: score => univariate_score
   procedure :: aic => univariate_aic
   procedure :: bic => univariate_bic
   procedure :: sample => univariate_sample
end type base_univariate_dist

!> BaseBivariateCopula; itau, kendall_tau and tolerance are the common parameters of the
!> parametric copulas (unused by IndependentCopula)
type, abstract, extends(base_distribution) :: base_bivariate_copula
   logical :: itau = .true.                 !< fit by inversion of Kendall's tau (else by MLE)
   real(kind=dp), allocatable :: kendall_tau !< precomputed Kendall's tau (None if unset)
   real(kind=dp) :: tolerance = 1.0e-4_dp   !< convergence tolerance of the MLE
contains
   procedure(copula_fit_interface), deferred :: fit
   procedure(copula_eval_interface), deferred :: cdf
   procedure(copula_pd_interface), deferred :: partial_derivative
   procedure(copula_pd_interface), deferred :: inverse_partial_derivative
   procedure(copula_eval_interface), deferred :: score_samples
   procedure(real_interface), deferred :: lower_tail_dependence
   procedure(real_interface), deferred :: upper_tail_dependence
   procedure :: survival_probability => copula_survival_probability
   procedure :: score => copula_score
   procedure :: aic => copula_aic
   procedure :: bic => copula_bic
   procedure :: sample => copula_sample
   procedure :: tail_concentration => copula_tail_concentration
end type base_bivariate_copula

!> a conditioning of the sampling of a multivariate distribution on one asset: a fixed value,
!> an interval (min, max) (use -huge/huge or infinities for open ends) or one value per sample
type :: conditioning_item
   integer :: asset = 0                 !< asset index (1-based)
   integer :: kind = conditioning_value !< conditioning_value, conditioning_bounds or _array
   real(kind=dp) :: value = 0.0_dp
   real(kind=dp) :: lower = 0.0_dp
   real(kind=dp) :: upper = 0.0_dp
   real(kind=dp), allocatable :: values(:)
end type conditioning_item

!> BaseMultivariateDist
type, abstract, extends(base_distribution) :: base_multivariate_dist
   integer :: n_features_in = 0
contains
   procedure(multivariate_fit_interface), deferred :: fit
   procedure(multivariate_eval_interface), deferred :: score_samples
   procedure(multivariate_sample_interface), deferred :: sample
   procedure :: score => multivariate_score
   procedure :: aic => multivariate_aic
   procedure :: bic => multivariate_bic
end type base_multivariate_dist

!> polymorphic container for lists of candidate distributions
type :: univariate_holder
   class(base_univariate_dist), allocatable :: dist
end type univariate_holder

!> polymorphic container for lists of candidate copulas
type :: copula_holder
   class(base_bivariate_copula), allocatable :: copula
end type copula_holder

abstract interface
   integer function n_params_interface(self)
      import :: base_distribution
      class(base_distribution), intent(in) :: self
   end function n_params_interface
   function repr_interface(self) result(s)
      import :: base_distribution
      class(base_distribution), intent(in) :: self
      character(len=:), allocatable :: s
   end function repr_interface
   integer function n_shapes_interface(self)
      import :: base_univariate_dist
      class(base_univariate_dist), intent(in) :: self
   end function n_shapes_interface
   subroutine univariate_fit_interface(self, x, stat)
      import :: base_univariate_dist, dp
      class(base_univariate_dist), intent(inout) :: self
      real(kind=dp), intent(in) :: x(:)
      integer, intent(out), optional :: stat
   end subroutine univariate_fit_interface
   function univariate_eval_interface(self, x) result(y)
      import :: base_univariate_dist, dp
      class(base_univariate_dist), intent(in) :: self
      real(kind=dp), intent(in) :: x(:)
      real(kind=dp) :: y(size(x))
   end function univariate_eval_interface
   subroutine copula_fit_interface(self, x, stat)
      import :: base_bivariate_copula, dp
      class(base_bivariate_copula), intent(inout) :: self
      real(kind=dp), intent(in) :: x(:, :)
      integer, intent(out), optional :: stat
   end subroutine copula_fit_interface
   function copula_eval_interface(self, x) result(y)
      import :: base_bivariate_copula, dp
      class(base_bivariate_copula), intent(in) :: self
      real(kind=dp), intent(in) :: x(:, :)
      real(kind=dp) :: y(size(x, 1))
   end function copula_eval_interface
   function copula_pd_interface(self, x, first_margin) result(y)
      import :: base_bivariate_copula, dp
      class(base_bivariate_copula), intent(in) :: self
      real(kind=dp), intent(in) :: x(:, :)
      logical, intent(in), optional :: first_margin
      real(kind=dp) :: y(size(x, 1))
   end function copula_pd_interface
   real(kind=dp) function real_interface(self)
      import :: base_bivariate_copula, dp
      class(base_bivariate_copula), intent(in) :: self
   end function real_interface
   subroutine multivariate_fit_interface(self, x, stat)
      import :: base_multivariate_dist, dp
      class(base_multivariate_dist), intent(inout) :: self
      real(kind=dp), intent(in) :: x(:, :)
      integer, intent(out), optional :: stat
   end subroutine multivariate_fit_interface
   function multivariate_eval_interface(self, x) result(y)
      import :: base_multivariate_dist, dp
      class(base_multivariate_dist), intent(inout) :: self
      real(kind=dp), intent(in) :: x(:, :)
      real(kind=dp) :: y(size(x, 1))
   end function multivariate_eval_interface
   function multivariate_sample_interface(self, n_samples, conditioning, rng) result(x)
      import :: base_multivariate_dist, dp, conditioning_item, random_generator
      class(base_multivariate_dist), intent(inout) :: self
      integer, intent(in) :: n_samples
      type(conditioning_item), intent(in), optional :: conditioning(:)
      type(random_generator), intent(inout), optional :: rng
      real(kind=dp), allocatable :: x(:, :)
   end function multivariate_sample_interface
end interface

contains

!> AIC = 2 (k - log L) or BIC = -2 log L + k log(n)
pure function information_criterion(criterion, log_likelihood, n_params, n_obs) result(v)
integer, intent(in) :: criterion, n_params, n_obs
real(kind=dp), intent(in) :: log_likelihood
real(kind=dp) :: v
if (criterion == selection_criterion_bic) then
   v = -2.0_dp*log_likelihood + real(n_params, dp)*log(real(n_obs, dp))
else
   v = 2.0_dp*(real(n_params, dp) - log_likelihood)
end if
end function information_criterion

!> number of fitted parameters: the scipy parameters minus the fixed loc and scale
integer function univariate_n_params(self)
class(base_univariate_dist), intent(in) :: self
univariate_n_params = self%n_scipy_params()
if (allocated(self%fixed_loc)) univariate_n_params = univariate_n_params - 1
if (allocated(self%fixed_scale)) univariate_n_params = univariate_n_params - 1
end function univariate_n_params

!> log-likelihood of each sample (log-pdf)
function univariate_score_samples(self, x) result(y)
class(base_univariate_dist), intent(in) :: self
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: y(size(x))
y = self%logpdf(x)
end function univariate_score_samples

!> total log-likelihood
real(kind=dp) function univariate_score(self, x)
class(base_univariate_dist), intent(in) :: self
real(kind=dp), intent(in) :: x(:)
univariate_score = sum(self%logpdf(x))
end function univariate_score

real(kind=dp) function univariate_aic(self, x)
class(base_univariate_dist), intent(in) :: self
real(kind=dp), intent(in) :: x(:)
univariate_aic = information_criterion(selection_criterion_aic, self%score(x), &
   self%n_params(), size(x))
end function univariate_aic

real(kind=dp) function univariate_bic(self, x)
class(base_univariate_dist), intent(in) :: self
real(kind=dp), intent(in) :: x(:)
univariate_bic = information_criterion(selection_criterion_bic, self%score(x), &
   self%n_params(), size(x))
end function univariate_bic

!> n_samples draws from the fitted distribution, by inversion of the cdf (types override it
!> with direct generators); rng defaults to a generator seeded with random_state
function univariate_sample(self, n_samples, rng) result(x)
class(base_univariate_dist), intent(in) :: self
integer, intent(in) :: n_samples
type(random_generator), intent(inout), optional :: rng
real(kind=dp) :: x(n_samples)
type(random_generator) :: g
if (present(rng)) then
   x = self%ppf(rng%uniform_vector(n_samples))
else
   g = check_random_state(self%random_state)
   x = self%ppf(g%uniform_vector(n_samples))
end if
end function univariate_sample

!> validate copula inputs (two columns in [0, 1]) and clip them to
!> [uniform_marginal_epsilon, 1 - uniform_marginal_epsilon] unless clip is false
function validate_copula_x(x, clip, stat) result(y)
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in), optional :: clip
integer, intent(out), optional :: stat
real(kind=dp) :: y(size(x, 1), size(x, 2))
logical :: c
if (present(stat)) stat = 0
y = x
if (size(x, 2) /= 2) then
   call raise_error(skf_value_error, 'X must contain two columns for Bivariate Copula', stat)
   return
end if
if (.not. all(x >= 0.0_dp .and. x <= 1.0_dp)) then
   call raise_error(skf_value_error, 'X must be in the interval `[0, 1]`, usually ' // &
      'representing uniform distributions obtained from marginals CDF transformation', stat)
   return
end if
c = .true.
if (present(clip)) c = clip
if (c) y = min(max(x, uniform_marginal_epsilon), 1.0_dp - uniform_marginal_epsilon)
end function validate_copula_x

!> P(U > u, V > v) = 1 - u - v + C(u, v), clipped to the Frechet bounds
function copula_survival_probability(self, x) result(p)
class(base_bivariate_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: p(size(x, 1))
real(kind=dp) :: c(size(x, 1)), lower(size(x, 1)), upper(size(x, 1))
c = self%cdf(x)
p = 1.0_dp - x(:, 1) - (x(:, 2) - c)
lower = max(1.0_dp - x(:, 1) - x(:, 2), 0.0_dp)
upper = 1.0_dp - max(x(:, 1), x(:, 2))
p = min(max(p, lower), upper)
end function copula_survival_probability

real(kind=dp) function copula_score(self, x)
class(base_bivariate_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
copula_score = sum(self%score_samples(x))
end function copula_score

real(kind=dp) function copula_aic(self, x)
class(base_bivariate_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
copula_aic = information_criterion(selection_criterion_aic, self%score(x), self%n_params(), &
   size(x, 1))
end function copula_aic

real(kind=dp) function copula_bic(self, x)
class(base_bivariate_copula), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
copula_bic = information_criterion(selection_criterion_bic, self%score(x), self%n_params(), &
   size(x, 1))
end function copula_bic

!> n_samples draws (u, v): u uniform and v from the inverse h-function of a uniform
function copula_sample(self, n_samples, rng) result(x)
class(base_bivariate_copula), intent(in) :: self
integer, intent(in) :: n_samples
type(random_generator), intent(inout), optional :: rng
real(kind=dp) :: x(n_samples, 2)
type(random_generator) :: g
if (present(rng)) then
   x = rng%uniform_matrix(n_samples, 2)
else
   g = check_random_state(self%random_state)
   x = g%uniform_matrix(n_samples, 2)
end if
x(:, 2) = self%inverse_partial_derivative(x, first_margin=.true.)
end function copula_sample

!> tail concentration C(q, q)/q for q <= 0.5 and P(U > q, V > q)/(1 - q) above; the tail
!> dependence coefficients at q = 0 and q = 1
function copula_tail_concentration(self, quantiles) result(c)
class(base_bivariate_copula), intent(in) :: self
real(kind=dp), intent(in) :: quantiles(:)
real(kind=dp) :: c(size(quantiles))
real(kind=dp) :: xx(1, 2), v(1)
integer :: i
real(kind=dp) :: q
if (.not. all(quantiles >= 0.0_dp .and. quantiles <= 1.0_dp)) &
   call raise_error(skf_value_error, 'quantiles must be between 0.0 and 1.0.')
do i = 1, size(quantiles)
   q = quantiles(i)
   xx(1, :) = q
   if (q == 0.0_dp) then
      c(i) = self%lower_tail_dependence()
   else if (q == 1.0_dp) then
      c(i) = self%upper_tail_dependence()
   else if (q <= 0.5_dp) then
      v = self%cdf(xx)
      c(i) = v(1)/q
   else
      v = self%survival_probability(xx)
      c(i) = v(1)/(1.0_dp - q)
   end if
end do
end function copula_tail_concentration

real(kind=dp) function multivariate_score(self, x)
class(base_multivariate_dist), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
multivariate_score = sum(self%score_samples(x))
end function multivariate_score

real(kind=dp) function multivariate_aic(self, x)
class(base_multivariate_dist), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
multivariate_aic = information_criterion(selection_criterion_aic, self%score(x), &
   self%n_params(), size(x, 1))
end function multivariate_aic

real(kind=dp) function multivariate_bic(self, x)
class(base_multivariate_dist), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
multivariate_bic = information_criterion(selection_criterion_bic, self%score(x), &
   self%n_params(), size(x, 1))
end function multivariate_bic

end module skf_distribution_base

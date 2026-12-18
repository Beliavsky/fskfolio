!> Univariate distributions fitted by maximum likelihood.
!> Translation of skfolio/distribution/univariate (_gaussian.py, _student_t.py,
!> _johnson_su.py, _normal_inverse_gaussian.py, _selection.py).
!>
!> skfolio delegates to scipy.stats (norm, t, johnsonsu, norminvgauss). Their fit is
!> reproduced: norm has the closed form; the others minimize scipy's penalized negative
!> log-likelihood with scipy.optimize.fmin (Nelder-Mead, xtol = ftol = 1e-4) from scipy's
!> starting point (_fitstart: shapes 1 (norminvgauss: a = 1, b = 0.5) and moment estimates of
!> loc and scale). Fixed loc/scale (floc/fscale) are excluded from the optimization.
module skf_univariate
use skf_kinds, only: dp, nan, pos_inf, neg_inf, is_nan, is_finite, raise_error, &
   skf_value_error, skf_optimization_error, fixed
use skf_special, only: ndtr, ndtri, stdtr, stdtrit, poch, k1e, pi, np_sum, np_mean, log1p, expm1
use skf_optimize, only: multivariate_function, scalar_function, optimize_result, nelder_mead, &
   brentq
use skf_quadpack, only: quad
use skf_random, only: random_generator, check_random_state
use skf_distribution_base, only: base_univariate_dist, univariate_holder, &
   selection_criterion_aic, selection_criterion_bic
implicit none
private
public :: gaussian_dist, student_t_dist, johnson_su_dist, normal_inverse_gaussian_dist, &
   select_univariate_dist, default_univariate_candidates

integer, parameter :: kind_norm = 1, kind_t = 2, kind_johnsonsu = 3, kind_nig = 4
real(kind=dp), parameter :: logxmax = 709.782712893384_dp   ! log(huge(1.0_dp)), scipy _LOGXMAX
real(kind=dp), parameter :: norm_pdf_logc = 0.9189385332046727_dp   ! log(sqrt(2 pi))
real(kind=dp), parameter :: norm_pdf_c = 2.5066282746310002_dp      ! sqrt(2 pi)

!> Gaussian: normal distribution (scipy.stats.norm)
type, extends(base_univariate_dist) :: gaussian_dist
contains
   procedure :: fit => gaussian_fit
   procedure :: logpdf => gaussian_logpdf
   procedure :: cdf => gaussian_cdf
   procedure :: ppf => gaussian_ppf
   procedure :: n_scipy_params => gaussian_n_scipy_params
   procedure :: fitted_repr => gaussian_repr
   procedure :: sample => gaussian_sample
end type gaussian_dist

!> StudentT: Student's t distribution (scipy.stats.t)
type, extends(base_univariate_dist) :: student_t_dist
   real(kind=dp) :: dof = 0.0_dp   !< fitted degrees of freedom (dof_)
contains
   procedure :: fit => student_t_fit
   procedure :: logpdf => student_t_logpdf
   procedure :: cdf => student_t_cdf
   procedure :: ppf => student_t_ppf
   procedure :: n_scipy_params => student_t_n_scipy_params
   procedure :: fitted_repr => student_t_repr
   procedure :: sample => student_t_sample
end type student_t_dist

!> JohnsonSU: Johnson SU distribution (scipy.stats.johnsonsu)
type, extends(base_univariate_dist) :: johnson_su_dist
   real(kind=dp) :: a = 0.0_dp   !< fitted first shape parameter (a_)
   real(kind=dp) :: b = 0.0_dp   !< fitted second shape parameter (b_)
contains
   procedure :: fit => johnson_su_fit
   procedure :: logpdf => johnson_su_logpdf
   procedure :: cdf => johnson_su_cdf
   procedure :: ppf => johnson_su_ppf
   procedure :: n_scipy_params => johnson_su_n_scipy_params
   procedure :: fitted_repr => johnson_su_repr
end type johnson_su_dist

!> NormalInverseGaussian: normal-inverse Gaussian distribution (scipy.stats.norminvgauss)
type, extends(base_univariate_dist) :: normal_inverse_gaussian_dist
   real(kind=dp) :: a = 0.0_dp   !< fitted tail heaviness a (a_)
   real(kind=dp) :: b = 0.0_dp   !< fitted asymmetry b, |b| < a (b_)
contains
   procedure :: fit => nig_fit
   procedure :: logpdf => nig_logpdf
   procedure :: cdf => nig_cdf
   procedure :: ppf => nig_ppf
   procedure :: n_scipy_params => nig_n_scipy_params
   procedure :: fitted_repr => nig_repr
   procedure :: sample => nig_sample
end type normal_inverse_gaussian_dist

!> penalized negative log-likelihood of scipy's rv_continuous fit (_penalized_nnlf)
type, extends(multivariate_function) :: nnlf_objective
   integer :: dist_kind = kind_t
   real(kind=dp), allocatable :: data(:)
   real(kind=dp), allocatable :: params(:)   !< all parameters (shapes, loc, scale)
   logical, allocatable :: free(:)           !< parameters being optimized
contains
   procedure :: eval => nnlf_eval
end type nnlf_objective

!> standardized norminvgauss pdf as a scalar function (integrand of the cdf)
type, extends(scalar_function) :: nig_pdf_function
   real(kind=dp) :: a = 1.0_dp, b = 0.0_dp
contains
   procedure :: eval => nig_pdf_eval
end type nig_pdf_function

!> standardized norminvgauss cdf minus a probability (root of the ppf)
type, extends(scalar_function) :: nig_ppf_function
   real(kind=dp) :: a = 1.0_dp, b = 0.0_dp, q = 0.5_dp
contains
   procedure :: eval => nig_ppf_eval
end type nig_ppf_function

contains

! ---------------------------------------------------------------- standardized kernels

!> scipy _argcheck of the shape parameters
logical function argcheck(dist_kind, shapes)
integer, intent(in) :: dist_kind
real(kind=dp), intent(in) :: shapes(:)
select case (dist_kind)
case (kind_t)
   argcheck = shapes(1) > 0.0_dp
case (kind_johnsonsu)
   argcheck = shapes(2) > 0.0_dp .and. .not. is_nan(shapes(1))
case (kind_nig)
   argcheck = shapes(1) > 0.0_dp .and. abs(shapes(2)) < shapes(1)
case default
   argcheck = .true.
end select
end function argcheck

!> scipy _logpdf of the standardized distribution
function std_logpdf(dist_kind, z, shapes) result(lp)
integer, intent(in) :: dist_kind
real(kind=dp), intent(in) :: z(:), shapes(:)
real(kind=dp) :: lp(size(z))
real(kind=dp) :: df, c1, c2, a, b, gam, fac1, sq, y
integer :: i
select case (dist_kind)
case (kind_norm)
   lp = -z**2/2.0_dp - norm_pdf_logc
case (kind_t)
   df = shapes(1)
   c1 = log(poch(0.5_dp*df, 0.5_dp))
   c2 = 0.5_dp*(log(df) + log(pi))
   lp = c1 - c2 - (df + 1.0_dp)/2.0_dp*log1p(z*z/df)
case (kind_johnsonsu)
   a = shapes(1)
   b = shapes(2)
   do i = 1, size(z)
      y = a + b*asinh(z(i))
      lp(i) = log(b*1.0_dp/sqrt(z(i)*z(i) + 1.0_dp)*(exp(-y**2/2.0_dp)/norm_pdf_c))
   end do
case (kind_nig)
   a = shapes(1)
   b = shapes(2)
   gam = sqrt((a + b)*(a - b))
   fac1 = a/pi
   do i = 1, size(z)
      sq = hypot(1.0_dp, z(i))
      lp(i) = log(fac1*k1e(a*sq)*exp(b*z(i) - a*sq + gam)/sq)
   end do
end select
end function std_logpdf

function nnlf_eval(self, x) result(f)
class(nnlf_objective), intent(inout) :: self
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: f
real(kind=dp), allocatable :: theta(:), z(:), lp(:)
real(kind=dp) :: loc, scale
integer :: np, n_bad
theta = self%params
theta = unpack(x, self%free, theta)
np = size(theta)
loc = theta(np - 1)
scale = theta(np)
if (.not. argcheck(self%dist_kind, theta(1:np - 2)) .or. .not. (scale > 0.0_dp)) then
   f = pos_inf()
   return
end if
z = (self%data - loc)/scale
lp = std_logpdf(self%dist_kind, z, theta(1:np - 2))
n_bad = count(.not. is_finite(lp))
if (n_bad > 0) lp = pack(lp, is_finite(lp))
f = -np_sum(lp) + real(n_bad, dp)*logxmax*100.0_dp
f = f + real(size(z), dp)*log(scale)
end function nnlf_eval

!> scipy rv_continuous.fit for kinds t, johnsonsu and norminvgauss: starting point from
!> _fitstart, Nelder-Mead on the free parameters; params = (shapes, loc, scale)
subroutine scipy_fit(dist_kind, x, fixed_loc, fixed_scale, params, stat)
integer, intent(in) :: dist_kind
real(kind=dp), intent(in) :: x(:)
real(kind=dp), intent(in), allocatable :: fixed_loc, fixed_scale
real(kind=dp), allocatable, intent(out) :: params(:)
integer, intent(out), optional :: stat
type(nnlf_objective) :: obj
type(optimize_result) :: res
real(kind=dp) :: mu, mu2, muhat, mu2hat, shat, lhat, a, b, bn2, expbn2, a_b, gam
integer :: ns
if (present(stat)) stat = 0
if (.not. all(is_finite(x))) then
   call raise_error(skf_value_error, 'The data contains non-finite values.', stat)
   return
end if
select case (dist_kind)
case (kind_t)
   ns = 1
   params = [1.0_dp, 0.0_dp, 1.0_dp]
   mu = pos_inf()
   mu2 = nan()
case (kind_johnsonsu)
   ns = 2
   a = 1.0_dp
   b = 1.0_dp
   params = [a, b, 0.0_dp, 1.0_dp]
   bn2 = b**(-2.0_dp)
   expbn2 = exp(bn2)
   a_b = a/b
   mu = -expbn2**0.5_dp*sinh(a_b)
   mu2 = 0.5_dp*expm1(bn2)*(expbn2*cosh(2.0_dp*a_b) + 1.0_dp)
case default
   ns = 2
   a = 1.0_dp
   b = 0.5_dp
   params = [a, b, 0.0_dp, 1.0_dp]
   gam = sqrt((a + b)*(a - b))
   mu = b/gam
   mu2 = a**2/gam**3
end select
! fit_loc_scale: moment estimates
muhat = np_mean(x)
mu2hat = np_mean((x - muhat)**2)
shat = sqrt(mu2hat/mu2)
lhat = muhat - shat*mu
if (.not. is_finite(lhat)) lhat = 0.0_dp
if (.not. (is_finite(shat) .and. 0.0_dp < shat)) shat = 1.0_dp
params(ns + 1) = lhat
params(ns + 2) = shat
allocate (obj%free(ns + 2))
obj%free = .true.
if (allocated(fixed_loc)) then
   params(ns + 1) = fixed_loc
   obj%free(ns + 1) = .false.
end if
if (allocated(fixed_scale)) then
   params(ns + 2) = fixed_scale
   obj%free(ns + 2) = .false.
end if
if (.not. any(obj%free)) then
   call raise_error(skf_value_error, 'All parameters fixed. There is nothing to optimize.', stat)
   return
end if
obj%dist_kind = dist_kind
obj%data = x
obj%params = params
res = nelder_mead(obj, pack(params, obj%free))
params = unpack(res%x, obj%free, params)
if (.not. (argcheck(dist_kind, params(1:ns)) .and. params(ns + 2) > 0.0_dp)) then
   call raise_error(skf_optimization_error, 'Optimization converged to parameters that ' // &
      'are outside the range allowed by the distribution.', stat)
end if
end subroutine scipy_fit

subroutine check_x(x)
real(kind=dp), intent(in) :: x(:)
if (size(x) < 1) call raise_error(skf_value_error, 'X must contain at least one observation')
end subroutine check_x

! ---------------------------------------------------------------- Gaussian

integer function gaussian_n_scipy_params(self)
class(gaussian_dist), intent(in) :: self
gaussian_n_scipy_params = 2
end function gaussian_n_scipy_params

!> fit loc (mean) and scale (root mean square deviation) unless fixed (scipy norm.fit)
subroutine gaussian_fit(self, x, stat)
class(gaussian_dist), intent(inout) :: self
real(kind=dp), intent(in) :: x(:)
integer, intent(out), optional :: stat
if (present(stat)) stat = 0
call check_x(x)
if (allocated(self%fixed_loc) .and. allocated(self%fixed_scale)) then
   call raise_error(skf_value_error, 'Either loc or scale must be None to be fitted', stat)
   return
end if
if (.not. all(is_finite(x))) then
   call raise_error(skf_value_error, 'The data contains non-finite values.', stat)
   return
end if
if (allocated(self%fixed_loc)) then
   self%loc = self%fixed_loc
else
   self%loc = np_mean(x)
end if
if (allocated(self%fixed_scale)) then
   self%scale = self%fixed_scale
else
   self%scale = sqrt(np_mean((x - self%loc)**2))
end if
self%fitted = .true.
end subroutine gaussian_fit

function gaussian_logpdf(self, x) result(y)
class(gaussian_dist), intent(in) :: self
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: y(size(x))
y = std_logpdf(kind_norm, (x - self%loc)/self%scale, [real(kind=dp) ::]) - log(self%scale)
end function gaussian_logpdf

function gaussian_cdf(self, x) result(y)
class(gaussian_dist), intent(in) :: self
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: y(size(x))
y = ndtr((x - self%loc)/self%scale)
end function gaussian_cdf

function gaussian_ppf(self, x) result(y)
class(gaussian_dist), intent(in) :: self
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: y(size(x))
y = ndtri(x)*self%scale + self%loc
end function gaussian_ppf

function gaussian_repr(self) result(s)
class(gaussian_dist), intent(in) :: self
character(len=:), allocatable :: s
s = 'Gaussian(loc=' // g2(self%loc) // ', scale=' // g2(self%scale) // ')'
end function gaussian_repr

function gaussian_sample(self, n_samples, rng) result(x)
class(gaussian_dist), intent(in) :: self
integer, intent(in) :: n_samples
type(random_generator), intent(inout), optional :: rng
real(kind=dp) :: x(n_samples)
type(random_generator) :: g
if (present(rng)) then
   x = self%loc + self%scale*rng%normal_vector(n_samples)
else
   g = check_random_state(self%random_state)
   x = self%loc + self%scale*g%normal_vector(n_samples)
end if
end function gaussian_sample

! ---------------------------------------------------------------- Student t

integer function student_t_n_scipy_params(self)
class(student_t_dist), intent(in) :: self
student_t_n_scipy_params = 3
end function student_t_n_scipy_params

!> maximum likelihood fit of (dof, loc, scale) as scipy.stats.t.fit
subroutine student_t_fit(self, x, stat)
class(student_t_dist), intent(inout) :: self
real(kind=dp), intent(in) :: x(:)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: p(:)
integer :: st
call check_x(x)
call scipy_fit(kind_t, x, self%fixed_loc, self%fixed_scale, p, st)
if (present(stat)) stat = st
if (st /= 0) then
   if (.not. present(stat)) call raise_error(st, 'StudentT fit failed')
   return
end if
self%dof = p(1)
self%loc = p(2)
self%scale = p(3)
self%fitted = .true.
end subroutine student_t_fit

function student_t_logpdf(self, x) result(y)
class(student_t_dist), intent(in) :: self
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: y(size(x))
y = std_logpdf(kind_t, (x - self%loc)/self%scale, [self%dof]) - log(self%scale)
end function student_t_logpdf

function student_t_cdf(self, x) result(y)
class(student_t_dist), intent(in) :: self
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: y(size(x))
y = stdtr(self%dof, (x - self%loc)/self%scale)
end function student_t_cdf

function student_t_ppf(self, x) result(y)
class(student_t_dist), intent(in) :: self
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: y(size(x))
y = stdtrit(self%dof, x)*self%scale + self%loc
end function student_t_ppf

function student_t_repr(self) result(s)
class(student_t_dist), intent(in) :: self
character(len=:), allocatable :: s
s = 'StudentT(loc=' // g2(self%loc) // ', scale=' // g2(self%scale) // ', df=' // &
   g2(self%dof) // ')'
end function student_t_repr

function student_t_sample(self, n_samples, rng) result(x)
class(student_t_dist), intent(in) :: self
integer, intent(in) :: n_samples
type(random_generator), intent(inout), optional :: rng
real(kind=dp) :: x(n_samples)
type(random_generator) :: g
integer :: i
if (present(rng)) then
   do i = 1, n_samples
      x(i) = self%loc + self%scale*rng%standard_t(self%dof)
   end do
else
   g = check_random_state(self%random_state)
   do i = 1, n_samples
      x(i) = self%loc + self%scale*g%standard_t(self%dof)
   end do
end if
end function student_t_sample

! ---------------------------------------------------------------- Johnson SU

integer function johnson_su_n_scipy_params(self)
class(johnson_su_dist), intent(in) :: self
johnson_su_n_scipy_params = 4
end function johnson_su_n_scipy_params

integer function nig_n_scipy_params(self)
class(normal_inverse_gaussian_dist), intent(in) :: self
nig_n_scipy_params = 4
end function nig_n_scipy_params

!> maximum likelihood fit of (a, b, loc, scale) as scipy.stats.johnsonsu.fit
subroutine johnson_su_fit(self, x, stat)
class(johnson_su_dist), intent(inout) :: self
real(kind=dp), intent(in) :: x(:)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: p(:)
integer :: st
call check_x(x)
if (allocated(self%fixed_loc) .and. allocated(self%fixed_scale)) then
   call raise_error(skf_value_error, 'Either loc or scale must be None to be fitted', stat)
   return
end if
call scipy_fit(kind_johnsonsu, x, self%fixed_loc, self%fixed_scale, p, st)
if (present(stat)) stat = st
if (st /= 0) then
   if (.not. present(stat)) call raise_error(st, 'JohnsonSU fit failed')
   return
end if
self%a = p(1)
self%b = p(2)
self%loc = p(3)
self%scale = p(4)
self%fitted = .true.
end subroutine johnson_su_fit

function johnson_su_logpdf(self, x) result(y)
class(johnson_su_dist), intent(in) :: self
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: y(size(x))
y = std_logpdf(kind_johnsonsu, (x - self%loc)/self%scale, [self%a, self%b]) - log(self%scale)
end function johnson_su_logpdf

function johnson_su_cdf(self, x) result(y)
class(johnson_su_dist), intent(in) :: self
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: y(size(x))
y = ndtr(self%a + self%b*asinh((x - self%loc)/self%scale))
end function johnson_su_cdf

function johnson_su_ppf(self, x) result(y)
class(johnson_su_dist), intent(in) :: self
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: y(size(x))
y = sinh((ndtri(x) - self%a)/self%b)*self%scale + self%loc
end function johnson_su_ppf

function johnson_su_repr(self) result(s)
class(johnson_su_dist), intent(in) :: self
character(len=:), allocatable :: s
s = 'JohnsonSU(a=' // g2(self%a) // ', b=' // g2(self%b) // ', loc=' // g2(self%loc) // &
   ', scale=' // g2(self%scale) // ')'
end function johnson_su_repr

! ---------------------------------------------------------------- Normal inverse Gaussian

!> maximum likelihood fit of (a, b, loc, scale) as scipy.stats.norminvgauss.fit
subroutine nig_fit(self, x, stat)
class(normal_inverse_gaussian_dist), intent(inout) :: self
real(kind=dp), intent(in) :: x(:)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: p(:)
integer :: st
call check_x(x)
if (allocated(self%fixed_loc) .and. allocated(self%fixed_scale)) then
   call raise_error(skf_value_error, 'Either loc or scale must be None to be fitted', stat)
   return
end if
call scipy_fit(kind_nig, x, self%fixed_loc, self%fixed_scale, p, st)
if (present(stat)) stat = st
if (st /= 0) then
   if (.not. present(stat)) call raise_error(st, 'NormalInverseGaussian fit failed')
   return
end if
self%a = p(1)
self%b = p(2)
self%loc = p(3)
self%scale = p(4)
self%fitted = .true.
end subroutine nig_fit

function nig_logpdf(self, x) result(y)
class(normal_inverse_gaussian_dist), intent(in) :: self
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: y(size(x))
y = std_logpdf(kind_nig, (x - self%loc)/self%scale, [self%a, self%b]) - log(self%scale)
end function nig_logpdf

function nig_pdf_eval(self, x) result(f)
class(nig_pdf_function), intent(inout) :: self
real(kind=dp), intent(in) :: x
real(kind=dp) :: f, gam, sq
gam = sqrt((self%a + self%b)*(self%a - self%b))
sq = hypot(1.0_dp, x)
f = self%a/pi*k1e(self%a*sq)*exp(self%b*x - self%a*sq + gam)/sq
end function nig_pdf_eval

!> standardized cdf by quadrature of the pdf (scipy's _norminvgauss_quadrature)
function nig_std_cdf(a, b, z) result(p)
real(kind=dp), intent(in) :: a, b, z
real(kind=dp) :: p, mean
type(nig_pdf_function) :: pdf
if (is_nan(z)) then
   p = nan()
   return
end if
if (z == pos_inf()) then
   p = 1.0_dp
   return
end if
if (z == neg_inf()) then
   p = 0.0_dp
   return
end if
pdf%a = a
pdf%b = b
mean = b/sqrt((a + b)*(a - b))
if (z > abs(mean)) then
   p = 1.0_dp - quad(pdf, z, pos_inf())
else
   p = quad(pdf, neg_inf(), z)
   p = min(max(p, 0.0_dp), 1.0_dp)
end if
end function nig_std_cdf

function nig_cdf(self, x) result(y)
class(normal_inverse_gaussian_dist), intent(in) :: self
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: y(size(x))
integer :: i
do i = 1, size(x)
   y(i) = nig_std_cdf(self%a, self%b, (x(i) - self%loc)/self%scale)
end do
end function nig_cdf

function nig_ppf_eval(self, x) result(f)
class(nig_ppf_function), intent(inout) :: self
real(kind=dp), intent(in) :: x
real(kind=dp) :: f
f = nig_std_cdf(self%a, self%b, x) - self%q
end function nig_ppf_eval

!> quantiles by Brent's method on the cdf (scipy's generic _ppf_single, xtol = 1e-14)
function nig_ppf(self, x) result(y)
class(normal_inverse_gaussian_dist), intent(in) :: self
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: y(size(x))
type(nig_ppf_function) :: g
real(kind=dp), parameter :: factor = 10.0_dp
real(kind=dp) :: left, right, t
integer :: i
g%a = self%a
g%b = self%b
do i = 1, size(x)
   if (is_nan(x(i)) .or. x(i) < 0.0_dp .or. x(i) > 1.0_dp) then
      y(i) = nan()
      cycle
   else if (x(i) == 0.0_dp) then
      y(i) = neg_inf()
      cycle
   else if (x(i) == 1.0_dp) then
      y(i) = pos_inf()
      cycle
   end if
   g%q = x(i)
   left = -factor
   right = pos_inf()
   do while (g%eval(left) > 0.0_dp)
      t = left
      left = left*factor
      right = t
   end do
   if (right == pos_inf()) then
      right = max(factor, left)
      do while (g%eval(right) < 0.0_dp)
         left = right
         right = right*factor
      end do
   end if
   y(i) = brentq(g, left, right, xtol=1.0e-14_dp)*self%scale + self%loc
end do
end function nig_ppf

function nig_repr(self) result(s)
class(normal_inverse_gaussian_dist), intent(in) :: self
character(len=:), allocatable :: s
s = 'NormalInverseGaussian(a=' // g2(self%a) // ', b=' // g2(self%b) // ', loc=' // &
   g2(self%loc) // ', scale=' // g2(self%scale) // ')'
end function nig_repr

!> draws b V + sqrt(V) Z with V inverse Gaussian of mean 1/sqrt(a^2 - b^2) (scipy's _rvs)
function nig_sample(self, n_samples, rng) result(x)
class(normal_inverse_gaussian_dist), intent(in) :: self
integer, intent(in) :: n_samples
type(random_generator), intent(inout), optional :: rng
real(kind=dp) :: x(n_samples)
type(random_generator) :: g
real(kind=dp) :: gam, ig
integer :: i
if (present(rng)) then
   g = rng
else
   g = check_random_state(self%random_state)
end if
gam = sqrt((self%a + self%b)*(self%a - self%b))
do i = 1, n_samples
   ig = g%wald(1.0_dp/gam, 1.0_dp)
   x(i) = self%loc + self%scale*(self%b*ig + sqrt(ig)*g%normal())
end do
if (present(rng)) rng = g
end function nig_sample

! ---------------------------------------------------------------- selection

!> [Gaussian(), StudentT(), JohnsonSU()]
function default_univariate_candidates() result(c)
type(univariate_holder), allocatable :: c(:)
allocate (c(3))
allocate (gaussian_dist :: c(1)%dist)
allocate (student_t_dist :: c(2)%dist)
allocate (johnson_su_dist :: c(3)%dist)
end function default_univariate_candidates

!> fit each candidate (a copy) to x and return the one with the lowest AIC or BIC
!> (select_univariate_dist); candidates default to Gaussian, StudentT and JohnsonSU
subroutine select_univariate_dist(x, selected, candidates, selection_criterion)
real(kind=dp), intent(in) :: x(:)
class(base_univariate_dist), allocatable, intent(out) :: selected
type(univariate_holder), intent(in), optional :: candidates(:)
integer, intent(in), optional :: selection_criterion
type(univariate_holder), allocatable :: c(:)
class(base_univariate_dist), allocatable :: dist
integer :: crit, i
real(kind=dp) :: v, best
crit = selection_criterion_aic
if (present(selection_criterion)) crit = selection_criterion
if (crit /= selection_criterion_aic .and. crit /= selection_criterion_bic) &
   call raise_error(skf_value_error, 'selection_criterion not implemented')
if (present(candidates)) then
   c = candidates
else
   c = default_univariate_candidates()
end if
best = huge(1.0_dp)
do i = 1, size(c)
   allocate (dist, source=c(i)%dist)
   dist%fitted = .false.
   call dist%fit(x)
   if (crit == selection_criterion_aic) then
      v = dist%aic(x)
   else
      v = dist%bic(x)
   end if
   if (.not. allocated(selected) .or. v < best) then
      best = v
      if (allocated(selected)) deallocate (selected)
      call move_alloc(dist, selected)
   else
      deallocate (dist)
   end if
end do
end subroutine select_univariate_dist

!> value formatted like Python's {:0.2g}
function g2(x) result(s)
real(kind=dp), intent(in) :: x
character(len=:), allocatable :: s
character(len=32) :: buf
integer :: e
if (x == 0.0_dp) then
   s = '0'
   return
end if
e = floor(log10(abs(x)))
if (abs(x) >= 10.0_dp**e*9.95_dp) e = e + 1
if (e < -4 .or. e >= 2) then
   write (buf, '(es10.1e2)') x
   s = trim(adjustl(buf))
else
   s = fixed(x, max(1 - e, 0))
   if (index(s, '.') > 0) then
      do while (s(len(s):len(s)) == '0')
         s = s(1:len(s) - 1)
      end do
      if (s(len(s):len(s)) == '.') s = s(1:len(s) - 1)
   end if
end if
end function g2

end module skf_univariate

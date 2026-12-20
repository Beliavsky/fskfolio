!> Modified Powell method with finite bounds: a translation of scipy.optimize's
!> _minimize_powell (scipy/optimize/_optimize.py, BSD-3-Clause, Copyright (c) 2001-2002
!> Enthought, Inc. 2003-2024, SciPy Developers) for the case where all bounds are finite, with
!> the bounded scalar line searches of _linesearch_powell (minimize_scalar 'bounded').
!> Used by EntropyPooling for multiple CVaR views.
module skf_powell
use skf_kinds, only: dp, is_nan
use skf_optimize, only: scalar_function, multivariate_function, optimize_result, &
   minimize_scalar_bounded
implicit none
private
public :: powell_bounded

!> f(p + alpha*xi) as a function of alpha
type, extends(scalar_function) :: line_function
   class(multivariate_function), pointer :: f => null()
   real(kind=dp), allocatable :: p(:), xi(:)
   integer :: nfev = 0
contains
   procedure :: eval => line_eval
end type line_function

contains

function line_eval(self, x) result(f)
class(line_function), intent(inout) :: self
real(kind=dp), intent(in) :: x
real(kind=dp) :: f
self%nfev = self%nfev + 1
f = self%f%eval(self%p + x*self%xi)
end function line_eval

!> (lmin, lmax) such that lower <= x0 + alpha*d <= upper for alpha in [lmin, lmax]
subroutine line_for_search(x0, d, lower, upper, lmin, lmax)
real(kind=dp), intent(in) :: x0(:), d(:), lower(:), upper(:)
real(kind=dp), intent(out) :: lmin, lmax
real(kind=dp) :: lo, hi
integer :: i
lmin = -huge(1.0_dp)
lmax = huge(1.0_dp)
do i = 1, size(x0)
   if (d(i) == 0.0_dp) cycle
   lo = (lower(i) - x0(i))/d(i)
   hi = (upper(i) - x0(i))/d(i)
   if (d(i) > 0.0_dp) then
      lmin = max(lmin, lo)
      lmax = min(lmax, hi)
   else
      lmin = max(lmin, hi)
      lmax = min(lmax, lo)
   end if
end do
if (lmax < lmin) then
   lmin = 0.0_dp
   lmax = 0.0_dp
end if
end subroutine line_for_search

subroutine linesearch(f, p, xi, tol, lower, upper, fval, nfev)
class(multivariate_function), target, intent(inout) :: f
real(kind=dp), intent(inout) :: p(:), xi(:)
real(kind=dp), intent(in) :: tol, lower(:), upper(:)
real(kind=dp), intent(inout) :: fval
integer, intent(inout) :: nfev
type(line_function) :: lf
type(optimize_result) :: res
real(kind=dp) :: lmin, lmax
if (all(xi == 0.0_dp)) return
call line_for_search(p, xi, lower, upper, lmin, lmax)
lf%f => f
lf%p = p
lf%xi = xi
res = minimize_scalar_bounded(lf, lmin, lmax, xatol=tol/100.0_dp)
nfev = nfev + lf%nfev
xi = res%x(1)*xi
p = p + xi
fval = res%fun
end subroutine linesearch

!> minimize f on the box [lower, upper] from x0 (scipy defaults xtol = ftol = 1e-4, maxiter =
!> maxfev = 1000 n); status 0 success, 1 max evaluations, 2 max iterations, 3 NaN,
!> 4 out of bounds
function powell_bounded(f, x0, lower, upper, xtol, ftol, maxiter, maxfev) result(res)
class(multivariate_function), target, intent(inout) :: f
real(kind=dp), intent(in) :: x0(:), lower(:), upper(:)
real(kind=dp), intent(in), optional :: xtol, ftol
integer, intent(in), optional :: maxiter, maxfev
type(optimize_result) :: res
real(kind=dp), allocatable :: x(:), x1(:), x2(:), direc(:, :), direc1(:)
real(kind=dp) :: xt, ft, fval, fx, fx2, delta, bnd, t, temp, lmin, lmax
integer :: n, mi, mf, nfev, iter, i, bigind
n = size(x0)
xt = 1.0e-4_dp
if (present(xtol)) xt = xtol
ft = 1.0e-4_dp
if (present(ftol)) ft = ftol
if (.not. present(maxiter) .and. .not. present(maxfev)) then
   mi = 1000*n
   mf = 1000*n
else if (.not. present(maxiter)) then
   mf = maxfev
   mi = huge(1)
else if (.not. present(maxfev)) then
   mi = maxiter
   mf = huge(1)
else
   mi = maxiter
   mf = maxfev
end if
allocate (direc(n, n))
direc = 0.0_dp
do i = 1, n
   direc(i, i) = 1.0_dp
end do
x = x0
fval = f%eval(x)
nfev = 1
x1 = x
iter = 0
do
   fx = fval
   bigind = 1
   delta = 0.0_dp
   do i = 1, n
      direc1 = direc(i, :)
      fx2 = fval
      call linesearch(f, x, direc1, xt*100.0_dp, lower, upper, fval, nfev)
      if (fx2 - fval > delta) then
         delta = fx2 - fval
         bigind = i
      end if
   end do
   iter = iter + 1
   bnd = ft*(abs(fx) + abs(fval)) + 1.0e-20_dp
   if (2.0_dp*(fx - fval) <= bnd) exit
   if (nfev >= mf) exit
   if (iter >= mi) exit
   if (is_nan(fx) .and. is_nan(fval)) exit
   direc1 = x - x1
   x1 = x
   call line_for_search(x, direc1, lower, upper, lmin, lmax)
   x2 = x + min(lmax, 1.0_dp)*direc1
   fx2 = f%eval(x2)
   nfev = nfev + 1
   if (fx > fx2) then
      t = 2.0_dp*(fx + fx2 - 2.0_dp*fval)
      temp = fx - fval - delta
      t = t*temp*temp
      temp = fx - fx2
      t = t - delta*temp*temp
      if (t < 0.0_dp) then
         call linesearch(f, x, direc1, xt*100.0_dp, lower, upper, fval, nfev)
         if (any(direc1 /= 0.0_dp)) then
            direc(bigind, :) = direc(n, :)
            direc(n, :) = direc1
         end if
      end if
   end if
end do
res%status = 0
if (any(lower > x) .or. any(x > upper)) then
   res%status = 4
else if (nfev >= mf) then
   res%status = 1
else if (iter >= mi) then
   res%status = 2
else if (is_nan(fval) .or. any(is_nan(x))) then
   res%status = 3
end if
res%success = res%status == 0
res%x = x
res%fun = fval
res%nfev = nfev
res%nit = iter
end function powell_bounded

end module skf_powell

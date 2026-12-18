!> Scalar root finding and derivative-free minimization following scipy.optimize:
!> fmin (Nelder-Mead, scipy.optimize._optimize._minimize_neldermead), the bounded scalar
!> minimizer (minimize_scalar(method='bounded'), _minimize_scalar_bounded) and brentq
!> (scipy/optimize/Zeros/brentq.c). The algorithms, defaults and stopping rules are those of
!> SciPy (BSD-3-Clause, Copyright (c) 2001-2002 Enthought, Inc. 2003-2024, SciPy Developers);
!> SciFort's scipy.optimize translation (c:/fortran/public_domain/github/scifort) was used as
!> a reference.
!>
!> Objectives are objects extending scalar_function (f(x) for real x) or
!> multivariate_function (f(x) for a vector x), so they can carry their data.
module skf_optimize
use skf_kinds, only: dp, is_nan
implicit none
private
public :: scalar_function, multivariate_function, optimize_result, nelder_mead, &
   minimize_scalar_bounded, brentq, minimize_box

!> a real function of one real variable
type, abstract :: scalar_function
contains
   procedure(scalar_eval), deferred :: eval
end type scalar_function

!> a real function of a real vector
type, abstract :: multivariate_function
contains
   procedure(multivariate_eval), deferred :: eval
end type multivariate_function

abstract interface
   function scalar_eval(self, x) result(f)
      import :: scalar_function, dp
      class(scalar_function), intent(inout) :: self
      real(kind=dp), intent(in) :: x
      real(kind=dp) :: f
   end function scalar_eval
   function multivariate_eval(self, x) result(f)
      import :: multivariate_function, dp
      class(multivariate_function), intent(inout) :: self
      real(kind=dp), intent(in) :: x(:)
      real(kind=dp) :: f
   end function multivariate_eval
end interface

!> result of a minimization (scipy.optimize.OptimizeResult)
type :: optimize_result
   real(kind=dp), allocatable :: x(:)   !< solution
   real(kind=dp) :: fun = 0.0_dp        !< objective at the solution
   integer :: nfev = 0                  !< number of function evaluations
   integer :: nit = 0                   !< number of iterations
   integer :: status = 0                !< 0 success, 1 max evaluations, 2 max iterations, 3 NaN
   logical :: success = .false.
end type optimize_result

contains

!> scipy.optimize.fmin / minimize(method='Nelder-Mead') with the default (non-adaptive)
!> coefficients; maxiter and maxfun default to 200*n as in fmin. Optional lower/upper bounds
!> clip the simplex points as SciPy does.
function nelder_mead(f, x0, xatol, fatol, maxiter, maxfun, lower, upper) result(res)
class(multivariate_function), intent(inout) :: f
real(kind=dp), intent(in) :: x0(:)
real(kind=dp), intent(in), optional :: xatol, fatol
integer, intent(in), optional :: maxiter, maxfun
real(kind=dp), intent(in), optional :: lower(:), upper(:)
type(optimize_result) :: res
real(kind=dp), parameter :: rho = 1.0_dp, chi = 2.0_dp, psi = 0.5_dp, sigma = 0.5_dp
real(kind=dp), parameter :: nonzdelt = 0.05_dp, zdelt = 0.00025_dp
real(kind=dp), allocatable :: sim(:, :), fsim(:), xbar(:), xr(:), xe(:), xc(:), y(:)
real(kind=dp) :: xtol, ftol, fxr, fxe, fxc
integer :: n, k, j, mxit, mxfun, iterations, nfev
logical :: bounded, doshrink, stop_now
n = size(x0)
xtol = 1.0e-4_dp
ftol = 1.0e-4_dp
if (present(xatol)) xtol = xatol
if (present(fatol)) ftol = fatol
mxit = 200*n
mxfun = 200*n
if (present(maxiter)) mxit = maxiter
if (present(maxfun)) mxfun = maxfun
bounded = present(lower) .and. present(upper)
allocate (sim(n + 1, n), fsim(n + 1), xbar(n), xr(n), xe(n), xc(n), y(n))
y = x0
if (bounded) y = min(max(y, lower), upper)
sim(1, :) = y
do k = 1, n
   y = sim(1, :)
   if (y(k) /= 0.0_dp) then
      y(k) = (1.0_dp + nonzdelt)*y(k)
   else
      y(k) = zdelt
   end if
   sim(k + 1, :) = y
end do
if (bounded) then
   do k = 1, n + 1
      where (sim(k, :) > upper) sim(k, :) = 2.0_dp*upper - sim(k, :)
      sim(k, :) = min(max(sim(k, :), lower), upper)
   end do
end if
nfev = 0
fsim = huge(1.0_dp)
do k = 1, n + 1
   if (.not. try_eval(sim(k, :), fsim(k))) exit
end do
call sort_simplex()
iterations = 1
do while (nfev < mxfun .and. iterations < mxit)
   if (maxval(abs(sim(2:, :) - spread(sim(1, :), 1, n))) <= xtol .and. &
      maxval(abs(fsim(1) - fsim(2:))) <= ftol) exit
   stop_now = .false.
   xbar = sum(sim(1:n, :), dim=1)/real(n, dp)
   xr = (1.0_dp + rho)*xbar - rho*sim(n + 1, :)
   if (bounded) xr = min(max(xr, lower), upper)
   if (.not. try_eval(xr, fxr)) then
      stop_now = .true.
   else
      doshrink = .false.
      if (fxr < fsim(1)) then
         xe = (1.0_dp + rho*chi)*xbar - rho*chi*sim(n + 1, :)
         if (bounded) xe = min(max(xe, lower), upper)
         if (.not. try_eval(xe, fxe)) then
            stop_now = .true.
         else if (fxe < fxr) then
            sim(n + 1, :) = xe
            fsim(n + 1) = fxe
         else
            sim(n + 1, :) = xr
            fsim(n + 1) = fxr
         end if
      else
         if (fxr < fsim(n)) then
            sim(n + 1, :) = xr
            fsim(n + 1) = fxr
         else
            if (fxr < fsim(n + 1)) then
               xc = (1.0_dp + psi*rho)*xbar - psi*rho*sim(n + 1, :)
               if (bounded) xc = min(max(xc, lower), upper)
               if (.not. try_eval(xc, fxc)) then
                  stop_now = .true.
               else if (fxc <= fxr) then
                  sim(n + 1, :) = xc
                  fsim(n + 1) = fxc
               else
                  doshrink = .true.
               end if
            else
               xc = (1.0_dp - psi)*xbar + psi*sim(n + 1, :)
               if (bounded) xc = min(max(xc, lower), upper)
               if (.not. try_eval(xc, fxc)) then
                  stop_now = .true.
               else if (fxc < fsim(n + 1)) then
                  sim(n + 1, :) = xc
                  fsim(n + 1) = fxc
               else
                  doshrink = .true.
               end if
            end if
            if (doshrink .and. .not. stop_now) then
               do j = 2, n + 1
                  sim(j, :) = sim(1, :) + sigma*(sim(j, :) - sim(1, :))
                  if (bounded) sim(j, :) = min(max(sim(j, :), lower), upper)
                  if (.not. try_eval(sim(j, :), fsim(j))) then
                     stop_now = .true.
                     exit
                  end if
               end do
            end if
         end if
      end if
   end if
   if (.not. stop_now) iterations = iterations + 1
   call sort_simplex()
end do
res%x = sim(1, :)
res%fun = minval(fsim)
res%nfev = nfev
res%nit = iterations
if (nfev >= mxfun) then
   res%status = 1
else if (iterations >= mxit) then
   res%status = 2
else
   res%status = 0
end if
res%success = res%status == 0
contains
   !> evaluate f unless the evaluation budget is exhausted (SciPy's _MaxFuncCallError)
   logical function try_eval(x, fx)
   real(kind=dp), intent(in) :: x(:)
   real(kind=dp), intent(inout) :: fx
   if (nfev >= mxfun) then
      try_eval = .false.
      return
   end if
   nfev = nfev + 1
   fx = f%eval(x)
   try_eval = .true.
   end function try_eval
   !> stable ascending sort of the simplex by function value (NaN last)
   subroutine sort_simplex()
   integer :: i, m
   real(kind=dp) :: fv
   real(kind=dp) :: row(n)
   do i = 2, n + 1
      fv = fsim(i)
      row = sim(i, :)
      m = i - 1
      do while (m >= 1)
         if (.not. less(fv, fsim(m))) exit
         fsim(m + 1) = fsim(m)
         sim(m + 1, :) = sim(m, :)
         m = m - 1
      end do
      fsim(m + 1) = fv
      sim(m + 1, :) = row
   end do
   end subroutine sort_simplex
   logical function less(a, b)
   real(kind=dp), intent(in) :: a, b
   if (is_nan(a)) then
      less = .false.
   else if (is_nan(b)) then
      less = .true.
   else
      less = a < b
   end if
   end function less
end function nelder_mead

!> scipy.optimize.minimize_scalar(method='bounded'): Brent's bounded minimization of f on
!> [x1, x2] with absolute tolerance xatol (default 1e-5) and at most maxiter evaluations
function minimize_scalar_bounded(f, x1, x2, xatol, maxiter) result(res)
class(scalar_function), intent(inout) :: f
real(kind=dp), intent(in) :: x1, x2
real(kind=dp), intent(in), optional :: xatol
integer, intent(in), optional :: maxiter
type(optimize_result) :: res
real(kind=dp) :: tol, sqrt_eps, golden_mean, a, b, fulc, nfc, xf, rat, e, x, fx, fu, ffulc, &
   fnfc, xm, tol1, tol2, r, q, p, si
integer :: maxfun, num, flag
logical :: golden
tol = 1.0e-5_dp
if (present(xatol)) tol = xatol
maxfun = 500
if (present(maxiter)) maxfun = maxiter
flag = 0
sqrt_eps = sqrt(2.2e-16_dp)
golden_mean = 0.5_dp*(3.0_dp - sqrt(5.0_dp))
a = x1
b = x2
fulc = a + golden_mean*(b - a)
nfc = fulc
xf = fulc
rat = 0.0_dp
e = 0.0_dp
x = xf
fx = f%eval(x)
num = 1
fu = huge(1.0_dp)
ffulc = fx
fnfc = fx
xm = 0.5_dp*(a + b)
tol1 = sqrt_eps*abs(xf) + tol/3.0_dp
tol2 = 2.0_dp*tol1
do while (abs(xf - xm) > (tol2 - 0.5_dp*(b - a)))
   golden = .true.
   if (abs(e) > tol1) then
      golden = .false.
      r = (xf - nfc)*(fx - ffulc)
      q = (xf - fulc)*(fx - fnfc)
      p = (xf - fulc)*q - (xf - nfc)*r
      q = 2.0_dp*(q - r)
      if (q > 0.0_dp) p = -p
      q = abs(q)
      r = e
      e = rat
      if ((abs(p) < abs(0.5_dp*q*r)) .and. (p > q*(a - xf)) .and. (p < q*(b - xf))) then
         rat = (p + 0.0_dp)/q
         x = xf + rat
         if (((x - a) < tol2) .or. ((b - x) < tol2)) then
            si = sign_np(xm - xf)
            if (xm - xf == 0.0_dp) si = si + 1.0_dp
            rat = tol1*si
         end if
      else
         golden = .true.
      end if
   end if
   if (golden) then
      if (xf >= xm) then
         e = a - xf
      else
         e = b - xf
      end if
      rat = golden_mean*e
   end if
   si = sign_np(rat)
   if (rat == 0.0_dp) si = si + 1.0_dp
   x = xf + si*max(abs(rat), tol1)
   fu = f%eval(x)
   num = num + 1
   if (fu <= fx) then
      if (x >= xf) then
         a = xf
      else
         b = xf
      end if
      fulc = nfc
      ffulc = fnfc
      nfc = xf
      fnfc = fx
      xf = x
      fx = fu
   else
      if (x < xf) then
         a = x
      else
         b = x
      end if
      if ((fu <= fnfc) .or. (nfc == xf)) then
         fulc = nfc
         ffulc = fnfc
         nfc = x
         fnfc = fu
      else if ((fu <= ffulc) .or. (fulc == xf) .or. (fulc == nfc)) then
         fulc = x
         ffulc = fu
      end if
   end if
   xm = 0.5_dp*(a + b)
   tol1 = sqrt_eps*abs(xf) + tol/3.0_dp
   tol2 = 2.0_dp*tol1
   if (num >= maxfun) then
      flag = 1
      exit
   end if
end do
if (is_nan(xf) .or. is_nan(fx) .or. is_nan(fu)) flag = 2
res%x = [xf]
res%fun = fx
res%status = flag
res%success = flag == 0
res%nfev = num
res%nit = num
contains
   pure real(kind=dp) function sign_np(v)
   real(kind=dp), intent(in) :: v
   if (v > 0.0_dp) then
      sign_np = 1.0_dp
   else if (v < 0.0_dp) then
      sign_np = -1.0_dp
   else
      sign_np = 0.0_dp
   end if
   end function sign_np
end function minimize_scalar_bounded

!> scipy.optimize.brentq: root of f in [xa, xb] (f(xa) and f(xb) of opposite signs);
!> ierr = 0 on success, 1 without sign change, 2 when maxiter is reached
function brentq(f, xa, xb, xtol, rtol, maxiter, ierr) result(xcur)
class(scalar_function), intent(inout) :: f
real(kind=dp), intent(in) :: xa, xb
real(kind=dp), intent(in), optional :: xtol, rtol
integer, intent(in), optional :: maxiter
integer, intent(out), optional :: ierr
real(kind=dp) :: xcur
real(kind=dp) :: xt, rt, xpre, xblk, fpre, fcur, fblk, spre, scur, sbis, delta, stry, dpre, dblk
integer :: i, iter
xt = 2.0e-12_dp
rt = 4.0_dp*epsilon(1.0_dp)
iter = 100
if (present(xtol)) xt = xtol
if (present(rtol)) rt = rtol
if (present(maxiter)) iter = maxiter
if (present(ierr)) ierr = 0
xpre = xa
xcur = xb
xblk = 0.0_dp
fblk = 0.0_dp
spre = 0.0_dp
scur = 0.0_dp
fpre = f%eval(xpre)
fcur = f%eval(xcur)
if (fpre == 0.0_dp) then
   xcur = xpre
   return
end if
if (fcur == 0.0_dp) return
if ((fpre < 0.0_dp) .eqv. (fcur < 0.0_dp)) then
   if (present(ierr)) ierr = 1
   return
end if
do i = 1, iter
   if (fpre /= 0.0_dp .and. fcur /= 0.0_dp .and. ((fpre < 0.0_dp) .neqv. (fcur < 0.0_dp))) then
      xblk = xpre
      fblk = fpre
      spre = xcur - xpre
      scur = spre
   end if
   if (abs(fblk) < abs(fcur)) then
      xpre = xcur
      xcur = xblk
      xblk = xpre
      fpre = fcur
      fcur = fblk
      fblk = fpre
   end if
   delta = (xt + rt*abs(xcur))/2.0_dp
   sbis = (xblk - xcur)/2.0_dp
   if (fcur == 0.0_dp .or. abs(sbis) < delta) return
   if (abs(spre) > delta .and. abs(fcur) < abs(fpre)) then
      if (xpre == xblk) then
         stry = -fcur*(xcur - xpre)/(fcur - fpre)
      else
         dpre = (fpre - fcur)/(xpre - xcur)
         dblk = (fblk - fcur)/(xblk - xcur)
         stry = -fcur*(fblk*dblk - fpre*dpre)/(dblk*dpre*(fblk - fpre))
      end if
      if (2.0_dp*abs(stry) < min(abs(spre), 3.0_dp*abs(sbis) - delta)) then
         spre = scur
         scur = stry
      else
         spre = sbis
         scur = sbis
      end if
   else
      spre = sbis
      scur = sbis
   end if
   xpre = xcur
   fpre = fcur
   if (abs(scur) > delta) then
      xcur = xcur + scur
   else if (sbis > 0.0_dp) then
      xcur = xcur + delta
   else
      xcur = xcur - delta
   end if
   fcur = f%eval(xcur)
end do
if (present(ierr)) ierr = 2
end function brentq

!> minimization of f over the box [lower, upper] from x0: bounded Nelder-Mead restarted from
!> its solution until the objective stops improving. Used where skfolio calls L-BFGS-B with
!> finite-difference gradients on smooth low-dimensional problems; the optimum, not the
!> path, is reproduced.
function minimize_box(f, x0, lower, upper, tol) result(res)
class(multivariate_function), intent(inout) :: f
real(kind=dp), intent(in) :: x0(:), lower(:), upper(:)
real(kind=dp), intent(in), optional :: tol
type(optimize_result) :: res
type(optimize_result) :: r
real(kind=dp) :: t, fprev
integer :: k, nfev
t = 1.0e-10_dp
if (present(tol)) t = tol
res = nelder_mead(f, x0, xatol=t, fatol=t, maxiter=2000*size(x0), maxfun=4000*size(x0), &
   lower=lower, upper=upper)
nfev = res%nfev
do k = 1, 10
   fprev = res%fun
   r = nelder_mead(f, res%x, xatol=t, fatol=t, maxiter=2000*size(x0), &
      maxfun=4000*size(x0), lower=lower, upper=upper)
   nfev = nfev + r%nfev
   if (r%fun < res%fun) res = r
   if (.not. (r%fun < fprev - t)) exit
end do
res%nfev = nfev
res%success = .not. is_nan(res%fun)
if (res%success) res%status = 0
end function minimize_box

end module skf_optimize

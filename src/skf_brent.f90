!> Brent's root finder, a translation of scipy.optimize.brentq (scipy/optimize/Zeros/brentq.c),
!> and the standard normal distribution functions used by the measures.
module skf_brent
use skf_kinds, only: dp
implicit none
private
public :: brentq, univariate_fn, norm_cdf, norm_ppf, norm_isf, norm_pdf

abstract interface
   real(kind=dp) function univariate_fn(x)
      import :: dp
      real(kind=dp), intent(in) :: x
   end function univariate_fn
end interface

real(kind=dp), parameter :: sqrt2 = 1.4142135623730950488_dp

contains

!> root of f in [xa, xb] (f(xa) and f(xb) of opposite signs), scipy's brentq with its
!> defaults xtol = 2e-12, rtol = 4*eps, maxiter = 100
real(kind=dp) function brentq(f, xa, xb, xtol, rtol, maxiter, converged) result(xcur)
procedure(univariate_fn) :: f
real(kind=dp), intent(in) :: xa, xb
real(kind=dp), intent(in), optional :: xtol, rtol
integer, intent(in), optional :: maxiter
logical, intent(out), optional :: converged
real(kind=dp) :: xpre, xblk, fpre, fcur, fblk, spre, scur, sbis, delta, stry, dpre, dblk, &
   xt, rt
integer :: i, it
xt = 2.0e-12_dp
rt = 4.0_dp*epsilon(1.0_dp)
it = 100
if (present(xtol)) xt = xtol
if (present(rtol)) rt = rtol
if (present(maxiter)) it = maxiter
if (present(converged)) converged = .true.
xpre = xa
xcur = xb
xblk = 0.0_dp
fblk = 0.0_dp
spre = 0.0_dp
scur = 0.0_dp
fpre = f(xpre)
fcur = f(xcur)
if (fpre == 0.0_dp) then
   xcur = xpre
   return
end if
if (fcur == 0.0_dp) return
do i = 1, it
   if (fpre /= 0.0_dp .and. fcur /= 0.0_dp .and. (sign(1.0_dp, fpre) /= sign(1.0_dp, fcur))) then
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
   else
      xcur = xcur + merge(delta, -delta, sbis > 0.0_dp)
   end if
   fcur = f(xcur)
end do
if (present(converged)) converged = .false.
end function brentq

!> standard normal density
elemental real(kind=dp) function norm_pdf(x)
real(kind=dp), intent(in) :: x
norm_pdf = exp(-0.5_dp*x*x)/sqrt(8.0_dp*atan(1.0_dp))
end function norm_pdf

!> standard normal cumulative distribution function
elemental real(kind=dp) function norm_cdf(x)
real(kind=dp), intent(in) :: x
norm_cdf = 0.5_dp*erfc(-x/sqrt2)
end function norm_cdf

!> inverse of the standard normal cdf (Wichura's algorithm AS 241, then one Newton step)
elemental real(kind=dp) function norm_ppf(p) result(x)
use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, &
   ieee_negative_inf
real(kind=dp), intent(in) :: p
real(kind=dp) :: q, r
if (p /= p .or. p < 0.0_dp .or. p > 1.0_dp) then
   x = ieee_value(1.0_dp, ieee_quiet_nan)
   return
end if
if (p == 0.0_dp) then
   x = ieee_value(1.0_dp, ieee_negative_inf)
   return
end if
if (p == 1.0_dp) then
   x = ieee_value(1.0_dp, ieee_positive_inf)
   return
end if
q = p - 0.5_dp
if (abs(q) <= 0.425_dp) then
   r = 0.180625_dp - q*q
   x = q*(((((((r*2509.0809287301226727_dp + 33430.575583588128105_dp)*r + &
      67265.770927008700853_dp)*r + 45921.953931549871457_dp)*r + &
      13731.693765509461125_dp)*r + 1971.5909503065514427_dp)*r + &
      133.14166789178437745_dp)*r + 3.387132872796366608_dp)/ &
      (((((((r*5226.495278852545925_dp + 28729.085735721942674_dp)*r + &
      39307.89580009271061_dp)*r + 21213.794301586595867_dp)*r + &
      5394.1960214247511077_dp)*r + 687.1870074920579083_dp)*r + &
      42.313330701600911252_dp)*r + 1.0_dp)
else
   if (q < 0.0_dp) then
      r = p
   else
      r = 1.0_dp - p
   end if
   r = sqrt(-log(r))
   if (r <= 5.0_dp) then
      r = r - 1.6_dp
      x = (((((((r*7.7454501427834140764e-4_dp + 0.0227238449892691845833_dp)*r + &
         0.24178072517745061177_dp)*r + 1.27045825245236838258_dp)*r + &
         3.64784832476320460504_dp)*r + 5.7694972214606914055_dp)*r + &
         4.6303378461565452959_dp)*r + 1.42343711074968357734_dp)/ &
         (((((((r*1.05075007164441684324e-9_dp + 5.475938084995344946e-4_dp)*r + &
         0.0151986665636164571966_dp)*r + 0.14810397642748007459_dp)*r + &
         0.68976733498510000455_dp)*r + 1.6763848301838038494_dp)*r + &
         2.05319162663775882187_dp)*r + 1.0_dp)
   else
      r = r - 5.0_dp
      x = (((((((r*2.01033439929228813265e-7_dp + 2.71155556874348757815e-5_dp)*r + &
         0.0012426609473880784386_dp)*r + 0.026532189526576123093_dp)*r + &
         0.29656057182850489123_dp)*r + 1.7848265399172913358_dp)*r + &
         5.4637849111641143699_dp)*r + 6.6579046435011037772_dp)/ &
         (((((((r*2.04426310338993978564e-15_dp + 1.4215117583164458887e-7_dp)*r + &
         1.8463183175100546818e-5_dp)*r + 7.868691311456132591e-4_dp)*r + &
         0.0148753612908506148525_dp)*r + 0.13692988092273580531_dp)*r + &
         0.59983220655588793769_dp)*r + 1.0_dp)
   end if
   if (q < 0.0_dp) x = -x
end if
end function norm_ppf

!> inverse survival function of the standard normal: isf(p) = -ppf(p)
elemental real(kind=dp) function norm_isf(p)
real(kind=dp), intent(in) :: p
norm_isf = -norm_ppf(p)
end function norm_isf

end module skf_brent

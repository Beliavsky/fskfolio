!> Special functions and small statistics kernels used by the distribution modules (the parts
!> of scipy.special and scipy.stats that skfolio/distribution calls).
!>
!> Origins:
!> - the incomplete beta function and its inverse, the normal quantile, digamma and the
!>   log-gamma helpers are SciFort modules (c:/fortran/public_domain/github/scifort), copied as
!>   skf_special_* modules;
!> - stdtr/stdtrit are adapted from SciFort's special/distribution_helpers.f90;
!> - the exact Kendall tau p-value recurrence is adapted from SciFort's association_extended.f90
!>   (itself adapted from SciPy's mstats_basic._kendall_p_exact, BSD-3-Clause);
!> - ndtr and poch follow Cephes/SciPy (ndtr.c, poch.c); bvn_cdf is Alan Genz's BVND
!>   algorithm (Drezner and Wesolowsky 1989, as used by scipy.stats._qmvnt._bvnu);
!> - k1e uses the power series of K1 for x <= 2 and Steed's continued fraction (Temme 1975,
!>   Numerical Recipes' bessik) above.
module skf_special
use, intrinsic :: iso_fortran_env, only: int64
use, intrinsic :: iso_c_binding, only: c_double
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
use skf_kinds, only: dp, nan, pos_inf, neg_inf
use skf_special_incomplete_beta, only: betainc, beta_inverse_xy
use skf_special_normal, only: normal_ppf
use skf_special_digamma, only: digamma_positive
implicit none
private
public :: ndtr, ndtri, stdtr, stdtrit, gammaln, digamma, poch, k1e, bvn_cdf, &
   kendall_tau, kendall_tau_pvalue, betainc, pi, euler_gamma, np_sum, np_mean, log1p, expm1

interface
   pure function c_log1p(x) bind(c, name='log1p')
      import :: c_double
      real(c_double), value :: x
      real(c_double) :: c_log1p
   end function c_log1p
   pure function c_expm1(x) bind(c, name='expm1')
      import :: c_double
      real(c_double), value :: x
      real(c_double) :: c_expm1
   end function c_expm1
end interface

real(kind=dp), parameter :: pi = 3.141592653589793238462643383279502884197_dp
real(kind=dp), parameter :: euler_gamma = 0.5772156649015329_dp
real(kind=dp), parameter :: sqrt1_2 = 0.7071067811865475244008443621048490392848_dp

contains

!> standard normal cdf (scipy.special.ndtr, Cephes algorithm)
elemental function ndtr(a) result(y)
real(kind=dp), intent(in) :: a
real(kind=dp) :: y, x, z
if (ieee_is_nan(a)) then
   y = a
   return
end if
x = a*sqrt1_2
z = abs(x)
if (z < sqrt1_2) then
   y = 0.5_dp + 0.5_dp*erf(x)
else
   y = 0.5_dp*erfc(z)
   if (x > 0.0_dp) y = 1.0_dp - y
end if
end function ndtr

!> log(1 + x) from the C library
elemental function log1p(x) result(y)
real(kind=dp), intent(in) :: x
real(kind=dp) :: y
y = c_log1p(x)
end function log1p

!> exp(x) - 1 from the C library
elemental function expm1(x) result(y)
real(kind=dp), intent(in) :: x
real(kind=dp) :: y
y = c_expm1(x)
end function expm1

!> standard normal quantile (scipy.special.ndtri)
elemental function ndtri(p) result(x)
real(kind=dp), intent(in) :: p
real(kind=dp) :: x
x = normal_ppf(p)
end function ndtri

!> natural log of |Gamma(x)| (scipy.special.gammaln)
elemental function gammaln(x) result(y)
real(kind=dp), intent(in) :: x
real(kind=dp) :: y
y = log_gamma(x)
end function gammaln

!> digamma function (scipy.special.digamma), reflection for negative arguments
elemental function digamma(x) result(y)
real(kind=dp), intent(in) :: x
real(kind=dp) :: y
if (x > 0.0_dp) then
   y = digamma_positive(x)
else if (x == aint(x)) then
   y = nan()
else
   y = digamma_positive(1.0_dp - x) - pi/tan(pi*x)
end if
end function digamma

!> Pochhammer symbol (a)_m = Gamma(a + m)/Gamma(a) (scipy.special.poch, Cephes poch.c)
elemental function poch(a, m_in) result(y)
real(kind=dp), intent(in) :: a, m_in
real(kind=dp) :: y, r, m
r = 1.0_dp
m = m_in
do while (m >= 1.0_dp)
   if (a + m == 1.0_dp) exit
   m = m - 1.0_dp
   r = r*(a + m)
   if (.not. ieee_is_finite(r) .or. r == 0.0_dp) exit
end do
do while (m <= -1.0_dp)
   if (a + m == 0.0_dp) exit
   r = r/(a + m)
   m = m + 1.0_dp
   if (.not. ieee_is_finite(r) .or. r == 0.0_dp) exit
end do
if (m == 0.0_dp) then
   y = r
else if (a > 1.0e4_dp .and. abs(m) <= 1.0_dp) then
   y = r*a**m*(1.0_dp + m*(m - 1.0_dp)/(2.0_dp*a) &
      + m*(m - 1.0_dp)*(m - 2.0_dp)*(3.0_dp*m - 1.0_dp)/(24.0_dp*a*a) &
      + m*m*(m - 1.0_dp)*(m - 1.0_dp)*(m - 2.0_dp)*(m - 3.0_dp)/(48.0_dp*a*a*a))
else
   y = r*exp(log_gamma(a + m) - log_gamma(a))*gamma_sign(a + m)*gamma_sign(a)
end if
end function poch

elemental function gamma_sign(x) result(s)
real(kind=dp), intent(in) :: x
real(kind=dp) :: s
s = 1.0_dp
if (x < 0.0_dp) then
   if (mod(floor(x), 2) == 0) then
      s = -1.0_dp
   end if
end if
end function gamma_sign

!> Student t cdf with df degrees of freedom (scipy.special.stdtr)
elemental function stdtr(df, t) result(value)
real(kind=dp), intent(in) :: df, t
real(kind=dp) :: value, beta_x, inverse_ratio, log_ratio, ratio, tail
if (ieee_is_nan(df) .or. df <= 0.0_dp .or. ieee_is_nan(t)) then
   value = nan()
else if (.not. ieee_is_finite(df)) then
   value = ndtr(t)
else if (.not. ieee_is_finite(t)) then
   if (t > 0.0_dp) then
      value = 1.0_dp
   else
      value = 0.0_dp
   end if
else if (t == 0.0_dp) then
   value = 0.5_dp
else
   log_ratio = log(abs(t)) - 0.5_dp*log(df)
   if (log_ratio <= 0.0_dp) then
      ratio = exp(log_ratio)
      beta_x = 1.0_dp/(1.0_dp + ratio*ratio)
   else
      inverse_ratio = exp(-log_ratio)
      beta_x = inverse_ratio*inverse_ratio/(1.0_dp + inverse_ratio*inverse_ratio)
   end if
   tail = 0.5_dp*betainc(0.5_dp*df, 0.5_dp, beta_x)
   if (t < 0.0_dp) then
      value = tail
   else
      value = 1.0_dp - tail
   end if
end if
end function stdtr

!> Student t quantile with df degrees of freedom (scipy.special.stdtrit)
elemental function stdtrit(df, p) result(t)
real(kind=dp), intent(in) :: df, p
real(kind=dp) :: t, beta_x, beta_y, log_magnitude, lower_tail, magnitude
if (ieee_is_nan(df) .or. df <= 0.0_dp .or. ieee_is_nan(p) .or. p < 0.0_dp .or. p > 1.0_dp) then
   t = nan()
else if (p <= 0.0_dp) then
   t = neg_inf()
else if (p >= 1.0_dp) then
   t = pos_inf()
else if (.not. ieee_is_finite(df)) then
   t = ndtri(p)
else if (p == 0.5_dp) then
   t = 0.0_dp
else
   lower_tail = 2.0_dp*min(p, 1.0_dp - p)
   call beta_inverse_xy(0.5_dp*df, 0.5_dp, lower_tail, 1.0_dp - lower_tail, beta_x, beta_y)
   if (beta_x <= 0.0_dp) then
      magnitude = pos_inf()
   else
      log_magnitude = 0.5_dp*(log(df) + log(beta_y) - log(beta_x))
      if (log_magnitude >= log(huge(1.0_dp))) then
         magnitude = pos_inf()
      else
         magnitude = exp(log_magnitude)
      end if
   end if
   if (p < 0.5_dp) then
      t = -magnitude
   else
      t = magnitude
   end if
end if
end function stdtrit

!> exponentially scaled modified Bessel function of the second kind of order one,
!> exp(x) K1(x) (scipy.special.k1e)
elemental function k1e(x) result(y)
real(kind=dp), intent(in) :: x
real(kind=dp) :: y
real(kind=dp) :: t, term, i1, s, psi1, psi2, a, a1, b, c, d, delh, h, q, q1, q2, qnew, dels
integer :: k, i
if (ieee_is_nan(x) .or. x < 0.0_dp) then
   y = nan()
   return
end if
if (x == 0.0_dp) then
   y = pos_inf()
   return
end if
if (x <= 2.0_dp) then
   t = 0.25_dp*x*x
   ! I1(x) and the psi series
   term = 0.5_dp*x
   i1 = term
   psi1 = -euler_gamma
   psi2 = 1.0_dp - euler_gamma
   term = 1.0_dp
   s = (psi1 + psi2)
   k = 0
   do
      k = k + 1
      term = term*t/(real(k, dp)*real(k + 1, dp))
      psi1 = psi1 + 1.0_dp/real(k, dp)
      psi2 = psi2 + 1.0_dp/real(k + 1, dp)
      s = s + (psi1 + psi2)*term
      if (abs((psi1 + psi2)*term) < 1.0e-17_dp*abs(s) .or. k > 60) exit
   end do
   term = 0.5_dp*x
   i1 = term
   k = 0
   do
      k = k + 1
      term = term*t/(real(k, dp)*real(k + 1, dp))
      i1 = i1 + term
      if (term < 1.0e-17_dp*i1 .or. k > 60) exit
   end do
   y = (1.0_dp/x + log(0.5_dp*x)*i1 - 0.25_dp*x*s)*exp(x)
else
   ! Steed's continued fraction CF2 for order 0, then K1 from K0
   b = 2.0_dp*(1.0_dp + x)
   d = 1.0_dp/b
   h = d
   delh = d
   q1 = 0.0_dp
   q2 = 1.0_dp
   a1 = 0.25_dp
   q = a1
   c = a1
   a = -a1
   s = 1.0_dp + q*delh
   do i = 2, 10000
      a = a - real(2*(i - 1), dp)
      c = -a*c/real(i, dp)
      qnew = (q1 - b*q2)/a
      q1 = q2
      q2 = qnew
      q = q + c*qnew
      b = b + 2.0_dp
      d = 1.0_dp/(b + a*d)
      delh = (b*d - 1.0_dp)*delh
      h = h + delh
      dels = q*delh
      s = s + dels
      if (abs(dels/s) < 1.0e-17_dp) exit
   end do
   h = a1*h
   y = sqrt(pi/(2.0_dp*x))/s*(x + 0.5_dp - h)/x
end if
end function k1e

!> sum of x with numpy's pairwise summation (the order of np.sum on a contiguous array)
pure recursive function np_sum(x) result(s)
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: s
real(kind=dp) :: r(8)
integer :: n, i, n2
n = size(x)
if (n < 8) then
   s = 0.0_dp
   do i = 1, n
      s = s + x(i)
   end do
else if (n <= 128) then
   r = x(1:8)
   i = 9
   do while (i <= n - mod(n, 8))
      r = r + x(i:i + 7)
      i = i + 8
   end do
   s = ((r(1) + r(2)) + (r(3) + r(4))) + ((r(5) + r(6)) + (r(7) + r(8)))
   do while (i <= n)
      s = s + x(i)
      i = i + 1
   end do
else
   n2 = n/2
   n2 = n2 - mod(n2, 8)
   s = np_sum(x(1:n2)) + np_sum(x(n2 + 1:n))
end if
end function np_sum

!> numpy.mean: pairwise sum divided by the size
pure function np_mean(x) result(m)
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: m
m = np_sum(x)/real(size(x), dp)
end function np_mean

!> P(X > dh, Y > dk) for a standard bivariate normal with correlation r (Genz's BVND)
elemental function bvnd(dh, dk, r) result(bvn)
real(kind=dp), intent(in) :: dh, dk, r
real(kind=dp) :: bvn
real(kind=dp), parameter :: twopi = 6.283185307179586_dp
real(kind=dp), parameter :: w(10, 3) = reshape([ &
   0.1713244923791705_dp, 0.3607615730481384_dp, 0.4679139345726904_dp, &
   0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
   0.4717533638651177e-01_dp, 0.1069393259953183_dp, 0.1600783285433464_dp, &
   0.2031674267230659_dp, 0.2334925365383547_dp, 0.2491470458134029_dp, &
   0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
   0.1761400713915212e-01_dp, 0.4060142980038694e-01_dp, 0.6267204833410906e-01_dp, &
   0.8327674157670475e-01_dp, 0.1019301198172404_dp, 0.1181945319615184_dp, &
   0.1316886384491766_dp, 0.1420961093183821_dp, 0.1491729864726037_dp, &
   0.1527533871307259_dp], [10, 3])
real(kind=dp), parameter :: xg(10, 3) = reshape([ &
   -0.9324695142031522_dp, -0.6612093864662647_dp, -0.2386191860831970_dp, &
   0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
   -0.9815606342467191_dp, -0.9041172563704750_dp, -0.7699026741943050_dp, &
   -0.5873179542866171_dp, -0.3678314989981802_dp, -0.1252334085114692_dp, &
   0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
   -0.9931285991850949_dp, -0.9639719272779138_dp, -0.9122344282513259_dp, &
   -0.8391169718222188_dp, -0.7463319064601508_dp, -0.6360536807265150_dp, &
   -0.5108670019508271_dp, -0.3737060887154196_dp, -0.2277858511416451_dp, &
   -0.7652652113349733e-01_dp], [10, 3])
real(kind=dp) :: h, k, hk, hs, asr, sn, as, a, bs, c, d, b, xs, rs
integer :: i, ng, lg
if (abs(r) < 0.3_dp) then
   ng = 1
   lg = 3
else if (abs(r) < 0.75_dp) then
   ng = 2
   lg = 6
else
   ng = 3
   lg = 10
end if
h = dh
k = dk
hk = h*k
bvn = 0.0_dp
if (abs(r) < 0.925_dp) then
   hs = (h*h + k*k)/2.0_dp
   asr = asin(r)
   do i = 1, lg
      sn = sin(asr*(xg(i, ng) + 1.0_dp)/2.0_dp)
      bvn = bvn + w(i, ng)*exp((sn*hk - hs)/(1.0_dp - sn*sn))
      sn = sin(asr*(-xg(i, ng) + 1.0_dp)/2.0_dp)
      bvn = bvn + w(i, ng)*exp((sn*hk - hs)/(1.0_dp - sn*sn))
   end do
   bvn = bvn*asr/(2.0_dp*twopi) + phi(-h)*phi(-k)
else
   if (r < 0.0_dp) then
      k = -k
      hk = -hk
   end if
   if (abs(r) < 1.0_dp) then
      as = (1.0_dp - r)*(1.0_dp + r)
      a = sqrt(as)
      bs = (h - k)**2
      c = (4.0_dp - hk)/8.0_dp
      d = (12.0_dp - hk)/16.0_dp
      bvn = a*exp(-(bs/as + hk)/2.0_dp) &
         *(1.0_dp - c*(bs - as)*(1.0_dp - d*bs/5.0_dp)/3.0_dp + c*d*as*as/5.0_dp)
      if (hk > -160.0_dp) then
         b = sqrt(bs)
         bvn = bvn - exp(-hk/2.0_dp)*sqrt(twopi)*phi(-b/a)*b &
            *(1.0_dp - c*bs*(1.0_dp - d*bs/5.0_dp)/3.0_dp)
      end if
      a = a/2.0_dp
      do i = 1, lg
         xs = (a*(xg(i, ng) + 1.0_dp))**2
         rs = sqrt(1.0_dp - xs)
         bvn = bvn + a*w(i, ng)*(exp(-bs/(2.0_dp*xs) - hk/(1.0_dp + rs))/rs &
            - exp(-(bs/xs + hk)/2.0_dp)*(1.0_dp + c*xs*(1.0_dp + d*xs)))
         xs = as*(-xg(i, ng) + 1.0_dp)**2/4.0_dp
         rs = sqrt(1.0_dp - xs)
         bvn = bvn + a*w(i, ng)*exp(-(bs/xs + hk)/2.0_dp) &
            *(exp(-hk*(1.0_dp - rs)/(2.0_dp*(1.0_dp + rs)))/rs &
            - (1.0_dp + c*xs*(1.0_dp + d*xs)))
      end do
      bvn = -bvn/twopi
   end if
   if (r > 0.0_dp) bvn = bvn + phi(-max(h, k))
   if (r < 0.0_dp) bvn = -bvn + max(0.0_dp, phi(-h) - phi(-k))
end if
contains
   elemental function phi(z) result(p)
   real(kind=dp), intent(in) :: z
   real(kind=dp) :: p
   p = 0.5_dp*erfc(-z*sqrt1_2)
   end function phi
end function bvnd

!> standard bivariate normal cdf P(X <= x, Y <= y) with correlation r, computed as
!> scipy.stats.multivariate_normal.cdf does in two dimensions
elemental function bvn_cdf(x, y, r) result(p)
real(kind=dp), intent(in) :: x, y, r
real(kind=dp) :: p
p = 1.0_dp - 0.5_dp*erfc(-(-x)*sqrt1_2) - 0.5_dp*erfc(-(-y)*sqrt1_2) + bvnd(x, y, r)
p = max(0.0_dp, min(p, 1.0_dp))
end function bvn_cdf

!> Kendall's tau-b of x and y (scipy.stats.kendalltau), O(n log n), with the two-sided p-value
!> (exact without ties when n <= 33, asymptotic otherwise, as scipy's method='auto')
subroutine kendall_tau(x, y, tau, pvalue)
real(kind=dp), intent(in) :: x(:), y(:)
real(kind=dp), intent(out) :: tau
real(kind=dp), intent(out), optional :: pvalue
integer :: n, i, cnt
integer, allocatable :: perm(:), rx(:), ry(:), tmp(:), work(:)
real(kind=dp), allocatable :: xs(:), ys(:)
integer(int64) :: dis, ntie, xtie, ytie, tot, x0, x1, y0, y1, con_minus_dis
real(kind=dp) :: m, var, z
n = size(x)
tau = nan()
if (present(pvalue)) pvalue = nan()
if (n < 2 .or. size(y) /= n) return
if (any(ieee_is_nan(x)) .or. any(ieee_is_nan(y))) return
! sort on y and convert y to dense ranks, then stable sort on x
perm = argsort_stable(y)
xs = x(perm)
ys = y(perm)
allocate (ry(n), rx(n))
ry(1) = 1
do i = 2, n
   ry(i) = ry(i - 1)
   if (ys(i) /= ys(i - 1)) ry(i) = ry(i) + 1
end do
perm = argsort_stable(xs)
xs = xs(perm)
ry = ry(perm)
rx(1) = 1
do i = 2, n
   rx(i) = rx(i - 1)
   if (xs(i) /= xs(i - 1)) rx(i) = rx(i) + 1
end do
! discordant pairs: inversions of ry (x sorted, y ascending within x ties)
tmp = ry
dis = 0
allocate (work(n))
call merge_count(tmp, work, 1, n, dis)
! joint ties
ntie = 0
cnt = 1
do i = 2, n + 1
   if (i <= n) then
      if (rx(i) == rx(i - 1) .and. ry(i) == ry(i - 1)) then
         cnt = cnt + 1
         cycle
      end if
   end if
   ntie = ntie + int(cnt, int64)*int(cnt - 1, int64)/2
   cnt = 1
end do
call count_rank_tie(rx, xtie, x0, x1)
call count_rank_tie(ry, ytie, y0, y1)
tot = int(n, int64)*int(n - 1, int64)/2
if (xtie == tot .or. ytie == tot) return
con_minus_dis = tot - xtie - ytie + ntie - 2*dis
tau = real(con_minus_dis, dp)/sqrt(real(tot - xtie, dp))/sqrt(real(tot - ytie, dp))
tau = max(-1.0_dp, min(1.0_dp, tau))
if (.not. present(pvalue)) return
if (xtie == 0 .and. ytie == 0 .and. (n <= 33 .or. min(dis, tot - dis) <= 1)) then
   pvalue = kendall_p_exact(n, int(tot - dis))
else
   m = real(n, dp)*(real(n, dp) - 1.0_dp)
   var = (m*real(2*n + 5, dp) - real(x1, dp) - real(y1, dp))/18.0_dp &
      + (2.0_dp*real(xtie, dp)*real(ytie, dp))/m &
      + real(x0, dp)*real(y0, dp)/(9.0_dp*m*real(n - 2, dp))
   z = real(con_minus_dis, dp)/sqrt(var)
   pvalue = min(1.0_dp, 2.0_dp*0.5_dp*erfc(abs(z)*sqrt1_2))
end if
end subroutine kendall_tau

!> p-value of the two-sided test of independence based on Kendall's tau
function kendall_tau_pvalue(x, y) result(p)
real(kind=dp), intent(in) :: x(:), y(:)
real(kind=dp) :: p, tau
call kendall_tau(x, y, tau, p)
end function kendall_tau_pvalue

subroutine count_rank_tie(r, tie, c0, c1)
integer, intent(in) :: r(:)
integer(int64), intent(out) :: tie, c0, c1
integer, allocatable :: cnt(:)
integer(int64) :: c
integer :: i
allocate (cnt(maxval(r)))
cnt = 0
do i = 1, size(r)
   cnt(r(i)) = cnt(r(i)) + 1
end do
tie = 0
c0 = 0
c1 = 0
do i = 1, size(cnt)
   if (cnt(i) > 1) then
      c = cnt(i)
      tie = tie + c*(c - 1)/2
      c0 = c0 + c*(c - 1)*(c - 2)
      c1 = c1 + c*(c - 1)*(2*c + 5)
   end if
end do
end subroutine count_rank_tie

!> stable ascending argsort (merge sort)
function argsort_stable(v) result(idx)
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
   if (hi - lo < 1) return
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
   do while (i <= mid)
      work(k) = idx(i)
      i = i + 1
      k = k + 1
   end do
   do while (j <= hi)
      work(k) = idx(j)
      j = j + 1
      k = k + 1
   end do
   idx(lo:hi) = work(lo:hi)
   end subroutine msort
end function argsort_stable

!> merge sort of a(lo:hi) counting the pairs i < j with a(i) > a(j)
recursive subroutine merge_count(a, work, lo, hi, count)
integer, intent(inout) :: a(:), work(:)
integer, intent(in) :: lo, hi
integer(int64), intent(inout) :: count
integer :: mid, i, j, k
if (hi - lo < 1) return
mid = (lo + hi)/2
call merge_count(a, work, lo, mid, count)
call merge_count(a, work, mid + 1, hi, count)
i = lo
j = mid + 1
k = lo
do while (i <= mid .and. j <= hi)
   if (a(j) < a(i)) then
      work(k) = a(j)
      count = count + (mid - i + 1)
      j = j + 1
   else
      work(k) = a(i)
      i = i + 1
   end if
   k = k + 1
end do
do while (i <= mid)
   work(k) = a(i)
   i = i + 1
   k = k + 1
end do
do while (j <= hi)
   work(k) = a(j)
   j = j + 1
   k = k + 1
end do
a(lo:hi) = work(lo:hi)
end subroutine merge_count

!> exact two-sided p-value of Kendall's tau without ties (SciPy's _kendall_p_exact)
function kendall_p_exact(n, c_input) result(probability)
integer, intent(in) :: n, c_input
real(kind=dp) :: probability
integer :: c, i, j, total
real(kind=dp) :: fact
real(kind=dp), allocatable :: new(:), temp(:), cumulative(:)
total = n*(n - 1)/2
c = min(c_input, total - c_input)
if (n <= 2) then
   probability = 1.0_dp
else if (c == 0) then
   probability = 2.0_dp/gamma(real(n + 1, dp))
else if (c == 1) then
   probability = 2.0_dp*real(n, dp)/gamma(real(n + 1, dp))
else if (2*c == total) then
   probability = 1.0_dp
else
   allocate (new(0:c), temp(0:c), cumulative(0:c))
   new = 0.0_dp
   new(0:min(1, c)) = 1.0_dp
   do j = 3, n
      temp = 0.0_dp
      temp(0) = new(0)
      do i = 1, c
         temp(i) = temp(i - 1) + new(i)
      end do
      if (j <= c) then
         cumulative = temp
         do i = j, c
            temp(i) = temp(i) - cumulative(i - j)
         end do
      end if
      new = temp
   end do
   fact = gamma(real(n + 1, dp))
   probability = 2.0_dp*sum(new)/fact
end if
probability = max(0.0_dp, min(1.0_dp, probability))
end function kendall_p_exact

end module skf_special

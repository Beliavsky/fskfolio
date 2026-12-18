!> Random number generation shared by fskfolio (the role of numpy.random.Generator and
!> sklearn.utils.check_random_state in skfolio).
!>
!> The generator is xoshiro256** (Blackman and Vigna, public domain reference algorithm),
!> seeded through splitmix64. Exact reproduction of numpy's streams is not attempted: a given
!> seed gives a reproducible stream within fskfolio only.
!>
!> Usage:
!>    type(random_generator) :: rng
!>    rng = random_generator(42)          ! or random_generator() for a nondeterministic seed
!>    x = rng%uniform()                   ! scalar in [0, 1)
!>    z = rng%normal_vector(100)          ! 100 standard normal variates
!>    w = rng%dirichlet([1.0_dp, 1.0_dp, 1.0_dp])
module skf_random
use, intrinsic :: iso_fortran_env, only: int64
use skf_kinds, only: dp, raise_error, skf_value_error, neg_inf
use skf_linalg, only: cholesky, eigh
implicit none
private
public :: random_generator, check_random_state

!> xoshiro256** generator; all variates are drawn through its type-bound procedures
type :: random_generator
   private
   integer(int64) :: s(4) = [1_int64, 2_int64, 3_int64, 4_int64]
   logical :: has_spare = .false.
   real(kind=dp) :: spare = 0.0_dp
contains
   procedure :: seed => rng_seed
   procedure :: next_int64 => rng_next_int64
   procedure :: jump => rng_jump
   procedure :: uniform => rng_uniform
   procedure :: uniform_vector => rng_uniform_vector
   procedure :: uniform_matrix => rng_uniform_matrix
   procedure :: normal => rng_normal
   procedure :: normal_vector => rng_normal_vector
   procedure :: normal_matrix => rng_normal_matrix
   procedure :: exponential => rng_exponential
   procedure :: standard_gamma => rng_standard_gamma
   procedure :: gamma => rng_gamma
   procedure :: chisquare => rng_chisquare
   procedure :: standard_t => rng_standard_t
   procedure :: beta => rng_beta
   procedure :: wald => rng_wald
   procedure :: dirichlet => rng_dirichlet
   procedure :: integers => rng_integers
   procedure :: permutation => rng_permutation
   procedure :: shuffle => rng_shuffle
   procedure :: choice => rng_choice
   procedure :: multivariate_normal => rng_multivariate_normal
end type random_generator

!> random_generator(seed): generator seeded with seed; random_generator(): seeded from the
!> system clock (nondeterministic, like random_state=None)
interface random_generator
   module procedure new_generator
end interface random_generator

integer(int64), save :: entropy_counter = 0_int64

contains

!> splitmix64 step used for seeding
function splitmix64(x) result(z)
integer(int64), intent(inout) :: x
integer(int64) :: z
x = x - 7046029254386353131_int64        ! + 0x9E3779B97F4A7C15
z = x
z = ieor(z, shiftr(z, 30))*(-4658895280553007687_int64)   ! 0xBF58476D1CE4E5B9
z = ieor(z, shiftr(z, 27))*(-7723592293110705685_int64)   ! 0x94D049BB133111EB
z = ieor(z, shiftr(z, 31))
end function splitmix64

pure function rotl(x, k) result(y)
integer(int64), intent(in) :: x
integer, intent(in) :: k
integer(int64) :: y
y = ior(shiftl(x, k), shiftr(x, 64 - k))
end function rotl

!> a generator seeded with seed, or from the clock when seed is absent or negative
function new_generator(seed) result(rng)
integer, intent(in), optional :: seed
type(random_generator) :: rng
integer :: sd
sd = -1
if (present(seed)) sd = seed
call rng%seed(sd)
end function new_generator

!> the analogue of sklearn.utils.check_random_state: a seeded generator when random_state >= 0,
!> otherwise a nondeterministic one
function check_random_state(random_state) result(rng)
integer, intent(in) :: random_state
type(random_generator) :: rng
call rng%seed(random_state)
end function check_random_state

!> (re)seed the generator; a negative seed takes entropy from the system clock
subroutine rng_seed(self, seed)
class(random_generator), intent(inout) :: self
integer, intent(in) :: seed
integer(int64) :: x, count
integer :: i
if (seed >= 0) then
   x = int(seed, int64)
else
   call system_clock(count)
   entropy_counter = entropy_counter + 1
   x = ieor(count, shiftl(entropy_counter, 40))
   call cpu_entropy(x)
end if
do i = 1, 4
   self%s(i) = splitmix64(x)
end do
if (all(self%s == 0)) self%s(1) = 1
self%has_spare = .false.
end subroutine rng_seed

subroutine cpu_entropy(x)
integer(int64), intent(inout) :: x
real(kind=dp) :: t
integer :: vals(8)
call cpu_time(t)
call date_and_time(values=vals)
x = ieor(x, int(t*1.0e9_dp, int64))
x = ieor(x, shiftl(int(vals(8) + 1000*vals(7), int64), 20))
end subroutine cpu_entropy

!> next raw 64-bit output of xoshiro256**
function rng_next_int64(self) result(r)
class(random_generator), intent(inout) :: self
integer(int64) :: r, t
r = rotl(self%s(2)*5_int64, 7)*9_int64
t = shiftl(self%s(2), 17)
self%s(3) = ieor(self%s(3), self%s(1))
self%s(4) = ieor(self%s(4), self%s(2))
self%s(2) = ieor(self%s(2), self%s(3))
self%s(1) = ieor(self%s(1), self%s(4))
self%s(3) = ieor(self%s(3), t)
self%s(4) = rotl(self%s(4), 45)
end function rng_next_int64

!> advance the state by 2**128 steps: gives non-overlapping streams for parallel use
subroutine rng_jump(self)
class(random_generator), intent(inout) :: self
integer(int64), parameter :: jmp(4) = [1733541517147835066_int64, -3051731464161248980_int64, &
   -6244198995065845334_int64, 4155657270789760540_int64]
integer(int64) :: t(4), dummy
integer :: i, b
t = 0
do i = 1, 4
   do b = 0, 63
      if (btest(jmp(i), b)) t = ieor(t, self%s)
      dummy = self%next_int64()
   end do
end do
self%s = t
end subroutine rng_jump

!> uniform variate in [low, high) (default [0, 1)) with 53 random bits
function rng_uniform(self, low, high) result(u)
class(random_generator), intent(inout) :: self
real(kind=dp), intent(in), optional :: low, high
real(kind=dp) :: u
u = real(shiftr(self%next_int64(), 11), dp)*epsilon(1.0_dp)*0.5_dp
if (present(low) .and. present(high)) then
   u = low + (high - low)*u
else if (present(high)) then
   u = high*u
else if (present(low)) then
   u = low + (1.0_dp - low)*u
end if
end function rng_uniform

function rng_uniform_vector(self, n, low, high) result(u)
class(random_generator), intent(inout) :: self
integer, intent(in) :: n
real(kind=dp), intent(in), optional :: low, high
real(kind=dp) :: u(n)
integer :: i
do i = 1, n
   u(i) = self%uniform(low, high)
end do
end function rng_uniform_vector

!> n x m uniform matrix, filled row by row (numpy order)
function rng_uniform_matrix(self, n, m, low, high) result(u)
class(random_generator), intent(inout) :: self
integer, intent(in) :: n, m
real(kind=dp), intent(in), optional :: low, high
real(kind=dp) :: u(n, m)
integer :: i, j
do i = 1, n
   do j = 1, m
      u(i, j) = self%uniform(low, high)
   end do
end do
end function rng_uniform_matrix

!> normal variate with the given mean and standard deviation (default 0 and 1),
!> Marsaglia's polar method
function rng_normal(self, mean, sd) result(z)
class(random_generator), intent(inout) :: self
real(kind=dp), intent(in), optional :: mean, sd
real(kind=dp) :: z, u, v, s
if (self%has_spare) then
   z = self%spare
   self%has_spare = .false.
else
   do
      u = 2.0_dp*self%uniform() - 1.0_dp
      v = 2.0_dp*self%uniform() - 1.0_dp
      s = u*u + v*v
      if (s > 0.0_dp .and. s < 1.0_dp) exit
   end do
   s = sqrt(-2.0_dp*log(s)/s)
   z = u*s
   self%spare = v*s
   self%has_spare = .true.
end if
if (present(sd)) z = z*sd
if (present(mean)) z = z + mean
end function rng_normal

function rng_normal_vector(self, n, mean, sd) result(z)
class(random_generator), intent(inout) :: self
integer, intent(in) :: n
real(kind=dp), intent(in), optional :: mean, sd
real(kind=dp) :: z(n)
integer :: i
do i = 1, n
   z(i) = self%normal(mean, sd)
end do
end function rng_normal_vector

function rng_normal_matrix(self, n, m, mean, sd) result(z)
class(random_generator), intent(inout) :: self
integer, intent(in) :: n, m
real(kind=dp), intent(in), optional :: mean, sd
real(kind=dp) :: z(n, m)
integer :: i, j
do i = 1, n
   do j = 1, m
      z(i, j) = self%normal(mean, sd)
   end do
end do
end function rng_normal_matrix

!> exponential variate with the given scale (default 1)
function rng_exponential(self, scale) result(x)
class(random_generator), intent(inout) :: self
real(kind=dp), intent(in), optional :: scale
real(kind=dp) :: x
x = -log(1.0_dp - self%uniform())
if (present(scale)) x = x*scale
end function rng_exponential

!> standard gamma variate (scale 1), Marsaglia and Tsang (2000); shape < 1 by boosting
recursive function rng_standard_gamma(self, shape) result(x)
class(random_generator), intent(inout) :: self
real(kind=dp), intent(in) :: shape
real(kind=dp) :: x, d, c, z, v, u
if (shape <= 0.0_dp) then
   x = 0.0_dp
   return
end if
if (shape < 1.0_dp) then
   u = self%uniform()
   x = self%standard_gamma(shape + 1.0_dp)*u**(1.0_dp/shape)
   return
end if
d = shape - 1.0_dp/3.0_dp
c = 1.0_dp/sqrt(9.0_dp*d)
do
   do
      z = self%normal()
      v = 1.0_dp + c*z
      if (v > 0.0_dp) exit
   end do
   v = v*v*v
   u = self%uniform()
   if (u < 1.0_dp - 0.0331_dp*z**4) exit
   if (log(u) < 0.5_dp*z*z + d*(1.0_dp - v + log(v))) exit
end do
x = d*v
end function rng_standard_gamma

!> gamma variate with the given shape and scale (default 1)
function rng_gamma(self, shape, scale) result(x)
class(random_generator), intent(inout) :: self
real(kind=dp), intent(in) :: shape
real(kind=dp), intent(in), optional :: scale
real(kind=dp) :: x
x = self%standard_gamma(shape)
if (present(scale)) x = x*scale
end function rng_gamma

!> chi-square variate with df degrees of freedom
function rng_chisquare(self, df) result(x)
class(random_generator), intent(inout) :: self
real(kind=dp), intent(in) :: df
real(kind=dp) :: x
x = 2.0_dp*self%standard_gamma(0.5_dp*df)
end function rng_chisquare

!> Student t variate with df degrees of freedom
function rng_standard_t(self, df) result(x)
class(random_generator), intent(inout) :: self
real(kind=dp), intent(in) :: df
real(kind=dp) :: x, z
z = self%normal()
x = z/sqrt(self%chisquare(df)/df)
end function rng_standard_t

!> beta(a, b) variate
function rng_beta(self, a, b) result(x)
class(random_generator), intent(inout) :: self
real(kind=dp), intent(in) :: a, b
real(kind=dp) :: x, ga, gb
ga = self%standard_gamma(a)
gb = self%standard_gamma(b)
x = ga/(ga + gb)
end function rng_beta

!> Wald (inverse Gaussian) variate with the given mean and scale (numpy's algorithm)
function rng_wald(self, mean, scale) result(x)
class(random_generator), intent(inout) :: self
real(kind=dp), intent(in) :: mean, scale
real(kind=dp) :: x, mu_2l, y, u
mu_2l = mean/(2.0_dp*scale)
y = self%normal()
y = mean*y*y
x = mean + mu_2l*(y - sqrt(4.0_dp*scale*y + y*y))
u = self%uniform()
if (u > mean/(mean + x)) x = mean*mean/x
end function rng_wald

!> Dirichlet(alpha) variate (a point of the simplex)
function rng_dirichlet(self, alpha) result(x)
class(random_generator), intent(inout) :: self
real(kind=dp), intent(in) :: alpha(:)
real(kind=dp) :: x(size(alpha))
integer :: i
do i = 1, size(alpha)
   x(i) = self%standard_gamma(alpha(i))
end do
x = x/sum(x)
end function rng_dirichlet

!> integer uniform in [low, high) (numpy's convention), without modulo bias
function rng_integers(self, low, high) result(k)
class(random_generator), intent(inout) :: self
integer, intent(in) :: low, high
integer :: k
integer(int64) :: range, r, limit
range = int(high, int64) - int(low, int64)
if (range <= 0) then
   k = low
   return
end if
limit = huge(1_int64) - mod(huge(1_int64), range)
do
   r = shiftr(self%next_int64(), 1)
   if (r < limit) exit
end do
k = low + int(mod(r, range))
end function rng_integers

!> random permutation of 1..n (Fisher-Yates)
function rng_permutation(self, n) result(p)
class(random_generator), intent(inout) :: self
integer, intent(in) :: n
integer :: p(n)
integer :: i
p = [(i, i=1, n)]
call self%shuffle(p)
end function rng_permutation

!> shuffle an integer array in place
subroutine rng_shuffle(self, a)
class(random_generator), intent(inout) :: self
integer, intent(inout) :: a(:)
integer :: i, j, t
do i = size(a), 2, -1
   j = self%integers(1, i + 1)
   t = a(i)
   a(i) = a(j)
   a(j) = t
end do
end subroutine rng_shuffle

!> k indices drawn from 1..n, with replacement (default) or without, optionally with
!> probabilities p (numpy.random.Generator.choice)
function rng_choice(self, n, k, replace, p) result(idx)
class(random_generator), intent(inout) :: self
integer, intent(in) :: n, k
logical, intent(in), optional :: replace
real(kind=dp), intent(in), optional :: p(:)
integer :: idx(k)
logical :: rep
real(kind=dp), allocatable :: cdf(:), w(:), keys(:)
integer, allocatable :: perm(:)
integer :: i, j
real(kind=dp) :: u
rep = .true.
if (present(replace)) rep = replace
if (.not. rep .and. k > n) call raise_error(skf_value_error, &
   'choice: cannot take a larger sample than population when replace is false')
if (present(p)) then
   if (rep) then
      allocate (cdf(n))
      cdf(1) = p(1)
      do i = 2, n
         cdf(i) = cdf(i - 1) + p(i)
      end do
      cdf = cdf/cdf(n)
      do i = 1, k
         u = self%uniform()
         j = 1
         do while (j < n .and. cdf(j) <= u)
            j = j + 1
         end do
         idx(i) = j
      end do
   else
      ! weighted sampling without replacement (Efraimidis-Spirakis keys)
      w = p
      allocate (keys(n))
      do i = 1, n
         if (w(i) > 0.0_dp) then
            keys(i) = log(1.0_dp - self%uniform())/w(i)
         else
            keys(i) = -huge(1.0_dp)
         end if
      end do
      do i = 1, k
         j = maxloc(keys, dim=1)
         idx(i) = j
         keys(j) = neg_inf()
      end do
   end if
else if (rep) then
   do i = 1, k
      idx(i) = self%integers(1, n + 1)
   end do
else
   perm = [(i, i=1, n)]
   do i = 1, k
      j = self%integers(i, n + 1)
      idx(i) = perm(j)
      perm(j) = perm(i)
      perm(i) = idx(i)
   end do
end if
end function rng_choice

!> n draws from N(mean, cov) as rows of x(n, d); a positive semidefinite cov is factorized by
!> Cholesky, or by eigen decomposition when Cholesky fails
function rng_multivariate_normal(self, mean, cov, n) result(x)
class(random_generator), intent(inout) :: self
real(kind=dp), intent(in) :: mean(:), cov(:, :)
integer, intent(in) :: n
real(kind=dp) :: x(n, size(mean))
real(kind=dp) :: l(size(mean), size(mean)), w(size(mean)), v(size(mean), size(mean))
real(kind=dp) :: z(size(mean))
logical :: ok
integer :: i, d
d = size(mean)
call cholesky(cov, l, ok)
if (.not. ok) then
   call eigh(cov, w, v)
   do i = 1, d
      l(:, i) = v(:, i)*sqrt(max(w(i), 0.0_dp))
   end do
end if
do i = 1, n
   z = self%normal_vector(d)
   x(i, :) = mean + matmul(l, z)
end do
end function rng_multivariate_normal

end module skf_random

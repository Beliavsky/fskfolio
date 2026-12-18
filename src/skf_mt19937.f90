!> Mersenne Twister MT19937 reproducing the streams that skfolio's resampling utilities draw:
!> numpy's legacy `np.random.RandomState(seed)` (randint, rand, permutation) and Python's
!> `random.Random(seed)` (getrandbits, randbelow, sample(range(n), k)).
!>
!> This small generator is private to the bootstrap and model-selection modules
!> (skf_bootstrap, skf_model_selection) so that their results match skfolio exactly for a given
!> seed. A shared generator module (skf_random) may later replace it: the callers only use
!> the procedures below, and every randomized routine also accepts the random draws through
!> arguments.
module skf_mt19937
use, intrinsic :: iso_fortran_env, only: int64
use skf_kinds, only: dp
implicit none
private
public :: mt19937, mt_seed, mt_seed_array, mt_seed_python, mt_seed_clock, mt_next_uint32, &
   mt_random_sample, mt_randint, mt_random_interval, mt_permutation, mt_getrandbits, &
   py_randbelow, py_sample_range

integer, parameter :: nn = 624, mm = 397
integer(kind=int64), parameter :: mask32 = int(z'FFFFFFFF', int64)
integer(kind=int64), parameter :: matrix_a = int(z'9908B0DF', int64)
integer(kind=int64), parameter :: upper_mask = int(z'80000000', int64)
integer(kind=int64), parameter :: lower_mask = int(z'7FFFFFFF', int64)

!> generator state (32-bit words held in 64-bit integers)
type :: mt19937
   integer(kind=int64) :: mt(0:nn - 1) = 0
   integer :: mti = nn + 1
end type mt19937

contains

!> seed as numpy's RandomState(seed) with an integer seed (init_genrand)
subroutine mt_seed(state, seed)
type(mt19937), intent(out) :: state
integer(kind=int64), intent(in) :: seed
integer :: i
state%mt(0) = iand(seed, mask32)
do i = 1, nn - 1
   state%mt(i) = iand(1812433253_int64*ieor(state%mt(i - 1), ishft(state%mt(i - 1), -30)) &
      + i, mask32)
end do
state%mti = nn
end subroutine mt_seed

!> seed from an array of 32-bit words (init_by_array of mt19937ar.c)
subroutine mt_seed_array(state, key)
type(mt19937), intent(out) :: state
integer(kind=int64), intent(in) :: key(:)
integer :: i, j, k
call mt_seed(state, 19650218_int64)
i = 1
j = 0
do k = max(nn, size(key)), 1, -1
   state%mt(i) = iand(ieor(state%mt(i), ieor(state%mt(i - 1), &
      ishft(state%mt(i - 1), -30))*1664525_int64) + key(j + 1) + j, mask32)
   i = i + 1
   j = j + 1
   if (i >= nn) then
      state%mt(0) = state%mt(nn - 1)
      i = 1
   end if
   if (j >= size(key)) j = 0
end do
do k = nn - 1, 1, -1
   state%mt(i) = iand(ieor(state%mt(i), ieor(state%mt(i - 1), &
      ishft(state%mt(i - 1), -30))*1566083941_int64) - i, mask32)
   i = i + 1
   if (i >= nn) then
      state%mt(0) = state%mt(nn - 1)
      i = 1
   end if
end do
state%mt(0) = upper_mask
state%mti = nn
end subroutine mt_seed_array

!> seed as Python's random.Random(seed) with an integer seed (abs value split in 32-bit words)
subroutine mt_seed_python(state, seed)
type(mt19937), intent(out) :: state
integer(kind=int64), intent(in) :: seed
integer(kind=int64) :: a
a = abs(seed)
if (ishft(a, -32) > 0) then
   call mt_seed_array(state, [iand(a, mask32), ishft(a, -32)])
else
   call mt_seed_array(state, [a])
end if
end subroutine mt_seed_python

!> seed from the system clock (skfolio's random_state=None)
subroutine mt_seed_clock(state)
type(mt19937), intent(out) :: state
integer(kind=int64) :: count
call system_clock(count)
call mt_seed(state, iand(count, mask32))
end subroutine mt_seed_clock

!> next 32-bit unsigned integer (genrand_int32), in [0, 2**32)
function mt_next_uint32(state) result(y)
type(mt19937), intent(inout) :: state
integer(kind=int64) :: y
integer :: kk
if (state%mti >= nn) then
   if (state%mti == nn + 1) call mt_seed(state, 5489_int64)
   do kk = 0, nn - mm - 1
      y = ior(iand(state%mt(kk), upper_mask), iand(state%mt(kk + 1), lower_mask))
      state%mt(kk) = ieor(ieor(state%mt(kk + mm), ishft(y, -1)), mag(y))
   end do
   do kk = nn - mm, nn - 2
      y = ior(iand(state%mt(kk), upper_mask), iand(state%mt(kk + 1), lower_mask))
      state%mt(kk) = ieor(ieor(state%mt(kk + (mm - nn)), ishft(y, -1)), mag(y))
   end do
   y = ior(iand(state%mt(nn - 1), upper_mask), iand(state%mt(0), lower_mask))
   state%mt(nn - 1) = ieor(ieor(state%mt(mm - 1), ishft(y, -1)), mag(y))
   state%mti = 0
end if
y = state%mt(state%mti)
state%mti = state%mti + 1
y = ieor(y, ishft(y, -11))
y = ieor(y, iand(ishft(y, 7), int(z'9D2C5680', int64)))
y = ieor(y, iand(ishft(y, 15), int(z'EFC60000', int64)))
y = ieor(y, ishft(y, -18))
y = iand(y, mask32)
contains
pure integer(kind=int64) function mag(v)
integer(kind=int64), intent(in) :: v
mag = merge(matrix_a, 0_int64, iand(v, 1_int64) == 1)
end function mag
end function mt_next_uint32

!> uniform double in [0, 1) with 53 random bits (numpy random_sample / Python random())
function mt_random_sample(state) result(x)
type(mt19937), intent(inout) :: state
real(kind=dp) :: x
integer(kind=int64) :: a, b
a = ishft(mt_next_uint32(state), -5)
b = ishft(mt_next_uint32(state), -6)
x = (real(a, dp)*67108864.0_dp + real(b, dp))/9007199254740992.0_dp
end function mt_random_sample

!> integer in [0, max] by masked rejection sampling (numpy's random_interval and the
!> legacy bounded integers); max < 2**32
function mt_random_interval(state, max) result(v)
type(mt19937), intent(inout) :: state
integer(kind=int64), intent(in) :: max
integer(kind=int64) :: v, mask
v = 0
if (max <= 0) return
mask = max
mask = ior(mask, ishft(mask, -1))
mask = ior(mask, ishft(mask, -2))
mask = ior(mask, ishft(mask, -4))
mask = ior(mask, ishft(mask, -8))
mask = ior(mask, ishft(mask, -16))
do
   v = iand(mt_next_uint32(state), mask)
   if (v <= max) exit
end do
end function mt_random_interval

!> integer in [low, high) as numpy's legacy RandomState.randint(low, high)
function mt_randint(state, low, high) result(v)
type(mt19937), intent(inout) :: state
integer, intent(in) :: low, high
integer :: v
v = low + int(mt_random_interval(state, int(high - low - 1, int64)))
end function mt_randint

!> random permutation of 0, ..., n-1 as numpy's legacy RandomState.permutation(n)
function mt_permutation(state, n) result(p)
type(mt19937), intent(inout) :: state
integer, intent(in) :: n
integer :: p(n), i, j, t
p = [(i, i=0, n - 1)]
do i = n - 1, 1, -1
   j = int(mt_random_interval(state, int(i, int64)))
   t = p(i + 1)
   p(i + 1) = p(j + 1)
   p(j + 1) = t
end do
end function mt_permutation

!> Python's getrandbits(k) for 1 <= k <= 32
function mt_getrandbits(state, k) result(v)
type(mt19937), intent(inout) :: state
integer, intent(in) :: k
integer(kind=int64) :: v
v = ishft(mt_next_uint32(state), -(32 - k))
end function mt_getrandbits

!> Python's Random._randbelow(n): integer in [0, n), n < 2**32
function py_randbelow(state, n) result(r)
type(mt19937), intent(inout) :: state
integer(kind=int64), intent(in) :: n
integer(kind=int64) :: r
integer :: k
k = bit_size(n) - leadz(n)
do
   r = mt_getrandbits(state, k)
   if (r < n) exit
end do
end function py_randbelow

!> Python's Random.sample(range(n), k): k distinct integers of [0, n) in selection order
function py_sample_range(state, n, k) result(res)
type(mt19937), intent(inout) :: state
integer(kind=int64), intent(in) :: n
integer, intent(in) :: k
integer(kind=int64) :: res(k)
integer(kind=int64), allocatable :: pool(:)
integer(kind=int64) :: setsize, j, i
setsize = 21
if (k > 5) setsize = setsize + 4_int64**ceiling(log(3.0_dp*k)/log(4.0_dp))
if (n <= setsize) then
   pool = [(i, i=0, n - 1)]
   do i = 1, k
      j = py_randbelow(state, n - i + 1)
      res(i) = pool(j + 1)
      pool(j + 1) = pool(n - i + 1)
   end do
else
   do i = 1, k
      do
         j = py_randbelow(state, n)
         if (.not. any(res(1:i - 1) == j)) exit
      end do
      res(i) = j
   end do
end if
end function py_sample_range

end module skf_mt19937

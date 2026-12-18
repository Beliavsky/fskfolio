!> Translation of skfolio/utils/bootstrap.py: optimal block size of Politis & White (2004)
!> with the correction of Patton, Politis & White (2009), and the stationary bootstrap.
!>
!> Random numbers: the stationary bootstrap draws, as skfolio does with
!> `np.random.RandomState(seed)`, first n_bootstrap_samples*n_observations integers in
!> [0, n_observations) (randint) and then as many uniforms (rand), both in C order of a
!> (n_bootstrap_samples, n_observations) array. With a seed, the private generator
!> skf_mt19937 reproduces numpy's stream, so the indices equal skfolio's. The draws can also be
!> given directly to stationary_bootstrap_indices_from_draws.
!>
!> Layout: indices(n_observations, n_bootstrap_samples) holds 1-based row indices (column b is
!> skfolio's indices[b] + 1) and samples(n_observations, n_assets, n_bootstrap_samples) the
!> resampled returns (samples(:, :, b) is skfolio's samples[b]).
module skf_bootstrap
use, intrinsic :: iso_fortran_env, only: int64
use skf_kinds, only: dp
use skf_mt19937, only: mt19937, mt_seed, mt_seed_clock, mt_randint, mt_random_sample
implicit none
private
public :: optimal_block_size, stationary_bootstrap, stationary_bootstrap_indices, &
   stationary_bootstrap_indices_from_draws, median_block_size

contains

!> Optimal block size for a single series using the Politis & White algorithm.
function optimal_block_size(x) result(b)
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: b
real(kind=dp), allocatable :: eps(:), acv(:), abs_acorr(:)
real(kind=dp) :: b_max, cv, v1, v2, cross_prod, g, lr_acv, lam, d
integer :: n, kn, m_max, opt_m, i, k, m
n = size(x)
eps = x - sum(x)/n
b_max = ceiling(min(3.0_dp*sqrt(real(n, dp)), real(n, dp)/3.0_dp))
kn = max(5, int(log10(real(n, dp))))
m_max = ceiling(sqrt(real(n, dp))) + kn
cv = 2.0_dp*sqrt(log10(real(n, dp))/n)
allocate (acv(0:m_max), abs_acorr(0:m_max))
acv = 0.0_dp
abs_acorr = 0.0_dp
opt_m = -1
do i = 0, m_max
   v1 = dot_product(eps(i + 2:n), eps(i + 2:n))
   v2 = dot_product(eps(1:n - i - 1), eps(1:n - i - 1))
   cross_prod = dot_product(eps(i + 1:n), eps(1:n - i))
   acv(i) = cross_prod/n
   abs_acorr(i) = abs(cross_prod)/sqrt(v1*v2)
   if (i >= kn) then
      if (all(abs_acorr(i - kn:i - 1) < cv) .and. opt_m < 0) opt_m = i - kn
   end if
end do
if (opt_m >= 0) then
   m = 2*max(opt_m, 1)
else
   m = m_max
end if
m = min(m, m_max)
g = 0.0_dp
lr_acv = acv(0)
do k = 1, m
   if (real(k, dp)/m <= 0.5_dp) then
      lam = 1.0_dp
   else
      lam = 2.0_dp*(1.0_dp - real(k, dp)/m)
   end if
   g = g + 2.0_dp*lam*k*acv(k)
   lr_acv = lr_acv + 2.0_dp*lam*acv(k)
end do
d = 2.0_dp*lr_acv**2
b = ((2.0_dp*g**2)/d)**(1.0_dp/3.0_dp)*real(n, dp)**(1.0_dp/3.0_dp)
b = min(b, b_max)
end function optimal_block_size

!> Median of the optimal block sizes of the columns of returns(n_observations, n_assets)
!> (the default block size of the stationary bootstrap).
function median_block_size(returns) result(b)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp) :: b
real(kind=dp) :: v(size(returns, 2)), t
integer :: i, j, n
n = size(returns, 2)
do i = 1, n
   v(i) = optimal_block_size(returns(:, i))
end do
do i = 2, n
   t = v(i)
   j = i - 1
   do while (j >= 1)
      if (v(j) <= t) exit
      v(j + 1) = v(j)
      j = j - 1
   end do
   v(j + 1) = t
end do
if (mod(n, 2) == 1) then
   b = v((n + 1)/2)
else
   b = 0.5_dp*(v(n/2) + v(n/2 + 1))
end if
end function median_block_size

!> Stationary bootstrap indices from given draws: starts(n_observations, n_bootstrap_samples)
!> are uniform random row indices in [1, n_observations] and u(n_observations,
!> n_bootstrap_samples) uniforms in [0, 1). A block continues at observation t when
!> u(t, b) >= 1/block_size; otherwise it restarts at starts(t, b). Indices wrap around.
function stationary_bootstrap_indices_from_draws(starts, u, block_size) result(indices)
integer, intent(in) :: starts(:, :)
real(kind=dp), intent(in) :: u(:, :)
real(kind=dp), intent(in) :: block_size
integer :: indices(size(starts, 1), size(starts, 2))
integer :: n, t
n = size(starts, 1)
indices = starts - 1
do t = 2, n
   where (u(t, :) >= 1.0_dp/block_size) indices(t, :) = indices(t - 1, :) + 1
end do
indices = modulo(indices, n) + 1
end function stationary_bootstrap_indices_from_draws

!> Stationary bootstrap indices (1-based), shape (n_observations, n_bootstrap_samples).
!> block_size: expected block length (default: median of the optimal block sizes of the
!> assets). seed: seed of numpy's RandomState reproduced by skf_mt19937 (default: clock).
function stationary_bootstrap_indices(returns, n_bootstrap_samples, block_size, seed) &
   result(indices)
real(kind=dp), intent(in) :: returns(:, :)
integer, intent(in) :: n_bootstrap_samples
real(kind=dp), intent(in), optional :: block_size
integer, intent(in), optional :: seed
integer, allocatable :: indices(:, :)
integer, allocatable :: starts(:, :)
real(kind=dp), allocatable :: u(:, :)
type(mt19937) :: rng
real(kind=dp) :: bs
integer :: n, i, b
n = size(returns, 1)
if (present(seed)) then
   call mt_seed(rng, int(seed, int64))
else
   call mt_seed_clock(rng)
end if
if (present(block_size)) then
   bs = block_size
else
   bs = median_block_size(returns)
end if
allocate (starts(n, n_bootstrap_samples), u(n, n_bootstrap_samples))
do b = 1, n_bootstrap_samples
   do i = 1, n
      starts(i, b) = mt_randint(rng, 0, n) + 1
   end do
end do
do b = 1, n_bootstrap_samples
   do i = 1, n
      u(i, b) = mt_random_sample(rng)
   end do
end do
indices = stationary_bootstrap_indices_from_draws(starts, u, bs)
end function stationary_bootstrap_indices

!> Create n_bootstrap_samples samples from a multivariate return series via stationary
!> bootstrapping: samples(n_observations, n_assets, n_bootstrap_samples).
function stationary_bootstrap(returns, n_bootstrap_samples, block_size, seed) result(samples)
real(kind=dp), intent(in) :: returns(:, :)
integer, intent(in) :: n_bootstrap_samples
real(kind=dp), intent(in), optional :: block_size
integer, intent(in), optional :: seed
real(kind=dp), allocatable :: samples(:, :, :)
integer, allocatable :: indices(:, :)
integer :: b
indices = stationary_bootstrap_indices(returns, n_bootstrap_samples, block_size, seed)
allocate (samples(size(returns, 1), size(returns, 2), n_bootstrap_samples))
do b = 1, n_bootstrap_samples
   samples(:, :, b) = returns(indices(:, b), :)
end do
end function stationary_bootstrap

end module skf_bootstrap

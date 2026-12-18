!> Translation of skfolio/optimization/hierarchical/_seriation/_schur.py: SchurComplementary
!> (Peter Cotton's Schur complementary allocation). The seriated assets are recursively
!> bisected as in HRP, but the covariance blocks of each split are augmented by a fraction
!> gamma of their Schur complement; with keep_monotonic the effective gamma is the largest
!> one in [0, gamma] up to which the portfolio variance decreases.
module skf_schur
use skf_kinds, only: dp, nan, pos_inf, is_finite, skf_value_error, skf_optimization_error
use skf_linalg, only: eye
use skf_prior_base, only: return_distribution
use skf_stats, only: cov_nearest, is_cholesky_dec, inverse_multiply, multiply_by_inverse, &
   symmetric_step_up_matrix, symmetrize
use skf_hierarchical_base, only: base_seriated_optimization, bso_fit_impl, &
   apply_weight_constraints_to_split_factor, index_list, bisect_items
implicit none
private
public :: schur_complementary, schur_weights, schur_augmentation

type, extends(base_seriated_optimization) :: schur_complementary
   real(kind=dp) :: gamma = 0.5_dp
   logical :: keep_monotonic = .true.
   ! fitted
   real(kind=dp) :: effective_gamma = 0.0_dp
   logical :: has_effective_gamma = .false.   !< false: skfolio's effective_gamma_ is None
contains
   procedure :: fit_impl => schur_fit_impl
   procedure :: compute_weights => schur_compute_weights
   procedure :: validate_params => schur_validate_params
   procedure :: class_name => schur_class_name
end type schur_complementary

contains

function schur_class_name(self) result(s)
class(schur_complementary), intent(in) :: self
character(len=:), allocatable :: s
s = 'SchurComplementary'
end function schur_class_name

!> the seriated fit, with effective_gamma 0 for a single investable asset
subroutine schur_fit_impl(self, x, y, stat, errmsg)
class(schur_complementary), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
call bso_fit_impl(self, x, y, stat, errmsg)
if (stat /= 0) then
   self%has_effective_gamma = .false.
else if (size(self%seriation_estimator%ordering) == 1) then
   self%effective_gamma = 0.0_dp
   self%has_effective_gamma = .true.
end if
end subroutine schur_fit_impl

subroutine schur_validate_params(self, stat, errmsg)
class(schur_complementary), intent(inout) :: self
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
stat = 0
self%has_effective_gamma = .false.
if (.not. (self%gamma >= 0.0_dp .and. self%gamma <= 1.0_dp)) then
   stat = skf_value_error
   errmsg = 'gamma must be between 0 and 1.'
end if
end !> the seriated fit, with effective_gamma 0 for a single investable asset
subroutine schur_fit_impl(self, x, y, stat, errmsg)
class(schur_complementary), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
call bso_fit_impl(self, x, y, stat, errmsg)
if (stat /= 0) then
   self%has_effective_gamma = .false.
else if (size(self%seriation_estimator%ordering) == 1) then
   self%effective_gamma = 0.0_dp
   self%has_effective_gamma = .true.
end if
end subroutine schur_fit_impl

subroutine schur_validate_params

!> A - gamma B D^-1 B' corrected by (I - gamma B D^-1 M')^-1 and symmetrized
function schur_augmentation(a, b, d, gamma) result(a_aug)
real(kind=dp), intent(in) :: a(:, :), b(:, :), d(:, :), gamma
real(kind=dp), allocatable :: a_aug(:, :)
real(kind=dp), allocatable :: m(:, :), r(:, :)
integer :: na, nd
na = size(a, 1)
nd = size(d, 1)
if (gamma == 0.0_dp .or. na == 1 .or. nd == 1) then
   a_aug = a
   return
end if
a_aug = a - gamma*matmul(b, inverse_multiply(d, transpose(b)))
m = symmetric_step_up_matrix(na, nd)
r = eye(na) - gamma*matmul(multiply_by_inverse(b, d), transpose(m))
a_aug = inverse_multiply(r, a_aug)
call symmetrize(a_aug)
end function schur_augmentation

real(kind=dp) function naive_portfolio_variance(cov) result(v)
real(kind=dp), intent(in) :: cov(:, :)
real(kind=dp), allocatable :: w(:)
integer :: i
allocate (w(size(cov, 1)))
do i = 1, size(w)
   w(i) = 1.0_dp/cov(i, i)
end do
w = w/sum(w)
v = dot_product(w, matmul(cov, w))
end function naive_portfolio_variance

!> skfolio _compute_weights: Schur allocation for one gamma; ok is false when a block is
!> not positive definite (force_spd false) or cannot be repaired (force_spd true, stat set)
subroutine schur_weights(gamma, sorted_assets, covariance, max_weights, min_weights, &
   force_spd, weights, ok, stat, errmsg)
real(kind=dp), intent(in) :: gamma
integer, intent(in) :: sorted_assets(:)
real(kind=dp), intent(in) :: covariance(:, :), max_weights(:), min_weights(:)
logical, intent(in) :: force_spd
real(kind=dp), allocatable, intent(out) :: weights(:)
logical, intent(out) :: ok
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
real(kind=dp), allocatable :: cov(:, :), a(:, :), d(:, :), b(:, :), a_aug(:, :), d_aug(:, :)
type(index_list), allocatable :: items(:), pairs(:)
real(kind=dp) :: lv, rv, alpha
integer :: k
integer, allocatable :: l(:), r(:)
character(len=16) :: buf
stat = 0
ok = .true.
cov = covariance
allocate (weights(size(cov, 1)))
weights = 1.0_dp
allocate (items(1))
items(1)%ids = sorted_assets
do while (size(items) > 0)
   call bisect_items(items, pairs)
   do k = 1, size(pairs), 2
      l = pairs(k)%ids
      r = pairs(k + 1)%ids
      a = cov(l, l)
      d = cov(r, r)
      if (size(l) <= 1) then
         a_aug = a
         d_aug = d
      else
         b = cov(l, r)
         a_aug = schur_augmentation(a, b, d, gamma)
         d_aug = schur_augmentation(d, transpose(b), a, gamma)
      end if
      if (.not. force_spd) then
         if (.not. is_cholesky_dec(a_aug) .or. .not. is_cholesky_dec(d_aug)) then
            ok = .false.
            deallocate (weights)
            return
         end if
      else
         if (.not. is_cholesky_dec(a_aug)) call repair(a_aug)
         if (stat == 0 .and. .not. is_cholesky_dec(d_aug)) call repair(d_aug)
         if (stat /= 0) then
            write (buf, '(f0.4)') gamma
            errmsg = 'Schur complement failed with gamma='//trim(buf)// &
               '. Choose a smaller gamma or set `keep_monotonic=True`'
            ok = .false.
            deallocate (weights)
            return
         end if
      end if
      cov(l, l) = a_aug
      cov(r, r) = d_aug
      lv = naive_portfolio_variance(a_aug)
      rv = naive_portfolio_variance(d_aug)
      alpha = 1.0_dp - lv/(lv + rv)
      alpha = apply_weight_constraints_to_split_factor(alpha, max_weights, min_weights, &
         weights, l, r)
      weights(l) = weights(l)*alpha
      weights(r) = weights(r)*(1.0_dp - alpha)
   end do
   call move_alloc(pairs, items)
end do
contains
subroutine repair(m)
real(kind=dp), allocatable, intent(inout) :: m(:, :)
integer :: i, st
do i = 1, size(m, 1)
   if (.not. (m(i, i) > 0.0_dp) .or. .not. all(is_finite(m))) then
      stat = skf_optimization_error
      return
   end if
end do
m = cov_nearest(m, warn=.false., stat=st)
if (st /= 0) stat = skf_optimization_error
end subroutine repair
end subroutine schur_weights

subroutine schur_compute_weights(self, rd, ordering, min_weights, max_weights, weights, stat, &
   errmsg)
class(schur_complementary), intent(inout) :: self
type(return_distribution), intent(in) :: rd
integer, intent(in) :: ordering(:)
real(kind=dp), intent(in) :: min_weights(:), max_weights(:)
real(kind=dp), allocatable, intent(out) :: weights(:)
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
real(kind=dp), allocatable :: cov(:, :)
logical :: ok
stat = 0
cov = cov_nearest(rd%covariance, warn=.false., stat=stat)
if (stat /= 0) then
   errmsg = 'Unable to find the nearest positive definite matrix'
   return
end if
if (self%keep_monotonic) then
   call monotonic_weights(self%gamma, ordering, cov, max_weights, min_weights, weights, &
      self%effective_gamma, ok, stat, errmsg)
else
   call schur_weights(self%gamma, ordering, cov, max_weights, min_weights, .true., weights, &
      ok, stat, errmsg)
   self%effective_gamma = self%gamma
end if
if (stat /= 0) then
   stat = skf_optimization_error
   return
end if
if (.not. ok) then
   stat = skf_optimization_error
   errmsg = 'Schur allocation could not produce valid weights.'
   return
end if
self%has_effective_gamma = .true.
end subroutine schur_compute_weights

!> skfolio _compute_monotonic_weights: sweep gamma in [0, max_gamma] by steps of 0.1 and
!> refine the turning point of the portfolio variance by bisection
subroutine monotonic_weights(max_gamma, sorted_assets, cov, max_weights, min_weights, &
   weights, gamma_out, ok, stat, errmsg)
real(kind=dp), intent(in) :: max_gamma
integer, intent(in) :: sorted_assets(:)
real(kind=dp), intent(in) :: cov(:, :), max_weights(:), min_weights(:)
real(kind=dp), allocatable, intent(out) :: weights(:)
real(kind=dp), intent(out) :: gamma_out
logical, intent(out) :: ok
integer, intent(out) :: stat
character(len=:), allocatable, intent(out) :: errmsg
real(kind=dp), parameter :: step = 0.1_dp, tol = 1.0e-4_dp
real(kind=dp), allocatable :: gammas(:), variances(:), w(:), prev_w(:), lower_w(:), wtmp(:)
real(kind=dp) :: variance, variance_h
logical :: has_w, has_prev, has_lower, wok
integer :: n, i, low
stat = 0
ok = .true.
if (max_gamma == 0.0_dp) then
   call schur_weights(0.0_dp, sorted_assets, cov, max_weights, min_weights, .true., weights, &
      ok, stat, errmsg)
   gamma_out = 0.0_dp
   return
end if
n = ceiling(max_gamma/step) + 1
allocate (gammas(n), variances(n))
do i = 1, n
   gammas(i) = real(i - 1, dp)*(max_gamma/real(n - 1, dp))
end do
gammas(n) = max_gamma
variances = nan()
call objective(gammas(1), variance, w, has_w)
variances(1) = variance
has_prev = has_w
if (has_w) prev_w = w
has_lower = .false.
do i = 2, n
   has_lower = has_prev
   if (has_prev) lower_w = prev_w
   has_prev = has_w
   if (has_w) prev_w = w
   call objective(gammas(i), variance, w, has_w)
   variances(i) = variance
   if (variance >= variances(i - 1)) then
      low = max(1, i - 2)
      call binary_search(gammas(low), gammas(i), variances(low), lower_w, has_lower)
      return
   end if
end do
if (max_gamma <= tol) then
   variance_h = variances(1)
else
   call objective(max_gamma - tol, variance_h, wtmp, wok)
end if
if (variance <= variance_h) then
   ok = has_w
   if (has_w) weights = w
   gamma_out = max_gamma
   return
end if
call binary_search(gammas(n - 1), max_gamma, variances(n - 1), prev_w, has_prev)
contains
subroutine objective(g, v, wo, has)
real(kind=dp), intent(in) :: g
real(kind=dp), intent(out) :: v
real(kind=dp), allocatable, intent(out) :: wo(:)
logical, intent(out) :: has
integer :: st
character(len=:), allocatable :: msg
call schur_weights(g, sorted_assets, cov, max_weights, min_weights, .false., wo, has, st, &
   msg)
if (has) then
   v = dot_product(wo, matmul(cov, wo))
else
   v = pos_inf()
end if
end subroutine objective

subroutine binary_search(low_gamma0, high_gamma0, low_variance0, low_w0, has_low0)
real(kind=dp), intent(in) :: low_gamma0, high_gamma0, low_variance0
real(kind=dp), allocatable, intent(in) :: low_w0(:)
logical, intent(in) :: has_low0
real(kind=dp) :: low_gamma, high_gamma, low_variance, mid, v, gh, vh, initial_gamma, &
   initial_variance
real(kind=dp), allocatable :: low_w(:), wm(:), wt(:)
logical :: has_low, hm, decreasing, ht
integer :: it, max_iter
low_gamma = low_gamma0
high_gamma = high_gamma0
low_variance = low_variance0
has_low = has_low0
if (has_low) low_w = low_w0
max_iter = max(1, ceiling(log((high_gamma - low_gamma)/tol)/log(2.0_dp)*2.0_dp + 1.0_dp))
initial_gamma = low_gamma
initial_variance = low_variance
do it = 1, max_iter
   mid = 0.5_dp*(low_gamma + high_gamma)
   call objective(mid, v, wm, hm)
   decreasing = hm .and. v <= low_variance
   if (decreasing) then
      gh = max(0.0_dp, mid - tol)
      if (gh == initial_gamma) then
         vh = initial_variance
      else
         call objective(gh, vh, wt, ht)
      end if
      decreasing = v <= vh
   end if
   if (decreasing) then
      low_gamma = mid
      low_variance = v
      low_w = wm
      has_low = .true.
   else
      high_gamma = mid
   end if
   if (low_gamma > initial_gamma .and. hm .and. (high_gamma - low_gamma) <= tol) exit
end do
ok = has_low
if (has_low) weights = low_w
gamma_out = low_gamma
end subroutine binary_search
end subroutine monotonic_weights

end module skf_schur

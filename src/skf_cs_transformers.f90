!> Translation of skfolio/preprocessing/_transformer/_cross_sectional: transformers applied to
!> each cross-section (row) of a matrix x(n_observations, n_assets) of asset characteristics:
!> CSWinsorizer, CSPercentileRankScaler, CSGaussianRankScaler, CSStandardScaler and
!> CSTanhShrinker. Optional cs_weights (same shape, nonnegative) restrict the estimation of the
!> statistics to positively weighted assets and weight the means; optional cs_groups (integer
!> labels, -1 for missing) make the statistics group-wise, with a fallback to the whole
!> cross-section for groups smaller than min_group_size. Non-finite values stay NaN.
module skf_cs_transformers
use skf_kinds, only: dp, nan, is_finite, raise_error, skf_value_error
use skf_brent, only: norm_ppf
implicit none
private
public :: cs_winsorizer, cs_percentile_rank_scaler, cs_gaussian_rank_scaler, &
   cs_standard_scaler, cs_tanh_shrinker, cs_percentile_rank

real(kind=dp), parameter :: mad_consistency = 1.4826022185056018_dp

type :: cs_winsorizer
   real(kind=dp) :: low = 0.01_dp
   real(kind=dp) :: high = 0.99_dp
contains
   procedure :: transform => win_transform
end type cs_winsorizer

type :: cs_percentile_rank_scaler
   integer :: min_group_size = 8
contains
   procedure :: transform => pr_transform
end type cs_percentile_rank_scaler

type :: cs_gaussian_rank_scaler
   integer :: min_group_size = 8
   logical :: scale = .true.
   real(kind=dp) :: atol = 1.0e-12_dp
contains
   procedure :: transform => gr_transform
end type cs_gaussian_rank_scaler

type :: cs_standard_scaler
   integer :: min_group_size = 8
   real(kind=dp) :: atol = 1.0e-12_dp
contains
   procedure :: transform => ss_transform
end type cs_standard_scaler

type :: cs_tanh_shrinker
   real(kind=dp) :: knee = 3.0_dp
   real(kind=dp) :: atol = 1.0e-12_dp
contains
   procedure :: transform => th_transform
end type cs_tanh_shrinker

contains

! ---------------------------------------------------------------- helpers

!> finite mask, estimation mask and weights zeroed where x is not finite
subroutine prepare(x, cs_weights, finite, est, w, has_w)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: cs_weights(:, :)
logical, allocatable, intent(out) :: finite(:, :), est(:, :)
real(kind=dp), allocatable, intent(out) :: w(:, :)
logical, intent(out) :: has_w
finite = is_finite(x)
has_w = present(cs_weights)
if (has_w) then
   if (size(cs_weights, 1) /= size(x, 1) .or. size(cs_weights, 2) /= size(x, 2)) &
      call raise_error(skf_value_error, '`cs_weights` must have the same shape as `X`.')
   if (any(cs_weights < 0.0_dp)) call raise_error(skf_value_error, &
      '`cs_weights` must be non-negative.')
   w = merge(cs_weights, 0.0_dp, finite)
   est = finite .and. w > 0.0_dp
else
   allocate (w(size(x, 1), size(x, 2)))
   w = 1.0_dp
   est = finite
end if
end subroutine prepare

!> weighted (or plain) mean of each row over the estimation mask
function row_mean(x, w, has_w, est) result(m)
real(kind=dp), intent(in) :: x(:, :), w(:, :)
logical, intent(in) :: has_w, est(:, :)
real(kind=dp) :: m(size(x, 1))
real(kind=dp) :: tw
integer :: i
do i = 1, size(x, 1)
   if (has_w) then
      tw = sum(w(i, :))
      if (tw == 0.0_dp) then
         m(i) = nan()
      else
         m(i) = sum(w(i, :)*x(i, :), mask=est(i, :))/tw
      end if
   else
      if (count(est(i, :)) == 0) then
         m(i) = nan()
      else
         m(i) = sum(x(i, :), mask=est(i, :))/count(est(i, :))
      end if
   end if
end do
end function row_mean

!> equal-weighted standard deviation of each row around mean, over the estimation mask
function row_std(x, mean, est) result(s)
real(kind=dp), intent(in) :: x(:, :), mean(:)
logical, intent(in) :: est(:, :)
real(kind=dp) :: s(size(x, 1))
integer :: i, n
do i = 1, size(x, 1)
   n = count(est(i, :))
   if (n - 1 <= 0) then
      s(i) = nan()
   else
      s(i) = sqrt(sum((x(i, :) - mean(i))**2, mask=est(i, :))/(n - 1))
   end if
end do
end function row_std

!> recenter (weighted mean) and rescale (equal-weighted std) each row
function recenter_rescale(x, finite, w, has_w, est, atol, scale) result(y)
real(kind=dp), intent(in) :: x(:, :), w(:, :), atol
logical, intent(in) :: finite(:, :), has_w, est(:, :), scale
real(kind=dp) :: y(size(x, 1), size(x, 2))
real(kind=dp) :: m(size(x, 1)), s(size(x, 1))
integer :: i, j
m = row_mean(x, w, has_w, est)
do i = 1, size(x, 1)
   y(i, :) = x(i, :) - m(i)
end do
if (scale) then
   s = row_std(y, [(0.0_dp, i=1, size(x, 1))], est)
   do i = 1, size(x, 1)
      do j = 1, size(x, 2)
         if (.not. finite(i, j)) then
            y(i, j) = nan()
         else if (s(i) > atol) then
            y(i, j) = y(i, j)/s(i)
         else
            y(i, j) = 0.0_dp
         end if
      end do
   end do
end if
do i = 1, size(x, 1)
   if (.not. any(est(i, :))) y(i, :) = nan()
end do
end function recenter_rescale

!> mid-rank percentile of each finite value among the estimation values of its row
!> (and group), clipped to [0.5/n, 1 - 0.5/n]
function cs_percentile_rank(x, finite, est, cs_groups, min_group_size) result(p)
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in) :: finite(:, :), est(:, :)
integer, intent(in), optional :: cs_groups(:, :)
integer, intent(in) :: min_group_size
real(kind=dp) :: p(size(x, 1), size(x, 2))
logical, allocatable :: sel(:), fallback(:)
integer :: i, j, k, g, ng
integer, allocatable :: labels(:)
p = nan()
if (.not. present(cs_groups)) then
   do i = 1, size(x, 1)
      call rank_row(x(i, :), finite(i, :), est(i, :), p(i, :))
   end do
   return
end if
if (size(cs_groups, 1) /= size(x, 1) .or. size(cs_groups, 2) /= size(x, 2)) &
   call raise_error(skf_value_error, '`cs_groups` must have the same shape as `X`.')
if (any(cs_groups < -1)) call raise_error(skf_value_error, &
   '`cs_groups` must contain integers >= -1.')
allocate (sel(size(x, 2)), fallback(size(x, 2)))
do i = 1, size(x, 1)
   labels = unique_labels(cs_groups(i, :))
   ng = size(labels)
   fallback = cs_groups(i, :) == -1
   do k = 1, ng
      g = labels(k)
      sel = cs_groups(i, :) == g
      if (count(est(i, :) .and. sel) < min_group_size) then
         fallback = fallback .or. sel
         cycle
      end if
      block
         real(kind=dp) :: pg(size(x, 2))
         call rank_row(x(i, :), finite(i, :) .and. sel, est(i, :) .and. sel, pg)
         where (sel .and. finite(i, :)) p(i, :) = pg
      end block
   end do
   if (any(fallback)) then
      block
         real(kind=dp) :: pf(size(x, 2))
         call rank_row(x(i, :), finite(i, :), est(i, :), pf)
         do j = 1, size(x, 2)
            if (fallback(j) .and. finite(i, j)) p(i, j) = pf(j)
         end do
      end block
   end if
end do
contains
function unique_labels(a) result(u)
integer, intent(in) :: a(:)
integer, allocatable :: u(:)
integer :: jj
allocate (u(0))
do jj = 1, size(a)
   if (a(jj) >= 0) then
      if (.not. any(u == a(jj))) u = [u, a(jj)]
   end if
end do
end function unique_labels
end function cs_percentile_rank

subroutine rank_row(v, fin, es, out)
real(kind=dp), intent(in) :: v(:)
logical, intent(in) :: fin(:), es(:)
real(kind=dp), intent(out) :: out(:)
real(kind=dp), allocatable :: s(:)
real(kind=dp) :: n, lt, le, r
integer :: j
out = nan()
s = pack(v, es)
n = size(s)
if (n == 0) return
do j = 1, size(v)
   if (.not. fin(j)) cycle
   lt = count(s < v(j))
   le = count(s <= v(j))
   r = 0.5_dp*(lt + le)/n
   out(j) = min(max(r, 0.5_dp/n), 1.0_dp - 0.5_dp/n)
end do
end subroutine rank_row

!> numpy percentile (linear interpolation) of v at q in [0, 100]
real(kind=dp) function percentile(v, q) result(r)
real(kind=dp), intent(in) :: v(:), q
real(kind=dp), allocatable :: s(:)
real(kind=dp) :: pos, frac
integer :: lo
s = sorted(v)
pos = (size(s) - 1)*q/100.0_dp
lo = int(floor(pos))
frac = pos - lo
if (lo + 1 >= size(s)) then
   r = s(size(s))
else
   r = s(lo + 1) + frac*(s(lo + 2) - s(lo + 1))
end if
end function percentile

function sorted(v) result(s)
real(kind=dp), intent(in) :: v(:)
real(kind=dp), allocatable :: s(:)
real(kind=dp) :: t
integer :: a, b
s = v
do a = 2, size(s)
   t = s(a)
   b = a - 1
   do while (b >= 1)
      if (s(b) <= t) exit
      s(b + 1) = s(b)
      b = b - 1
   end do
   s(b + 1) = t
end do
end function sorted

real(kind=dp) function median(v)
real(kind=dp), intent(in) :: v(:)
median = percentile(v, 50.0_dp)
end function median

! ---------------------------------------------------------------- transformers

!> clip each row to its [low, high] quantiles (of the estimation values)
function win_transform(self, x, cs_weights) result(y)
class(cs_winsorizer), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: cs_weights(:, :)
real(kind=dp), allocatable :: y(:, :)
real(kind=dp), allocatable :: v(:)
real(kind=dp) :: lo, hi
integer :: i, j
if (.not. (0.0_dp <= self%low .and. self%low < self%high .and. self%high <= 1.0_dp)) &
   call raise_error(skf_value_error, '`low` and `high` must satisfy 0.0 <= low < high <= 1.0')
y = x
do i = 1, size(x, 1)
   if (present(cs_weights)) then
      v = pack(x(i, :), cs_weights(i, :) > 0.0_dp .and. is_finite(x(i, :)))
   else
      v = pack(x(i, :), is_finite(x(i, :)))
   end if
   if (size(v) == 0) then
      lo = nan()
      hi = nan()
   else
      lo = percentile(v, 100.0_dp*self%low)
      hi = percentile(v, 100.0_dp*self%high)
   end if
   do j = 1, size(x, 2)
      if (y(i, j) /= y(i, j)) cycle
      if (lo /= lo) then
         y(i, j) = nan()
      else
         y(i, j) = min(max(y(i, j), lo), hi)
      end if
   end do
end do
end function win_transform

!> mid-rank percentile of each value in its cross-section (or group)
function pr_transform(self, x, cs_weights, cs_groups) result(y)
class(cs_percentile_rank_scaler), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: cs_weights(:, :)
integer, intent(in), optional :: cs_groups(:, :)
real(kind=dp), allocatable :: y(:, :)
logical, allocatable :: finite(:, :), est(:, :)
real(kind=dp), allocatable :: w(:, :)
logical :: has_w
if (self%min_group_size < 1) call raise_error(skf_value_error, &
   '`min_group_size` must be an integer >= 1')
call prepare(x, cs_weights, finite, est, w, has_w)
y = cs_percentile_rank(x, finite, est, cs_groups, self%min_group_size)
end function pr_transform

!> Gaussian scores of the percentile ranks, recentered (weighted) and rescaled
function gr_transform(self, x, cs_weights, cs_groups) result(y)
class(cs_gaussian_rank_scaler), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: cs_weights(:, :)
integer, intent(in), optional :: cs_groups(:, :)
real(kind=dp), allocatable :: y(:, :), p(:, :)
logical, allocatable :: finite(:, :), est(:, :)
real(kind=dp), allocatable :: w(:, :)
logical :: has_w
if (self%min_group_size < 1) call raise_error(skf_value_error, &
   '`min_group_size` must be an integer >= 1')
if (self%atol < 0.0_dp) call raise_error(skf_value_error, '`atol` must be >= 0')
call prepare(x, cs_weights, finite, est, w, has_w)
p = cs_percentile_rank(x, finite, est, cs_groups, self%min_group_size)
p = norm_ppf(p)
y = recenter_rescale(p, finite, w, has_w, est, self%atol, self%scale)
end function gr_transform

!> z-scores in each cross-section (or group, falling back to the cross-section)
function ss_transform(self, x, cs_weights, cs_groups) result(y)
class(cs_standard_scaler), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: cs_weights(:, :)
integer, intent(in), optional :: cs_groups(:, :)
real(kind=dp), allocatable :: y(:, :), z(:, :), mcell(:, :), scell(:, :)
logical, allocatable :: finite(:, :), est(:, :), sel(:), estg(:)
real(kind=dp), allocatable :: w(:, :), mg(:), sg(:)
logical :: has_w
integer :: i, j, k, cnt
integer, allocatable :: labels(:)
real(kind=dp) :: sw, m, s
if (self%min_group_size < 1) call raise_error(skf_value_error, '`min_group_size` must be >= 1')
if (self%atol < 0.0_dp) call raise_error(skf_value_error, '`atol` must be >= 0')
call prepare(x, cs_weights, finite, est, w, has_w)
mg = row_mean(x, w, has_w, est)
sg = row_std(x, mg, est)
allocate (mcell(size(x, 1), size(x, 2)), scell(size(x, 1), size(x, 2)), z(size(x, 1), size(x, 2)))
do i = 1, size(x, 1)
   mcell(i, :) = mg(i)
   scell(i, :) = sg(i)
end do
if (present(cs_groups)) then
   if (any(cs_groups < -1)) call raise_error(skf_value_error, &
      '`cs_groups` must contain integers >= -1.')
   do i = 1, size(x, 1)
      allocate (labels(0))
      do j = 1, size(x, 2)
         if (cs_groups(i, j) >= 0) then
            if (.not. any(labels == cs_groups(i, j))) labels = [labels, cs_groups(i, j)]
         end if
      end do
      do k = 1, size(labels)
         sel = cs_groups(i, :) == labels(k)
         estg = est(i, :) .and. sel
         cnt = count(estg)
         if (cnt < self%min_group_size) cycle
         sw = sum(w(i, :), mask=estg)
         if (sw == 0.0_dp) then
            m = nan()
         else
            m = sum(w(i, :)*x(i, :), mask=estg)/sw
         end if
         if (cnt - 1 <= 0) then
            s = nan()
         else
            s = sqrt(sum((x(i, :) - m)**2, mask=estg)/(cnt - 1))
         end if
         where (sel)
            mcell(i, :) = m
            scell(i, :) = s
         end where
      end do
      deallocate (labels)
   end do
end if
do i = 1, size(x, 1)
   do j = 1, size(x, 2)
      if (.not. finite(i, j)) then
         z(i, j) = nan()
      else if (scell(i, j) > self%atol) then
         z(i, j) = (x(i, j) - mcell(i, j))/scell(i, j)
      else
         z(i, j) = 0.0_dp
      end if
   end do
end do
if (present(cs_groups)) then
   y = recenter_rescale(z, finite, w, has_w, est, self%atol, .true.)
else
   y = z
   do i = 1, size(x, 1)
      if (.not. any(est(i, :))) y(i, :) = nan()
   end do
end if
end function ss_transform

!> soft clipping: median + h*tanh((x - median)/h), h = knee * 1.4826 * MAD
function th_transform(self, x, cs_weights) result(y)
class(cs_tanh_shrinker), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: cs_weights(:, :)
real(kind=dp), allocatable :: y(:, :), v(:)
real(kind=dp) :: med, mad, sc, hw
integer :: i
if (self%knee <= 0.0_dp) call raise_error(skf_value_error, '`knee` must be strictly positive')
if (self%atol < 0.0_dp) call raise_error(skf_value_error, '`atol` must be >= 0')
y = x
do i = 1, size(x, 1)
   if (present(cs_weights)) then
      v = pack(x(i, :), cs_weights(i, :) > 0.0_dp .and. is_finite(x(i, :)))
   else
      v = pack(x(i, :), is_finite(x(i, :)))
   end if
   if (size(v) == 0) then
      y(i, :) = nan()
      cycle
   end if
   med = median(v)
   mad = median(abs(v - med))
   sc = mad_consistency*mad
   hw = sc*self%knee
   if (sc > self%atol) y(i, :) = med + hw*tanh((x(i, :) - med)/hw)
end do
end function th_transform

end module skf_cs_transformers

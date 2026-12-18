!> Translation of skfolio/distance (_base.py, _utils.py, _pearson_distance.py,
!> _kendall_distance.py, _spearman_distance.py, _covariance_distance.py,
!> _distance_correlation.py, _mutual_information.py, _graph_distance.py): the distance
!> estimators, which fit a codependence matrix and the derived distance matrix
!> (components codependence and distance, skfolio's codependence_ and distance_).
!> Kendall's tau-b and Spearman's rank correlation are computed as pandas/scipy do
!> (tau-b with ties, Spearman as the Pearson correlation of average ranks); the histograms
!> and the mutual information follow numpy.histogram/histogram2d and
!> sklearn.metrics.mutual_info_score.
!> GraphDistance takes the graph at the last observation as a dense adjacency matrix
!> adjacency(n_nodes, n_nodes) (edge i -> j: dependency of i on j) and the node of each asset
!> (asset_nodes, 0 when the asset is absent from the graph), instead of a GraphSeries.
module skf_distance
use, intrinsic :: iso_fortran_env, only: int64
use skf_kinds, only: dp, nan, is_nan, is_finite, raise_error, skf_value_error, skf_type_error
use skf_stats, only: cov_to_corr, assert_is_symmetric, symmetrize, &
   is_positive_semidefinite_atol, n_bins_freedman, n_bins_knuth, nbins_freedman, nbins_knuth, &
   failed
use skf_linalg_extra, only: argsort
use skf_moments_base, only: base_covariance_estimator
use skf_covariance, only: gerber_covariance
implicit none
private
public :: base_distance, pearson_distance, kendall_distance, spearman_distance, &
   covariance_distance, distance_correlation, mutual_information, graph_distance
public :: corr_to_distance, cov_to_distance, pearson_corrcoef, kendall_corr, spearman_corr, &
   rank_average, kendall_tau, distance_correlation_value, histogram_counts, &
   histogram2d_counts, mutual_info_score, entropy, numpy_linspace, nbins_freedman, nbins_knuth

!> base type of the distance estimators (skfolio BaseDistance)
type, abstract :: base_distance
   real(kind=dp), allocatable :: codependence(:, :) !< codependence matrix (n_assets, n_assets)
   real(kind=dp), allocatable :: distance(:, :)     !< distance matrix (n_assets, n_assets)
   integer :: n_features_in = 0
contains
   procedure(distance_fit), deferred :: fit
   procedure :: requires_covariance_input => bd_requires_covariance_input
end type base_distance

abstract interface
   !> fit on returns x(n_observations, n_assets), or on a covariance matrix when
   !> requires_covariance_input() is true; sample_weight is used by estimators supporting it
   subroutine distance_fit(self, x, stat, sample_weight)
      import :: base_distance, dp
      class(base_distance), intent(inout) :: self
      real(kind=dp), intent(in) :: x(:, :)
      integer, intent(out), optional :: stat
      real(kind=dp), intent(in), optional :: sample_weight(:)
   end subroutine distance_fit
end interface

!> Pearson distance: codependence from the Pearson correlation
type, extends(base_distance) :: pearson_distance
   logical :: absolute = .false.
   real(kind=dp) :: power = 1.0_dp
contains
   procedure :: fit => pearson_fit
end type pearson_distance

!> Kendall distance: codependence from Kendall's tau-b
type, extends(base_distance) :: kendall_distance
   logical :: absolute = .false.
   real(kind=dp) :: power = 1.0_dp
contains
   procedure :: fit => kendall_fit
end type kendall_distance

!> Spearman distance: codependence from Spearman's rank correlation
type, extends(base_distance) :: spearman_distance
   logical :: absolute = .false.
   real(kind=dp) :: power = 1.0_dp
contains
   procedure :: fit => spearman_fit
end type spearman_distance

!> Covariance distance: codependence from the correlation of a covariance estimator
!> (default GerberCovariance), or of a precomputed covariance passed to fit when
!> precomputed is true (NaN diagonal entries exclude assets)
type, extends(base_distance) :: covariance_distance
   class(base_covariance_estimator), allocatable :: covariance_estimator
   logical :: precomputed = .false.
   logical :: absolute = .false.
   real(kind=dp) :: power = 1.0_dp
contains
   procedure :: fit => covariance_distance_fit
   procedure :: requires_covariance_input => cd_requires_covariance_input
end type covariance_distance

!> distance correlation (Szekely 2005)
type, extends(base_distance) :: distance_correlation
   real(kind=dp) :: threshold = 0.5_dp
contains
   procedure :: fit => dcorr_fit
end type distance_correlation

!> mutual information and (normalized) variation of information
type, extends(base_distance) :: mutual_information
   integer :: n_bins_method = nbins_freedman
   integer :: n_bins = 0                !< 0: use n_bins_method
   logical :: normalize = .true.
contains
   procedure :: fit => mi_fit
end type mutual_information

!> graph distance between the assets' propagated dependency profiles
type, extends(base_distance) :: graph_distance
   integer :: max_hops = 2
   real(kind=dp) :: decay = 0.5_dp
   logical :: normalize_adjacency = .true.
   real(kind=dp), allocatable :: adjacency(:, :) !< graph at the last observation
   integer, allocatable :: asset_nodes(:)        !< node of each asset (0: not in the graph)
contains
   procedure :: fit => graph_fit
   procedure :: partial_fit => graph_fit
end type graph_distance

contains

logical function bd_requires_covariance_input(self) result(r)
class(base_distance), intent(in) :: self
r = .false.
end function bd_requires_covariance_input

logical function cd_requires_covariance_input(self) result(r)
class(covariance_distance), intent(in) :: self
r = self%precomputed
end function cd_requires_covariance_input

!> skfolio _corr_to_distance: codependence = |corr|^power (or corr^power) and
!> distance = sqrt(clip(scale (1 - codependence), 0, 1)), scale 0.5 for odd powers
subroutine corr_to_distance(corr, absolute, power, codependence, distance, stat)
real(kind=dp), intent(in) :: corr(:, :)
logical, intent(in) :: absolute
real(kind=dp), intent(in) :: power
real(kind=dp), allocatable, intent(out) :: codependence(:, :), distance(:, :)
integer, intent(out), optional :: stat
real(kind=dp) :: scale
if (present(stat)) stat = 0
if (.not. (is_finite(power) .and. power > 0.0_dp)) then
   call raise_error(skf_value_error, 'power must be finite and strictly positive', stat)
   return
end if
if (.not. absolute .and. mod(power, 1.0_dp) /= 0.0_dp) then
   call raise_error(skf_value_error, 'power must have an integer value when absolute=False.', &
      stat)
   return
end if
codependence = corr
if (absolute) codependence = abs(codependence)
if (power /= 1.0_dp) then
   if (mod(power, 1.0_dp) == 0.0_dp) then
      codependence = codependence**nint(power)
   else
      codependence = codependence**power
   end if
end if
scale = 1.0_dp
if (.not. absolute .and. mod(power, 2.0_dp) == 1.0_dp) scale = 0.5_dp
distance = scale*(1.0_dp - codependence)
distance = sqrt(min(max(distance, 0.0_dp), 1.0_dp))
end subroutine corr_to_distance

!> skfolio _cov_to_distance: correlation of the available block (finite diagonal) checked
!> for symmetry and positive semidefiniteness, then corr_to_distance; excluded assets
!> keep NaN rows and columns
subroutine cov_to_distance(cov, absolute, power, codependence, distance, stat)
real(kind=dp), intent(in) :: cov(:, :)
logical, intent(in) :: absolute
real(kind=dp), intent(in) :: power
real(kind=dp), allocatable, intent(out) :: codependence(:, :), distance(:, :)
integer, intent(out), optional :: stat
logical, allocatable :: available(:)
integer, allocatable :: idx(:)
real(kind=dp), allocatable :: acov(:, :), corr(:, :), std(:), c(:, :), d(:, :)
real(kind=dp) :: tolerance
integer :: n, m, i
if (present(stat)) stat = 0
n = size(cov, 1)
if (size(cov, 2) /= n) then
   call raise_error(skf_value_error, 'The matrix must be square', stat)
   return
end if
if (any(.not. is_finite(cov) .and. .not. is_nan(cov))) then
   call raise_error(skf_value_error, 'The covariance contains infinite values.', stat)
   return
end if
allocate (available(n))
do i = 1, n
   available(i) = .not. is_nan(cov(i, i))
end do
idx = pack([(i, i=1, n)], available)
m = size(idx)
allocate (codependence(n, n), distance(n, n))
codependence = nan()
distance = nan()
if (m == 0) return
acov = cov(idx, idx)
if (any(is_nan(acov))) then
   call raise_error(skf_value_error, &
      'The matrix contains missing values between available assets.', stat)
   return
end if
do i = 1, m
   if (acov(i, i) <= 0.0_dp) then
      call raise_error(skf_value_error, &
         'Available covariance variances must be strictly positive.', stat)
      return
   end if
end do
allocate (corr(m, m), std(m))
call cov_to_corr(acov, corr, std)
tolerance = 64.0_dp*epsilon(1.0_dp)*m
call assert_is_symmetric(corr, rtol=0.0_dp, atol=tolerance, stat=stat)
if (failed(stat)) return
call symmetrize(corr)
if (.not. is_positive_semidefinite_atol(corr, tolerance)) then
   call raise_error(skf_value_error, 'The covariance must be positive semidefinite.', stat)
   return
end if
corr = min(max(corr, -1.0_dp), 1.0_dp)
call corr_to_distance(corr, absolute, power, c, d, stat)
if (failed(stat)) return
codependence(idx, idx) = c
distance(idx, idx) = d
end subroutine cov_to_distance

!> numpy.corrcoef of the columns of x
function pearson_corrcoef(x) result(c)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), allocatable :: c(:, :)
real(kind=dp), allocatable :: xc(:, :), sd(:)
integer :: n, m, i, j
n = size(x, 1)
m = size(x, 2)
xc = x
do j = 1, m
   xc(:, j) = xc(:, j) - sum(xc(:, j))/n
end do
c = matmul(transpose(xc), xc)/real(n - 1, dp)
allocate (sd(m))
do j = 1, m
   sd(j) = sqrt(c(j, j))
end do
do j = 1, m
   do i = 1, m
      c(i, j) = c(i, j)/sd(i)
   end do
end do
do j = 1, m
   c(:, j) = c(:, j)/sd(j)
end do
c = min(max(c, -1.0_dp), 1.0_dp)
end function pearson_corrcoef

!> ranks of x (1-based) with ties given their average rank (scipy rankdata 'average')
function rank_average(x) result(r)
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: r(size(x))
integer, allocatable :: idx(:)
integer :: n, i, j, k
n = size(x)
idx = argsort(x)
i = 1
do while (i <= n)
   j = i
   do while (j < n)
      if (x(idx(j + 1)) /= x(idx(i))) exit
      j = j + 1
   end do
   do k = i, j
      r(idx(k)) = 0.5_dp*real(i + j, dp)
   end do
   i = j + 1
end do
end function rank_average

!> Spearman rank correlation matrix of the columns of x (pandas corr(method='spearman'))
function spearman_corr(x) result(c)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), allocatable :: c(:, :)
real(kind=dp), allocatable :: rk(:, :)
real(kind=dp) :: ssa, ssb, sab
integer :: n, m, i, j
n = size(x, 1)
m = size(x, 2)
allocate (rk(n, m), c(m, m))
do j = 1, m
   rk(:, j) = rank_average(x(:, j))
   rk(:, j) = rk(:, j) - sum(rk(:, j))/n
end do
do j = 1, m
   c(j, j) = 1.0_dp
   do i = 1, j - 1
      sab = sum(rk(:, i)*rk(:, j))
      ssa = sum(rk(:, i)**2)
      ssb = sum(rk(:, j)**2)
      c(i, j) = sab/sqrt(ssa*ssb)
      c(j, i) = c(i, j)
   end do
end do
end function spearman_corr

!> Kendall's tau-b of two samples (scipy.stats.kendalltau): (concordant - discordant)
!> over sqrt of the numbers of pairs untied in x and in y
real(kind=dp) function kendall_tau(x, y) result(tau)
real(kind=dp), intent(in) :: x(:), y(:)
integer(int64) :: s, nx, ny
integer :: n, i, j, sx, sy
n = size(x)
s = 0
nx = 0
ny = 0
do i = 1, n - 1
   do j = i + 1, n
      sx = int(sign(1.0_dp, x(i) - x(j)))
      if (x(i) == x(j)) sx = 0
      sy = int(sign(1.0_dp, y(i) - y(j)))
      if (y(i) == y(j)) sy = 0
      s = s + sx*sy
      if (sx /= 0) nx = nx + 1
      if (sy /= 0) ny = ny + 1
   end do
end do
if (nx == 0 .or. ny == 0) then
   tau = nan()
   return
end if
tau = real(s, dp)/sqrt(real(nx, dp))/sqrt(real(ny, dp))
tau = min(1.0_dp, max(-1.0_dp, tau))
end function kendall_tau

!> Kendall tau-b correlation matrix of the columns of x (pandas corr(method='kendall'))
function kendall_corr(x) result(c)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), allocatable :: c(:, :)
integer :: m, i, j
m = size(x, 2)
allocate (c(m, m))
do j = 1, m
   c(j, j) = 1.0_dp
   do i = 1, j - 1
      c(i, j) = kendall_tau(x(:, i), x(:, j))
      c(j, i) = c(i, j)
   end do
end do
end function kendall_corr

subroutine set_shape(self, x)
class(base_distance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
self%n_features_in = size(x, 2)
end subroutine set_shape

logical function bad_input(x, stat)
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
bad_input = .false.
if (present(stat)) stat = 0
if (.not. all(is_finite(x))) then
   call raise_error(skf_value_error, 'Input X contains NaN or infinity.', stat)
   bad_input = .true.
end if
end function bad_input

subroutine pearson_fit(self, x, stat, sample_weight)
class(pearson_distance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: sample_weight(:)
if (bad_input(x, stat)) return
call set_shape(self, x)
call corr_to_distance(pearson_corrcoef(x), self%absolute, self%power, self%codependence, &
   self%distance, stat)
end subroutine pearson_fit

subroutine kendall_fit(self, x, stat, sample_weight)
class(kendall_distance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: sample_weight(:)
if (bad_input(x, stat)) return
call set_shape(self, x)
call corr_to_distance(kendall_corr(x), self%absolute, self%power, self%codependence, &
   self%distance, stat)
end subroutine kendall_fit

subroutine spearman_fit(self, x, stat, sample_weight)
class(spearman_distance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: sample_weight(:)
if (bad_input(x, stat)) return
call set_shape(self, x)
call corr_to_distance(spearman_corr(x), self%absolute, self%power, self%codependence, &
   self%distance, stat)
end subroutine spearman_fit

!> fit the covariance estimator on returns x (or take x as the covariance when precomputed)
!> and convert its covariance to codependence and distance
subroutine covariance_distance_fit(self, x, stat, sample_weight)
class(covariance_distance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: sample_weight(:)
integer :: st
if (present(stat)) stat = 0
self%n_features_in = size(x, 2)
if (self%precomputed) then
   call cov_to_distance(x, self%absolute, self%power, self%codependence, self%distance, stat)
   return
end if
if (.not. allocated(self%covariance_estimator)) &
   allocate (self%covariance_estimator, source=gerber_covariance())
call self%covariance_estimator%fit(x, st, sample_weight=sample_weight)
if (st /= 0) then
   if (present(stat)) stat = st
   return
end if
call cov_to_distance(self%covariance_estimator%covariance, self%absolute, self%power, &
   self%codependence, self%distance, stat)
end subroutine covariance_distance_fit

!> distance correlation of two samples (Szekely 2005)
real(kind=dp) function distance_correlation_value(x, y) result(v)
real(kind=dp), intent(in) :: x(:), y(:)
real(kind=dp), allocatable :: a(:, :), b(:, :)
a = centered_distance(x)
b = centered_distance(y)
v = sqrt(sum(a*b))/sqrt(sqrt(sum(a**2))*sqrt(sum(b**2)))
end function distance_correlation_value

!> doubly centered matrix of absolute differences |x_i - x_j|
function centered_distance(x) result(a)
real(kind=dp), intent(in) :: x(:)
real(kind=dp), allocatable :: a(:, :)
real(kind=dp), allocatable :: cm(:), rm(:)
real(kind=dp) :: gm
integer :: n, i, j
n = size(x)
allocate (a(n, n), cm(n), rm(n))
do j = 1, n
   do i = 1, n
      a(i, j) = abs(x(i) - x(j))
   end do
end do
do j = 1, n
   cm(j) = sum(a(:, j))/n
end do
rm = cm   ! symmetric matrix: row means equal column means
gm = sum(cm)/n
do j = 1, n
   do i = 1, n
      a(i, j) = a(i, j) - cm(j) - rm(i) + gm
   end do
end do
end function centered_distance

subroutine dcorr_fit(self, x, stat, sample_weight)
class(distance_correlation), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: sample_weight(:)
real(kind=dp), allocatable :: a(:, :), b(:, :), ssq(:)
integer :: m, i, j
if (bad_input(x, stat)) return
call set_shape(self, x)
m = size(x, 2)
if (allocated(self%codependence)) deallocate (self%codependence)
allocate (self%codependence(m, m), ssq(m))
self%codependence = 1.0_dp
do i = 1, m
   a = centered_distance(x(:, i))
   ssq(i) = sqrt(sum(a**2))
   do j = i + 1, m
      b = centered_distance(x(:, j))
      self%codependence(i, j) = sqrt(sum(a*b))/sqrt(ssq(i)*sqrt(sum(b**2)))
      self%codependence(j, i) = self%codependence(i, j)
   end do
end do
self%distance = sqrt(min(max(1.0_dp - self%codependence, 0.0_dp), 1.0_dp))
end subroutine dcorr_fit

!> numpy.linspace(a, b, n): k*step + a with the last point set to b
pure function numpy_linspace(a, b, n) result(x)
real(kind=dp), intent(in) :: a, b
integer, intent(in) :: n
real(kind=dp) :: x(n)
real(kind=dp) :: step
integer :: k
if (n == 1) then
   x(1) = a
   return
end if
step = (b - a)/real(n - 1, dp)
do k = 1, n
   x(k) = real(k - 1, dp)*step + a
end do
x(n) = b
end function numpy_linspace

!> equal-width bin edges over [min, max] (widened by 0.5 when min = max), as numpy
function bin_edges(x, n_bins) result(edges)
real(kind=dp), intent(in) :: x(:)
integer, intent(in) :: n_bins
real(kind=dp), allocatable :: edges(:)
real(kind=dp) :: lo, hi
lo = minval(x)
hi = maxval(x)
if (lo == hi) then
   lo = lo - 0.5_dp
   hi = hi + 0.5_dp
end if
edges = numpy_linspace(lo, hi, n_bins + 1)
end function bin_edges

!> 1-based bin of v: the last bin whose left edge is <= v (the last bin is closed)
pure integer function bin_index(edges, v) result(k)
real(kind=dp), intent(in) :: edges(:), v
integer :: lo, hi, mid, nb
nb = size(edges) - 1
! number of edges <= v (searchsorted side='right')
lo = 0
hi = size(edges)
do while (lo < hi)
   mid = (lo + hi + 1)/2
   if (edges(mid) <= v) then
      lo = mid
   else
      hi = mid - 1
   end if
end do
k = min(max(lo, 1), nb)
end function bin_index

!> numpy.histogram(x, n_bins)[0]
function histogram_counts(x, n_bins) result(counts)
real(kind=dp), intent(in) :: x(:)
integer, intent(in) :: n_bins
real(kind=dp) :: counts(n_bins)
real(kind=dp), allocatable :: edges(:)
integer :: i
edges = bin_edges(x, n_bins)
counts = 0.0_dp
do i = 1, size(x)
   counts(bin_index(edges, x(i))) = counts(bin_index(edges, x(i))) + 1.0_dp
end do
end function histogram_counts

!> numpy.histogram2d(x, y, bins=n_bins)[0]
function histogram2d_counts(x, y, n_bins) result(counts)
real(kind=dp), intent(in) :: x(:), y(:)
integer, intent(in) :: n_bins
real(kind=dp) :: counts(n_bins, n_bins)
real(kind=dp), allocatable :: ex(:), ey(:)
integer :: i, a, b
ex = bin_edges(x, n_bins)
ey = bin_edges(y, n_bins)
counts = 0.0_dp
do i = 1, size(x)
   a = bin_index(ex, x(i))
   b = bin_index(ey, y(i))
   counts(a, b) = counts(a, b) + 1.0_dp
end do
end function histogram2d_counts

!> sklearn.metrics.mutual_info_score(None, None, contingency=c)
real(kind=dp) function mutual_info_score(c) result(mi)
real(kind=dp), intent(in) :: c(:, :)
real(kind=dp), allocatable :: pi(:), pj(:)
real(kind=dp) :: total, nm, term, log_outer
integer :: i, j
mi = 0.0_dp
if (size(c, 1) == 1 .or. size(c, 2) == 1) return
total = sum(c)
pi = sum(c, dim=2)
pj = sum(c, dim=1)
do i = 1, size(c, 1)
   do j = 1, size(c, 2)
      if (c(i, j) == 0.0_dp) cycle
      nm = c(i, j)/total
      log_outer = -log(pi(i)*pj(j)) + log(sum(pi)) + log(sum(pj))
      term = nm*(log(c(i, j)) - log(total)) + nm*log_outer
      if (abs(term) < epsilon(1.0_dp)) term = 0.0_dp
      mi = mi + term
   end do
end do
mi = max(mi, 0.0_dp)
end function mutual_info_score

!> scipy.stats.entropy of the (unnormalized) counts pk, natural logarithm
real(kind=dp) function entropy(pk) result(h)
real(kind=dp), intent(in) :: pk(:)
real(kind=dp) :: p
integer :: i
h = 0.0_dp
do i = 1, size(pk)
   p = pk(i)/sum(pk)
   if (p > 0.0_dp) h = h - p*log(p)
end do
end function entropy

subroutine mi_fit(self, x, stat, sample_weight)
class(mutual_information), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: sample_weight(:)
integer, allocatable :: nb(:)
real(kind=dp) :: mi, hx, hy
integer :: m, i, j, n_bins
if (bad_input(x, stat)) return
call set_shape(self, x)
m = size(x, 2)
allocate (nb(m))
if (self%n_bins > 0) then
   nb = self%n_bins
else
   select case (self%n_bins_method)
   case (nbins_freedman)
      do i = 1, m
         nb(i) = n_bins_freedman(x(:, i))
      end do
   case (nbins_knuth)
      do i = 1, m
         nb(i) = n_bins_knuth(x(:, i))
      end do
   case default
      call raise_error(skf_value_error, 'n_bins_method is not valid', stat)
      return
   end select
end if
if (allocated(self%codependence)) deallocate (self%codependence)
if (allocated(self%distance)) deallocate (self%distance)
allocate (self%codependence(m, m), self%distance(m, m))
do j = 1, m
   do i = 1, j
      n_bins = max(nb(i), nb(j))
      mi = mutual_info_score(histogram2d_counts(x(:, i), x(:, j), n_bins))
      hx = entropy(histogram_counts(x(:, i), n_bins))
      hy = entropy(histogram_counts(x(:, j), n_bins))
      if (self%normalize) then
         self%codependence(i, j) = mi/min(hx, hy)
         self%distance(i, j) = max(0.0_dp, (hx + hy - 2.0_dp*mi)/(hx + hy - mi))
      else
         self%codependence(i, j) = mi
         self%distance(i, j) = max(0.0_dp, hx + hy - 2.0_dp*mi)
      end if
      self%codependence(j, i) = self%codependence(i, j)
      self%distance(j, i) = self%distance(i, j)
   end do
end do
end subroutine mi_fit

!> rows divided by their maximum, then by their l1 (sum) or l2 norm (zero rows unchanged)
subroutine normalize_rows(a, l2)
real(kind=dp), intent(inout) :: a(:, :)
logical, intent(in) :: l2
real(kind=dp) :: s
integer :: i
do i = 1, size(a, 1)
   s = maxval(a(i, :))
   if (s > 0.0_dp) a(i, :) = a(i, :)/s
   if (l2) then
      s = sqrt(sum(a(i, :)**2))
   else
      s = sum(a(i, :))
   end if
   if (s > 0.0_dp) a(i, :) = a(i, :)/s
end do
end subroutine normalize_rows

!> fit on the graph (adjacency, asset_nodes); x is only used for the number of assets
subroutine graph_fit(self, x, stat, sample_weight)
class(graph_distance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), intent(in), optional :: sample_weight(:)
real(kind=dp), allocatable :: adj(:, :), dep(:, :), hop(:, :), sim(:, :), c(:, :), d(:, :)
logical, allocatable :: has_dep(:)
integer, allocatable :: idx(:), nodes(:)
integer :: m, i, h, k
if (present(stat)) stat = 0
if (self%max_hops < 1) then
   call raise_error(skf_value_error, 'max_hops must be a positive integer', stat)
   return
end if
if (.not. (self%decay >= 0.0_dp .and. self%decay <= 1.0_dp)) then
   call raise_error(skf_value_error, 'decay must be in [0, 1]', stat)
   return
end if
if (.not. allocated(self%adjacency) .or. .not. allocated(self%asset_nodes)) then
   call raise_error(skf_value_error, 'GraphDistance requires graphs=.', stat)
   return
end if
m = size(x, 2)
self%n_features_in = m
if (size(self%asset_nodes) /= m) then
   call raise_error(skf_value_error, 'asset_nodes must have one node per asset', stat)
   return
end if
if (any(self%adjacency < 0.0_dp)) then
   call raise_error(skf_value_error, &
      'GraphDistance requires non-negative weights throughout the graph.', stat)
   return
end if
allocate (has_dep(m))
has_dep = .false.
do i = 1, m
   if (self%asset_nodes(i) > 0) has_dep(i) = any(self%adjacency(self%asset_nodes(i), :) > 0.0_dp)
end do
if (allocated(self%codependence)) deallocate (self%codependence)
if (allocated(self%distance)) deallocate (self%distance)
allocate (self%codependence(m, m), self%distance(m, m))
self%codependence = nan()
self%distance = nan()
if (.not. any(has_dep)) return
idx = pack([(i, i=1, m)], has_dep)
nodes = self%asset_nodes(idx)
if (self%max_hops == 1 .or. self%decay == 0.0_dp) then
   dep = self%adjacency(nodes, :)
else
   adj = self%adjacency
   if (self%normalize_adjacency) call normalize_rows(adj, .false.)
   dep = adj(nodes, :)
   hop = dep
   do h = 2, self%max_hops
      hop = matmul(hop, adj)
      hop = hop*self%decay
      dep = dep + hop
      if (.not. all(is_finite(dep))) then
         call raise_error(skf_value_error, 'Graph propagation overflowed. Reduce weights, '// &
            'max_hops or decay, or enable normalize_adjacency.', stat)
         return
      end if
   end do
end if
call normalize_rows(dep, .true.)
sim = matmul(dep, transpose(dep))
sim = min(max(sim, 0.0_dp), 1.0_dp)
do k = 1, size(sim, 1)
   sim(k, k) = 1.0_dp
end do
call corr_to_distance(sim, .true., 1.0_dp, c, d, stat)
self%codependence(idx, idx) = c
self%distance(idx, idx) = d
end subroutine graph_fit

end module skf_distance

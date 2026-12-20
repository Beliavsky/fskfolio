!> Translation of skfolio/seriation (_base.py, _hierarchical.py, _spectral.py): estimators
!> ordering the assets of a distance matrix so that similar assets are adjacent.
!> fit takes a distance matrix x(n_assets, n_assets); assets with a NaN diagonal entry are
!> not investable and are left out of the ordering. ordering holds 1-based asset indices
!> (skfolio's 0-based ordering_ plus one).
module skf_seriation
use skf_kinds, only: dp, nan, is_nan, is_finite, raise_error, skf_value_error
use skf_linalg, only: eigh
use skf_linalg_extra, only: argsort
use skf_stats, only: assert_is_distance, failed
use skf_cluster, only: hierarchical_clustering, optimal_leaf_ordering, leaves_list
implicit none
private
public :: base_seriation, hierarchical_seriation, spectral_seriation, validate_distance

!> base type of the seriation estimators (skfolio BaseSeriation)
type, abstract :: base_seriation
   integer, allocatable :: ordering(:)       !< 1-based asset indices, investable assets only
   logical, allocatable :: investable_mask(:)
   integer :: n_features_in = 0
contains
   procedure(seriation_fit), deferred :: fit
   procedure :: has_partial_fit => bs_has_partial_fit
   procedure :: partial_fit => bs_partial_fit
end type base_seriation

abstract interface
   subroutine seriation_fit(self, x, stat)
      import :: base_seriation, dp
      class(base_seriation), intent(inout) :: self
      real(kind=dp), intent(in) :: x(:, :)
      integer, intent(out), optional :: stat
   end subroutine seriation_fit
end interface

!> ordering by the leaves of a hierarchical clustering (optionally with optimal leaf ordering)
type, extends(base_seriation) :: hierarchical_seriation
   !> clustering estimator (default HierarchicalClustering()); refitted on each fit
   type(hierarchical_clustering), allocatable :: hierarchical_clustering_estimator
   logical :: optimal_ordering = .true.
   ! fitted
   real(kind=dp), allocatable :: ordered_linkage_matrix(:, :)
   logical :: has_clustering = .false.   !< false when fewer than two investable assets
contains
   procedure :: fit => hs_fit
end type hierarchical_seriation

!> ordering by the leading eigenvector of the Laplacian of the squared scaled distances
type, extends(base_seriation) :: spectral_seriation
   real(kind=dp), allocatable :: coordinates(:)
   integer :: eigenvalue_multiplicity = 0
   real(kind=dp) :: spectral_gap = 0.0_dp
contains
   procedure :: fit => ss_fit
   procedure :: partial_fit => ss_partial_fit
   procedure :: has_partial_fit => ss_has_partial_fit
end type spectral_seriation

contains

logical function bs_has_partial_fit(self) result(r)
class(base_seriation), intent(in) :: self
r = .false.
end function bs_has_partial_fit

logical function ss_has_partial_fit(self) result(r)
class(spectral_seriation), intent(in) :: self
r = .true.
end function ss_has_partial_fit

!> default partial_fit: a fit
subroutine bs_partial_fit(self, x, stat)
class(base_seriation), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
call self%fit(x, stat)
end subroutine bs_partial_fit

!> skfolio BaseSeriation._validate_distance: the symmetrized nonnegative distance block of
!> the available assets (finite diagonal) and the availability mask
subroutine validate_distance(x, distance, mask, stat)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), allocatable, intent(out) :: distance(:, :)
logical, allocatable, intent(out) :: mask(:)
integer, intent(out), optional :: stat
integer, allocatable :: idx(:)
integer :: n, i
if (present(stat)) stat = 0
n = size(x, 1)
if (size(x, 2) /= n) then
   call raise_error(skf_value_error, 'The matrix must be square', stat)
   return
end if
allocate (mask(n))
do i = 1, n
   mask(i) = .not. is_nan(x(i, i))
end do
idx = pack([(i, i=1, n)], mask)
distance = x(idx, idx)
if (any(is_nan(distance))) then
   call raise_error(skf_value_error, &
      'The matrix contains missing values between available assets.', stat)
   return
end if
if (.not. all(is_finite(distance))) then
   call raise_error(skf_value_error, 'Input contains infinity.', stat)
   return
end if
call assert_is_distance(distance, stat)
if (failed(stat)) return
if (any(distance < -1.0e-8_dp)) then
   call raise_error(skf_value_error, 'Distances must be nonnegative.', stat)
   return
end if
distance = max(distance/2 + transpose(distance)/2, 0.0_dp)
do i = 1, size(distance, 1)
   distance(i, i) = 0.0_dp
end do
end subroutine validate_distance

subroutine hs_fit(self, x, stat)
class(hierarchical_seriation), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: distance(:, :), z(:, :)
logical, allocatable :: mask(:)
integer, allocatable :: indices(:)
integer :: i
call validate_distance(x, distance, mask, stat)
if (failed(stat)) return
self%n_features_in = size(x, 1)
indices = pack([(i, i=1, size(mask))], mask)
allocate (z(0, 4))
self%has_clustering = .false.
self%ordering = indices
if (size(indices) > 1) then
   if (.not. allocated(self%hierarchical_clustering_estimator)) &
      allocate (self%hierarchical_clustering_estimator)
   call self%hierarchical_clustering_estimator%fit(distance, stat)
   if (failed(stat)) return
   z = self%hierarchical_clustering_estimator%linkage_matrix
   if (self%optimal_ordering) z = optimal_leaf_ordering(z, &
      self%hierarchical_clustering_estimator%condensed_distance)
   self%ordering = indices(leaves_list(z) + 1)
   self%has_clustering = .true.
end if
self%ordered_linkage_matrix = z
self%investable_mask = mask
end subroutine hs_fit

subroutine ss_fit(self, x, stat)
class(spectral_seriation), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
if (allocated(self%ordering)) deallocate (self%ordering)
call ss_partial_fit(self, x, stat)
end subroutine ss_fit

!> scipy.linalg.helmert(n, full=False): the (n-1, n) Helmert contrasts
function helmert(n) result(h)
integer, intent(in) :: n
real(kind=dp), allocatable :: h(:, :)
integer :: i
allocate (h(n - 1, n))
h = 0.0_dp
do i = 2, n
   h(i - 1, 1:i - 1) = 1.0_dp
   h(i - 1, i) = -real(i - 1, dp)
   h(i - 1, :) = h(i - 1, :)/sqrt(real(i*(i - 1), dp))
end do
end function helmert

!> update: the coordinates are aligned with the previous ones (if any) on the leading
!> eigenspace, and ties are broken by the previous ordering
subroutine ss_partial_fit(self, x, stat)
class(spectral_seriation), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: distance(:, :), lap(:, :), w(:), v(:, :), space(:, :), &
   coord(:), prev(:), mag(:), pdiag(:), vec(:)
logical, allocatable :: mask(:), selected(:), overlap(:)
integer, allocatable :: indices(:), order(:)
logical :: first_call
real(kind=dp) :: eps, tol, scale, rnorm, pnorm
integer :: n, ni, i, mult, anchor
first_call = .not. allocated(self%ordering)
call validate_distance(x, distance, mask, stat)
if (failed(stat)) return
n = size(x, 1)
if (.not. first_call .and. n /= self%n_features_in) then
   call raise_error(skf_value_error, 'X has a different number of assets than during fit', stat)
   return
end if
self%n_features_in = n
indices = pack([(i, i=1, n)], mask)
ni = size(indices)
allocate (vec(n))
vec = nan()
order = [(i, i=1, ni)]
mult = 0
self%spectral_gap = nan()
if (ni == 1) then
   vec(indices) = 0.0_dp
else if (ni > 1) then
   eps = epsilon(1.0_dp)
   tol = 64.0_dp*eps*ni
   scale = maxval(distance)
   if (scale > 0.0_dp) then
      lap = (distance/scale)**2
      lap = -lap
      do i = 1, ni
         lap(i, i) = 0.0_dp
         lap(i, i) = -sum(lap(i, :))
      end do
      allocate (w(ni), v(ni, ni))
      call eigh(lap, w, v)
      selected = w(ni) - w <= tol*abs(w(ni))
      space = v(:, pack([(i, i=1, ni)], selected))
      if (ni > 2) then
         if (selected(ni - 1)) then
            self%spectral_gap = 0.0_dp
         else
            self%spectral_gap = (w(ni) - w(ni - 1))/w(ni)
         end if
      end if
   else
      space = transpose(helmert(ni))
   end if
   mult = size(space, 2)
   allocate (coord(ni))
   coord = 0.0_dp
   if (.not. first_call) then
      prev = self%coordinates(indices)
      overlap = is_finite(prev)
      if (any(overlap)) then
         where (overlap) coord = prev - sum(prev, mask=overlap)/count(overlap)
         rnorm = norm2(coord)
         if (rnorm > 0.0_dp) coord = matmul(space, matmul(transpose(space), coord/rnorm))
      end if
   end if
   pnorm = norm2(coord)
   if (pnorm >= sqrt(eps)) then
      coord = coord/pnorm
   else if (mult == 1) then
      coord = space(:, 1)
      mag = abs(coord)
      anchor = findloc(maxval(mag) - mag <= tol, .true., dim=1)
      if (coord(anchor) < 0.0_dp) coord = -coord
   else
      pdiag = sum(space**2, dim=2)
      anchor = findloc(maxval(pdiag) - pdiag <= tol, .true., dim=1)
      coord = matmul(space, space(anchor, :))
      coord = coord/norm2(coord)
   end if
   order = order_coordinates(coord, indices, first_call, tol)
   vec(indices) = coord
end if
self%eigenvalue_multiplicity = mult
self%investable_mask = mask
if (ni > 0) then
   self%ordering = indices(order)
else
   allocate (self%ordering(0))
end if
self%coordinates = vec
contains
function order_coordinates(c, idx, first, tolerance) result(ord)
real(kind=dp), intent(in) :: c(:)
integer, intent(in) :: idx(:)
logical, intent(in) :: first
real(kind=dp), intent(in) :: tolerance
integer, allocatable :: ord(:)
real(kind=dp), allocatable :: ranks(:)
integer, allocatable :: grp(:)
integer :: k, st, en, pos, np
np = size(idx)
allocate (ranks(np))
ranks = [(real(k - 1, dp), k=1, np)]
if (.not. first) then
   do k = 1, np
      pos = findloc(self%ordering, idx(k), dim=1)
      if (pos > 0) then
         ranks(k) = real(pos - 1, dp)
      else
         ranks(k) = real(size(self%ordering) + k - 1, dp)
      end if
   end do
end if
ord = argsort(c)
st = 1
do while (st <= np)
   en = st + 1
   do while (en <= np)
      if (c(ord(en)) - c(ord(st)) > tolerance) exit
      en = en + 1
   end do
   grp = ord(st:en - 1)
   ord(st:en - 1) = grp(argsort(ranks(grp)))
   st = en
end do
end function order_coordinates
end subroutine ss_partial_fit

end module skf_seriation

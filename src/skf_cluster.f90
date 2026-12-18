!> Translation of skfolio/cluster/_hierarchical.py (HierarchicalClustering, LinkageMethod)
!> with the parts of scipy.cluster.hierarchy it uses: linkage (single, complete, average,
!> weighted, centroid, median, ward), fcluster(criterion='maxclust'), leaves_list,
!> optimal_leaf_ordering and squareform.
!> The linkage matrix follows scipy's convention (0-based cluster ids, rows sorted by
!> distance, the smaller id first, new clusters numbered n, n+1, ... in row order); cluster
!> labels are 0-based as in skfolio. The agglomeration repeatedly merges the closest pair
!> of clusters with scipy's Lance-Williams update formulas, keeping each merged cluster in the
!> slot of its higher-indexed member as scipy's nn_chain/fast_linkage do, then sorts the
!> merges by distance and relabels them (scipy's label step); this gives scipy's linkage for
!> all methods (up to ties in distances).
!> The optimal leaf ordering (Bar-Joseph et al. 2001) is adapted from SciFort's
!> cluster_hierarchy.f90 (c:\fortran\public_domain\github\scifort, MIT).
module skf_cluster
use skf_kinds, only: dp, is_finite, raise_error, skf_value_error
use skf_linalg_extra, only: argsort
use skf_stats, only: assert_is_distance, compute_optimal_n_clusters, failed
implicit none
private
public :: hierarchical_clustering, linkage, fcluster_maxclust, leaves_list, &
   optimal_leaf_ordering, squareform, cluster_leaves, linkage_method_name
public :: linkage_single, linkage_complete, linkage_average, linkage_weighted, &
   linkage_centroid, linkage_median, linkage_ward

! LinkageMethod
integer, parameter :: linkage_single = 1, linkage_complete = 2, linkage_average = 3, &
   linkage_weighted = 4, linkage_centroid = 5, linkage_median = 6, linkage_ward = 7

!> hierarchical clustering of a distance matrix (skfolio HierarchicalClustering)
type :: hierarchical_clustering
   integer :: max_clusters = 0                 !< 0 (None): optimal number of clusters
   integer :: linkage_method = linkage_ward
   ! fitted attributes
   integer :: n_clusters = 0
   integer, allocatable :: labels(:)           !< 0-based cluster label of each asset
   real(kind=dp), allocatable :: linkage_matrix(:, :) !< scipy linkage matrix (n-1, 4)
   real(kind=dp), allocatable :: condensed_distance(:)
   integer :: n_features_in = 0
contains
   procedure :: fit => hc_fit
end type hierarchical_clustering

type :: ordering_state
   integer, allocatable :: leaves(:)
   real(kind=dp), allocatable :: cost(:, :)
   integer, allocatable :: bridge_left(:, :), bridge_right(:, :)
end type ordering_state

contains

function linkage_method_name(method) result(s)
integer, intent(in) :: method
character(len=:), allocatable :: s
select case (method)
case (linkage_single); s = 'single'
case (linkage_complete); s = 'complete'
case (linkage_average); s = 'average'
case (linkage_weighted); s = 'weighted'
case (linkage_centroid); s = 'centroid'
case (linkage_median); s = 'median'
case (linkage_ward); s = 'ward'
case default; s = 'unknown'
end select
end function linkage_method_name

!> scipy.spatial.distance.squareform(x, checks=False): the upper triangle row by row
function squareform(x) result(y)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), allocatable :: y(:)
integer :: n, i, j, k
n = size(x, 1)
allocate (y(n*(n - 1)/2))
k = 0
do i = 1, n - 1
   do j = i + 1, n
      k = k + 1
      y(k) = x(i, j)
   end do
end do
end function squareform

!> scipy's Lance-Williams distance update between the merge of x and y (sizes nx, ny,
!> distance dxy) and cluster i (size ni), from dxi and dyi
pure real(kind=dp) function lw_update(method, dxi, dyi, dxy, nx, ny, ni) result(d)
integer, intent(in) :: method
real(kind=dp), intent(in) :: dxi, dyi, dxy, nx, ny, ni
real(kind=dp) :: t
select case (method)
case (linkage_single)
   d = min(dxi, dyi)
case (linkage_complete)
   d = max(dxi, dyi)
case (linkage_average)
   d = (nx*dxi + ny*dyi)/(nx + ny)
case (linkage_weighted)
   d = 0.5_dp*(dxi + dyi)
case (linkage_centroid)
   d = sqrt((((nx*dxi*dxi) + (ny*dyi*dyi)) - (nx*ny*dxy*dxy)/(nx + ny))/(nx + ny))
case (linkage_median)
   d = sqrt(0.5_dp*(dxi*dxi + dyi*dyi) - 0.25_dp*dxy*dxy)
case default ! ward
   t = 1.0_dp/(nx + ny + ni)
   d = sqrt((ni + nx)*t*dxi*dxi + (ni + ny)*t*dyi*dyi - ni*t*dxy*dxy)
end select
end function lw_update

!> scipy.cluster.hierarchy.linkage(y, method, optimal_ordering) of a condensed distance y
function linkage(y, method, optimal_ordering, stat) result(z)
real(kind=dp), intent(in) :: y(:)
integer, intent(in), optional :: method
logical, intent(in), optional :: optimal_ordering
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: z(:, :)
real(kind=dp), allocatable :: d(:, :), zs(:, :)
real(kind=dp), allocatable :: sz(:)
logical, allocatable :: active(:)
integer, allocatable :: order(:), parent(:), slot_id(:)
integer :: n, m, meth, i, j, k, a, b, step, ra, rb
real(kind=dp) :: best
if (present(stat)) stat = 0
meth = linkage_single
if (present(method)) meth = method
m = size(y)
n = nint((1.0_dp + sqrt(1.0_dp + 8.0_dp*m))/2.0_dp)
if (n*(n - 1)/2 /= m .or. n < 2) then
   call raise_error(skf_value_error, 'The condensed distance matrix has an invalid size', stat)
   allocate (z(0, 4))
   return
end if
if (.not. all(is_finite(y))) then
   call raise_error(skf_value_error, 'The condensed distance matrix must contain only '// &
      'finite values.', stat)
   allocate (z(0, 4))
   return
end if
allocate (d(n, n), sz(n), active(n), zs(n - 1, 4))
d = 0.0_dp
k = 0
do i = 1, n - 1
   do j = i + 1, n
      k = k + 1
      d(i, j) = y(k)
      d(j, i) = y(k)
   end do
end do
sz = 1.0_dp
active = .true.
do step = 1, n - 1
   best = huge(1.0_dp)
   a = 0
   b = 0
   do i = 1, n - 1
      if (.not. active(i)) cycle
      do j = i + 1, n
         if (.not. active(j)) cycle
         if (a == 0 .or. d(i, j) < best) then
            best = d(i, j)
            a = i
            b = j
         end if
      end do
   end do
   ! merged cluster stored in slot b (a < b), as scipy
   zs(step, :) = [real(a - 1, dp), real(b - 1, dp), best, sz(a) + sz(b)]
   do i = 1, n
      if (.not. active(i) .or. i == a .or. i == b) cycle
      d(i, b) = lw_update(meth, d(a, i), d(b, i), best, sz(a), sz(b), sz(i))
      d(b, i) = d(i, b)
   end do
   sz(b) = sz(a) + sz(b)
   active(a) = .false.
end do
! sort by distance (stable) and relabel with a union-find on slots (scipy label())
order = argsort(zs(:, 3))
zs = zs(order, :)
allocate (z(n - 1, 4), parent(2*n - 1), slot_id(n))
parent = [(i, i=1, 2*n - 1)]
do i = 1, n
   slot_id(i) = i
end do
sz = 1.0_dp
do step = 1, n - 1
   ra = find_root(parent, nint(zs(step, 1)) + 1)
   rb = find_root(parent, nint(zs(step, 2)) + 1)
   z(step, 1) = real(min(ra, rb) - 1, dp)
   z(step, 2) = real(max(ra, rb) - 1, dp)
   z(step, 3) = zs(step, 3)
   z(step, 4) = cluster_size(z, n, ra) + cluster_size(z, n, rb)
   parent(ra) = n + step
   parent(rb) = n + step
end do
if (present(optimal_ordering)) then
   if (optimal_ordering) z = optimal_leaf_ordering(z, y)
end if
end function linkage

!> number of leaves of the 1-based node id (leaves 1..n, merges n+1..)
real(kind=dp) function cluster_size(z, n, id) result(s)
real(kind=dp), intent(in) :: z(:, :)
integer, intent(in) :: n, id
if (id <= n) then
   s = 1.0_dp
else
   s = z(id - n, 4)
end if
end function cluster_size

integer function find_root(parent, x) result(r)
integer, intent(inout) :: parent(:)
integer, intent(in) :: x
integer :: p, nxt
r = x
do while (parent(r) /= r)
   r = parent(r)
end do
p = x
do while (parent(p) /= r)
   nxt = parent(p)
   parent(p) = r
   p = nxt
end do
end function find_root

!> scipy.cluster.hierarchy.leaves_list: the 0-based leaves in dendrogram order
function leaves_list(z) result(leaves)
real(kind=dp), intent(in) :: z(:, :)
integer, allocatable :: leaves(:)
leaves = cluster_leaves(z, 2*(size(z, 1) + 1) - 2)
end function leaves_list

!> 0-based leaves (left to right) of the 0-based node id of the linkage z
function cluster_leaves(z, node) result(leaves)
real(kind=dp), intent(in) :: z(:, :)
integer, intent(in) :: node
integer, allocatable :: leaves(:)
integer, allocatable :: stack(:)
integer :: n, top, nd, pos
n = size(z, 1) + 1
if (node < n) then
   leaves = [node]
   return
end if
allocate (leaves(nint(z(node - n + 1, 4))), stack(2*n))
top = 1
stack(1) = node
pos = 0
do while (top > 0)
   nd = stack(top)
   top = top - 1
   if (nd < n) then
      pos = pos + 1
      leaves(pos) = nd
   else
      top = top + 1
      stack(top) = nint(z(nd - n + 1, 2))
      top = top + 1
      stack(top) = nint(z(nd - n + 1, 1))
   end if
end do
end function cluster_leaves

!> scipy.cluster.hierarchy.fcluster(z, t=max_clusters, criterion='maxclust'): 1-based flat
!> cluster labels, numbered as scipy's cluster_monocrit traversal does
function fcluster_maxclust(z, max_clusters) result(labels)
real(kind=dp), intent(in) :: z(:, :)
integer, intent(in) :: max_clusters
integer, allocatable :: labels(:)
real(kind=dp), allocatable :: md(:), sorted(:)
real(kind=dp) :: thresh
integer :: n, k, i, a, b
n = size(z, 1) + 1
allocate (labels(n))
if (max_clusters >= n) then
   labels = [(i, i=1, n)]
   return
end if
allocate (md(n - 1))
do k = 1, n - 1
   a = nint(z(k, 1))
   b = nint(z(k, 2))
   md(k) = z(k, 3)
   if (a >= n) md(k) = max(md(k), md(a - n + 1))
   if (b >= n) md(k) = max(md(k), md(b - n + 1))
end do
sorted = md(argsort(md))
thresh = sorted(n - 1)
do k = 1, n - 1
   if (n - count(md <= sorted(k)) <= max_clusters) then
      thresh = sorted(k)
      exit
   end if
end do
call cluster_monocrit(z, md, thresh, labels)
end function fcluster_maxclust

!> scipy's cluster_monocrit: flat clusters of the nodes with md <= cutoff (post-order
!> traversal of the merges, leaf children labelled when their parent is completed)
subroutine cluster_monocrit(z, md, cutoff, t)
real(kind=dp), intent(in) :: z(:, :), md(:), cutoff
integer, intent(out) :: t(:)
integer, allocatable :: curr(:)
logical, allocatable :: visited(:)
integer :: n, k, root, lc, rc, nc, leader
n = size(z, 1) + 1
allocate (curr(n), visited(2*n - 1))
visited = .false.
nc = 0
leader = -1
k = 1
curr(1) = 2*n - 2
do while (k >= 1)
   root = curr(k) - n + 1
   lc = nint(z(root, 1))
   rc = nint(z(root, 2))
   if (leader == -1 .and. md(root) <= cutoff) then
      leader = root
      nc = nc + 1
   end if
   if (lc >= n) then
      if (.not. visited(lc + 1)) then
         visited(lc + 1) = .true.
         k = k + 1
         curr(k) = lc
         cycle
      end if
   end if
   if (rc >= n) then
      if (.not. visited(rc + 1)) then
         visited(rc + 1) = .true.
         k = k + 1
         curr(k) = rc
         cycle
      end if
   end if
   if (lc < n) then
      if (leader == -1) nc = nc + 1
      t(lc + 1) = nc
   end if
   if (rc < n) then
      if (leader == -1) nc = nc + 1
      t(rc + 1) = nc
   end if
   if (leader == root) leader = -1
   k = k - 1
end do
end subroutine cluster_monocrit

!> scipy.cluster.hierarchy.optimal_leaf_ordering(z, y): z with children swapped so that the
!> sum of the distances between adjacent leaves is minimal
function optimal_leaf_ordering(z, y) result(ordered)
real(kind=dp), intent(in) :: z(:, :)
real(kind=dp), intent(in) :: y(:)
real(kind=dp), allocatable :: ordered(:, :)
real(kind=dp), allocatable :: dist(:, :)
type(ordering_state), allocatable :: state(:)
integer :: n, m, k, a, b, sa, sb, np, i, j, p, q, best_k, best_l, best_p, best_q
real(kind=dp) :: candidate, best, best_total
n = size(z, 1) + 1
allocate (dist(n, n), state(2*n - 1))
dist = 0.0_dp
m = 0
do i = 1, n - 1
   do j = i + 1, n
      m = m + 1
      dist(i, j) = y(m)
      dist(j, i) = y(m)
   end do
end do
do i = 1, n
   state(i)%leaves = [i]
   allocate (state(i)%cost(1, 1))
   state(i)%cost(1, 1) = 0.0_dp
end do
do k = 1, n - 1
   a = nint(z(k, 1)) + 1
   b = nint(z(k, 2)) + 1
   sa = size(state(a)%leaves)
   sb = size(state(b)%leaves)
   np = sa + sb
   state(n + k)%leaves = [state(a)%leaves, state(b)%leaves]
   allocate (state(n + k)%cost(np, np), state(n + k)%bridge_left(sa, sb), &
      state(n + k)%bridge_right(sa, sb))
   state(n + k)%cost = huge(1.0_dp)
   do i = 1, sa
      do j = 1, sb
         best = huge(1.0_dp)
         best_k = 0
         best_l = 0
         do p = 1, sa
            if (state(a)%cost(i, p) == huge(1.0_dp)) cycle
            do q = 1, sb
               if (state(b)%cost(q, j) == huge(1.0_dp)) cycle
               candidate = state(a)%cost(i, p) + &
                  dist(state(a)%leaves(p), state(b)%leaves(q)) + state(b)%cost(q, j)
               if (candidate < best) then
                  best = candidate
                  best_k = p
                  best_l = q
               end if
            end do
         end do
         state(n + k)%cost(i, sa + j) = best
         state(n + k)%cost(sa + j, i) = best
         state(n + k)%bridge_left(i, j) = state(a)%leaves(best_k)
         state(n + k)%bridge_right(i, j) = state(b)%leaves(best_l)
      end do
   end do
   deallocate (state(a)%cost, state(b)%cost)
end do
best_total = huge(1.0_dp)
best_p = 0
best_q = 0
do i = 1, n
   do j = 1, n
      if (state(2*n - 1)%cost(i, j) < best_total) then
         best_total = state(2*n - 1)%cost(i, j)
         best_p = i
         best_q = j
      end if
   end do
end do
ordered = z
call orient_tree(ordered, state, 2*n - 1, state(2*n - 1)%leaves(best_p), &
   state(2*n - 1)%leaves(best_q), n)
end function optimal_leaf_ordering

!> trace back the optimal ordering, swapping the children of the merges (1-based node ids)
recursive subroutine orient_tree(z, state, node, first, last, n)
real(kind=dp), intent(inout) :: z(:, :)
type(ordering_state), intent(in) :: state(:)
integer, intent(in) :: node, first, last, n
integer :: a, b, sa, i, j, left_end, right_start
real(kind=dp) :: tmp
if (node <= n) return
a = nint(z(node - n, 1)) + 1
b = nint(z(node - n, 2)) + 1
sa = size(state(a)%leaves)
i = findloc(state(node)%leaves, first, dim=1)
j = findloc(state(node)%leaves, last, dim=1)
if (i <= sa) then
   left_end = state(node)%bridge_left(i, j - sa)
   right_start = state(node)%bridge_right(i, j - sa)
   call orient_tree(z, state, a, first, left_end, n)
   call orient_tree(z, state, b, right_start, last, n)
else
   left_end = state(node)%bridge_left(j, i - sa)
   right_start = state(node)%bridge_right(j, i - sa)
   tmp = z(node - n, 1)
   z(node - n, 1) = z(node - n, 2)
   z(node - n, 2) = tmp
   call orient_tree(z, state, b, first, right_start, n)
   call orient_tree(z, state, a, left_end, last, n)
end if
end subroutine orient_tree

!> fit on a distance matrix x(n_assets, n_assets)
subroutine hc_fit(self, x, stat)
class(hierarchical_clustering), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
integer :: max_clusters
if (present(stat)) stat = 0
if (.not. all(is_finite(x))) then
   call raise_error(skf_value_error, 'Input X contains NaN or infinity.', stat)
   return
end if
call assert_is_distance(x, stat)
if (failed(stat)) return
self%n_features_in = size(x, 1)
self%condensed_distance = squareform(x)
self%linkage_matrix = linkage(self%condensed_distance, self%linkage_method, stat=stat)
if (failed(stat)) return
max_clusters = self%max_clusters
if (max_clusters <= 0) max_clusters = compute_optimal_n_clusters(x, self%linkage_matrix)
self%labels = fcluster_maxclust(self%linkage_matrix, max_clusters) - 1
self%n_clusters = maxval(self%labels) + 1
end subroutine hc_fit

end module skf_cluster

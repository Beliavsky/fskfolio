!> Regular vine copula.
!> Translation of skfolio/distribution/multivariate/_vine_copula.py and _utils.py.
!>
!> The vine is a sequence of trees. Tree 1 has one root node per asset; the nodes of tree
!> l + 1 are the edges of tree l (node k of tree l + 1 is edge k of tree l). Each tree is the
!> maximum spanning tree of the absolute dependence (Kendall's tau by default) between eligible
!> node pairs, with central assets favoured; each edge carries the bivariate copula selected
!> by select_bivariate_copula. Node values (the h-function transforms u and v) are computed
!> lazily and cached, as skfolio's ChildNode properties do.
!>
!> Differences from skfolio: n_jobs is ignored; the mutual-information dependence uses a fixed
!> tie-breaking noise (scikit-learn draws it at random); plotting is not translated.
module skf_vine_copula
use skf_kinds, only: dp, nan, pos_inf, neg_inf, is_nan, raise_error, skf_value_error, &
   skf_warn, fixed
use skf_special, only: kendall_tau, digamma, log1p
use skf_random, only: random_generator, check_random_state
use skf_distribution_base, only: base_multivariate_dist, base_univariate_dist, &
   base_bivariate_copula, univariate_holder, copula_holder, conditioning_item, &
   conditioning_value, conditioning_bounds, conditioning_array, selection_criterion_aic, &
   uniform_marginal_epsilon
use skf_univariate, only: select_univariate_dist, default_univariate_candidates
use skf_copula, only: select_bivariate_copula, default_copula_candidates
implicit none
private
public :: vine_copula, vine_tree, vine_edge, vine_node, dependence_kendall_tau, &
   dependence_mutual_information, dependence_wasserstein_distance, mutual_information, &
   wasserstein_distance

!> DependenceMethod
integer, parameter :: dependence_kendall_tau = 1
integer, parameter :: dependence_mutual_information = 2
integer, parameter :: dependence_wasserstein_distance = 3

real(kind=dp), parameter :: uniform_sample_epsilon = 1.0e-14_dp

!> an edge of a tree: nodes node1 < node2 of the tree, conditioned pair (asset indices, 1-based)
!> given the conditioning set, and the fitted copula
type :: vine_edge
   integer :: node1 = 0, node2 = 0
   integer :: conditioned(2) = 0
   integer, allocatable :: conditioning(:)
   real(kind=dp) :: dependence = 0.0_dp
   logical :: weakly_central = .false.
   logical :: strongly_central = .false.
   class(base_bivariate_copula), allocatable :: copula
end type vine_edge

!> a node: a root node (asset ref) in tree 1, otherwise the edge ref of the previous tree
type :: vine_node
   integer :: ref = 0
   logical :: central = .false.
   integer, allocatable :: edges(:)   !< edges of the node's tree attached to it
   real(kind=dp), allocatable :: pseudo_values(:), u(:), v(:)
end type vine_node

type :: vine_tree
   integer :: level = 0
   type(vine_node), allocatable :: nodes(:)
   type(vine_edge), allocatable :: edges(:)
end type vine_tree

!> VineCopula
type, extends(base_multivariate_dist) :: vine_copula
   ! parameters
   logical :: fit_marginals = .true.
   type(univariate_holder), allocatable :: marginal_candidates(:)  !< default Gaussian, t, JSU
   type(copula_holder), allocatable :: copula_candidates(:)        !< default 5 families
   integer :: max_depth = 4                    !< <= 0 means None (full vine)
   logical, allocatable :: log_transform(:)    !< one flag per asset, or one for all
   integer, allocatable :: central_assets(:)   !< asset indices (1-based)
   integer :: dependence_method = dependence_kendall_tau
   integer :: selection_criterion = selection_criterion_aic
   real(kind=dp) :: independence_level = 0.05_dp
   integer :: n_jobs = 1                       !< ignored
   ! fitted attributes
   type(vine_tree), allocatable :: trees(:)    !< trees(1:depth) plus the nodes of the last edges
   type(univariate_holder), allocatable :: marginal_distributions(:)
   logical, allocatable :: central_assets_set(:)   !< central_assets_
   logical, allocatable :: log_transform_flags(:)  !< _log_transform
   integer :: n_trees = 0
contains
   procedure :: fit => vine_fit
   procedure :: score_samples => vine_score_samples
   procedure :: sample => vine_sample
   procedure :: n_params => vine_n_params
   procedure :: fitted_repr => vine_repr
   procedure :: display_vine => vine_display
   procedure :: clear_cache => vine_clear_cache
   procedure :: sampling_order => vine_sampling_order
   procedure :: get_x => vine_get_x
   procedure, private :: node_u, node_v, set_edges_from_mst, edge_dependence
end type vine_copula

contains

! ================================================================ dependence measures

!> 1-Wasserstein distance between the empirical distributions of a and b
!> (scipy.stats.wasserstein_distance)
function wasserstein_distance(a, b) result(d)
real(kind=dp), intent(in) :: a(:), b(:)
real(kind=dp) :: d
real(kind=dp), allocatable :: sa(:), sb(:), all(:)
integer :: i, ia, ib, na, nb
sa = sorted(a)
sb = sorted(b)
all = sorted([a, b])
na = size(a)
nb = size(b)
d = 0.0_dp
ia = 0
ib = 0
do i = 1, size(all) - 1
   do while (ia < na)
      if (sa(ia + 1) > all(i)) exit
      ia = ia + 1
   end do
   do while (ib < nb)
      if (sb(ib + 1) > all(i)) exit
      ib = ib + 1
   end do
   d = d + abs(real(ia, dp)/na - real(ib, dp)/nb)*(all(i + 1) - all(i))
end do
end function wasserstein_distance

!> ascending copy (merge sort)
function sorted(v) result(s)
real(kind=dp), intent(in) :: v(:)
real(kind=dp), allocatable :: s(:)
real(kind=dp), allocatable :: w(:)
s = v
allocate (w(size(v)))
call msort(1, size(v))
contains
   recursive subroutine msort(lo, hi)
   integer, intent(in) :: lo, hi
   integer :: mid, i, j, k
   if (hi <= lo) return
   mid = (lo + hi)/2
   call msort(lo, mid)
   call msort(mid + 1, hi)
   i = lo
   j = mid + 1
   k = lo
   do while (i <= mid .and. j <= hi)
      if (s(j) < s(i)) then
         w(k) = s(j)
         j = j + 1
      else
         w(k) = s(i)
         i = i + 1
      end if
      k = k + 1
   end do
   w(k:k + mid - i) = s(i:mid)
   k = k + mid - i + 1
   w(k:hi) = s(j:hi)
   s(lo:hi) = w(lo:hi)
   end subroutine msort
end function sorted

!> mutual information of two continuous variables by the Kraskov et al. k-nearest-neighbour
!> estimator with k = 3 (sklearn.feature_selection.mutual_info_regression): both variables are
!> scaled by their standard deviation and perturbed by a 1e-10 relative noise (from a fixed
!> seed, to break ties)
function mutual_information(a, b, n_neighbors) result(mi)
real(kind=dp), intent(in) :: a(:), b(:)
integer, intent(in), optional :: n_neighbors
real(kind=dp) :: mi
real(kind=dp), allocatable :: x(:), y(:), dist(:)
real(kind=dp) :: radius, s
integer :: n, k, i, j, nx, ny
type(random_generator) :: rng
k = 3
if (present(n_neighbors)) k = n_neighbors
n = size(a)
rng = random_generator(0)
x = a
y = b
s = sqrt(sum((x - sum(x)/n)**2)/n)
if (s > 0.0_dp) x = x/s
s = sqrt(sum((y - sum(y)/n)**2)/n)
if (s > 0.0_dp) y = y/s
x = x + 1.0e-10_dp*max(1.0_dp, sum(abs(x))/n)*rng%normal_vector(n)
y = y + 1.0e-10_dp*max(1.0_dp, sum(abs(y))/n)*rng%normal_vector(n)
allocate (dist(n))
mi = 0.0_dp
do i = 1, n
   dist = max(abs(x - x(i)), abs(y - y(i)))
   dist(i) = huge(1.0_dp)
   radius = kth_smallest(dist, k)
   radius = nearest(radius, -1.0_dp)
   nx = 0
   ny = 0
   do j = 1, n
      if (j == i) cycle
      if (abs(x(j) - x(i)) <= radius) nx = nx + 1
      if (abs(y(j) - y(i)) <= radius) ny = ny + 1
   end do
   mi = mi - (digamma(real(nx + 1, dp)) + digamma(real(ny + 1, dp)))/n
end do
mi = max(0.0_dp, mi + digamma(real(n, dp)) + digamma(real(k, dp)))
end function mutual_information

function kth_smallest(v, k) result(t)
real(kind=dp), intent(in) :: v(:)
integer, intent(in) :: k
real(kind=dp) :: t
real(kind=dp) :: best(k)
integer :: i, j
best = huge(1.0_dp)
do i = 1, size(v)
   if (v(i) < best(k)) then
      j = k
      do while (j > 1)
         if (best(j - 1) <= v(i)) exit
         best(j) = best(j - 1)
         j = j - 1
      end do
      best(j) = v(i)
   end if
end do
t = best(k)
end function kth_smallest

! ================================================================ structure helpers

logical function in_list(v, list)
integer, intent(in) :: v
integer, intent(in) :: list(:)
in_list = any(list == v)
end function in_list

!> EdgeCondSets.__add__: the conditioned pair of an edge joining edges with condition sets
!> (c1 | s1) and (c2 | s2)
subroutine add_cond_sets(c1, s1, c2, s2, cond, conditioning)
integer, intent(in) :: c1(2), s1(:), c2(2), s2(:)
integer, intent(out) :: cond(2)
integer, allocatable, intent(out) :: conditioning(:)
integer, allocatable :: a(:), b(:), d(:)
integer :: i, first, second
a = union([c1, s1])
b = union([c2, s2])
allocate (conditioning(0), d(0))
do i = 1, size(a)
   if (in_list(a(i), b)) then
      conditioning = [conditioning, a(i)]
   else
      d = [d, a(i)]
   end if
end do
do i = 1, size(b)
   if (.not. in_list(b(i), a)) d = [d, b(i)]
end do
conditioning = union(conditioning)
! Python iterates the two-element set s1 ^ s2 in hash-table order (ascending for small ints)
first = d(1)
second = d(2)
if (set_order_key(second) < set_order_key(first)) then
   first = d(2)
   second = d(1)
end if
if (in_list(first, c2)) then
   i = first
   first = second
   second = i
end if
cond = [first, second]
end subroutine add_cond_sets

!> iteration position of a 0-based integer value in a small Python set (table of 8 slots)
integer function set_order_key(v)
integer, intent(in) :: v
set_order_key = 1000*mod(v - 1, 8) + (v - 1)
end function set_order_key

!> sorted unique values
function union(v) result(u)
integer, intent(in) :: v(:)
integer, allocatable :: u(:)
integer :: i, j, t
allocate (u(0))
do i = 1, size(v)
   if (.not. in_list(v(i), u)) u = [u, v(i)]
end do
do i = 2, size(u)
   t = u(i)
   j = i - 1
   do while (j >= 1)
      if (u(j) <= t) exit
      u(j + 1) = u(j)
      j = j - 1
   end do
   u(j + 1) = t
end do
end function union

!> Edge.shared_node_is_left for edges ea and eb of the same tree
subroutine shared_node_is_left(ea, eb, left1, left2)
type(vine_edge), intent(in) :: ea, eb
logical, intent(out) :: left1, left2
if (ea%node1 == eb%node1) then
   left1 = .true.
   left2 = .true.
else if (ea%node2 == eb%node1) then
   left1 = .false.
   left2 = .true.
else if (ea%node2 == eb%node2) then
   left1 = .false.
   left2 = .false.
else
   call raise_error(skf_value_error, 'Edges are not correctly ordered')
end if
end subroutine shared_node_is_left

logical function share_one_node(ea, eb)
type(vine_edge), intent(in) :: ea, eb
integer :: c
c = 0
if (ea%node1 == eb%node1 .or. ea%node1 == eb%node2) c = c + 1
if (ea%node2 == eb%node1 .or. ea%node2 == eb%node2) c = c + 1
share_one_node = c == 1
end function share_one_node

! ================================================================ node values

!> u of node k of tree level: h(u | v) of the referenced edge's copula
recursive function node_u(self, level, k) result(u)
class(vine_copula), intent(inout) :: self
integer, intent(in) :: level, k
real(kind=dp), allocatable :: u(:)
real(kind=dp), allocatable :: x(:, :)
if (.not. allocated(self%trees(level)%nodes(k)%u)) then
   x = self%get_x(level - 1, k)
   self%trees(level)%nodes(k)%u = &
      self%trees(level - 1)%edges(k)%copula%partial_derivative(x, first_margin=.false.)
end if
u = self%trees(level)%nodes(k)%u
end function node_u

!> v of node k of tree level: h(v | u) of the referenced edge's copula
recursive function node_v(self, level, k) result(v)
class(vine_copula), intent(inout) :: self
integer, intent(in) :: level, k
real(kind=dp), allocatable :: v(:)
real(kind=dp), allocatable :: x(:, :)
if (.not. allocated(self%trees(level)%nodes(k)%v)) then
   x = self%get_x(level - 1, k)
   self%trees(level)%nodes(k)%v = &
      self%trees(level - 1)%edges(k)%copula%partial_derivative(x, first_margin=.true.)
end if
v = self%trees(level)%nodes(k)%v
end function node_v

!> the bivariate data (u, v) of edge e of tree level (Edge.get_X)
recursive function vine_get_x(self, level, e) result(x)
class(vine_copula), intent(inout) :: self
integer, intent(in) :: level, e
real(kind=dp), allocatable :: x(:, :)
real(kind=dp), allocatable :: a(:), b(:)
integer :: n1, n2
logical :: l1, l2
n1 = self%trees(level)%edges(e)%node1
n2 = self%trees(level)%edges(e)%node2
if (level == 1) then
   a = self%trees(1)%nodes(n1)%pseudo_values
   b = self%trees(1)%nodes(n2)%pseudo_values
else
   call shared_node_is_left(self%trees(level - 1)%edges(n1), self%trees(level - 1)%edges(n2), &
      l1, l2)
   if (l1) then
      a = self%node_v(level, n1)
   else
      a = self%node_u(level, n1)
   end if
   if (l2) then
      b = self%node_v(level, n2)
   else
      b = self%node_u(level, n2)
   end if
end if
allocate (x(size(a), 2))
x(:, 1) = a
x(:, 2) = b
end function vine_get_x

real(kind=dp) function edge_dependence(self, level, e)
class(vine_copula), intent(inout) :: self
integer, intent(in) :: level, e
real(kind=dp), allocatable :: x(:, :)
x = self%get_x(level, e)
select case (self%dependence_method)
case (dependence_kendall_tau)
   call kendall_tau(x(:, 1), x(:, 2), edge_dependence)
case (dependence_mutual_information)
   edge_dependence = mutual_information(x(:, 1), x(:, 2))
case (dependence_wasserstein_distance)
   edge_dependence = wasserstein_distance(x(:, 1), x(:, 2))
case default
   call raise_error(skf_value_error, 'Dependence method not valid')
end select
end function edge_dependence

!> Tree.set_edges_from_mst: maximum spanning tree (Kruskal on the negated dependence, as
!> scipy.sparse.csgraph.minimum_spanning_tree) of the eligible node pairs
subroutine set_edges_from_mst(self, level)
class(vine_copula), intent(inout) :: self
integer, intent(in) :: level
type(vine_edge), allocatable :: cand(:)
real(kind=dp), allocatable :: dep(:), w(:)
integer, allocatable :: order(:), parent(:), rnk(:), sel(:)
logical, allocatable :: keep(:)
integer :: n, i, j, m, k, ra, rb
logical :: central, both_child
real(kind=dp) :: max_dep
type(vine_tree) :: prev
n = size(self%trees(level)%nodes)
allocate (cand(0), dep(0))
central = .false.
do i = 1, n - 1
   do j = i + 1, n
      if (level > 1) then
         if (.not. share_one_node(self%trees(level - 1)%edges(i), &
            self%trees(level - 1)%edges(j))) cycle
      end if
      cand = [cand, vine_edge()]
      m = size(cand)
      cand(m)%node1 = i
      cand(m)%node2 = j
      cand(m)%weakly_central = self%trees(level)%nodes(i)%central .or. &
         self%trees(level)%nodes(j)%central
      cand(m)%strongly_central = self%trees(level)%nodes(i)%central .and. &
         self%trees(level)%nodes(j)%central
      if (level == 1) then
         cand(m)%conditioned = [self%trees(1)%nodes(i)%ref, self%trees(1)%nodes(j)%ref]
         allocate (cand(m)%conditioning(0))
      else
         associate (ea => self%trees(level - 1)%edges(i), eb => self%trees(level - 1)%edges(j))
            call add_cond_sets(ea%conditioned, ea%conditioning, eb%conditioned, &
               eb%conditioning, cand(m)%conditioned, cand(m)%conditioning)
         end associate
      end if
      if (.not. central .and. cand(m)%weakly_central) central = .true.
      ! temporarily store the edge to compute its data
      if (allocated(self%trees(level)%edges)) deallocate (self%trees(level)%edges)
      allocate (self%trees(level)%edges(1))
      self%trees(level)%edges(1) = cand(m)
      cand(m)%dependence = self%edge_dependence(level, 1)
      dep = [dep, abs(cand(m)%dependence) + 1.0e-5_dp]
   end do
end do
if (any(is_nan(dep))) call raise_error(skf_value_error, 'dependence_matrix contains NaNs')
if (central) then
   max_dep = maxval(dep)
   do k = 1, size(cand)
      if (cand(k)%weakly_central) then
         if (cand(k)%strongly_central) then
            dep(k) = dep(k) + 3.0_dp*max_dep
         else
            dep(k) = dep(k) + 2.0_dp*max_dep
         end if
      end if
   end do
end if
! Kruskal: stable sort of -dep, union-find
w = -dep
order = stable_order(w)
allocate (parent(n), rnk(n), keep(size(cand)))
parent = [(i, i=1, n)]
rnk = 0
keep = .false.
do k = 1, size(order)
   m = order(k)
   ra = find(cand(m)%node1)
   rb = find(cand(m)%node2)
   if (ra /= rb) then
      keep(m) = .true.
      if (rnk(ra) < rnk(rb)) then
         parent(ra) = rb
      else if (rnk(ra) > rnk(rb)) then
         parent(rb) = ra
      else
         parent(rb) = ra
         rnk(ra) = rnk(ra) + 1
      end if
   end if
end do
sel = pack([(k, k=1, size(cand))], keep)
deallocate (self%trees(level)%edges)
allocate (self%trees(level)%edges(size(sel)))
do k = 1, size(sel)
   self%trees(level)%edges(k) = cand(sel(k))
   associate (nd1 => self%trees(level)%nodes(cand(sel(k))%node1), &
      nd2 => self%trees(level)%nodes(cand(sel(k))%node2))
      nd1%edges = [nd1%edges, k]
      nd2%edges = [nd2%edges, k]
   end associate
end do
contains
   recursive integer function find(a) result(r)
   integer, intent(in) :: a
   if (parent(a) == a) then
      r = a
   else
      r = find(parent(a))
      parent(a) = r
   end if
   end function find
end subroutine set_edges_from_mst

!> stable ascending order of v
function stable_order(v) result(idx)
real(kind=dp), intent(in) :: v(:)
integer, allocatable :: idx(:)
integer :: i, j, t
idx = [(i, i=1, size(v))]
do i = 2, size(v)
   t = idx(i)
   j = i - 1
   do while (j >= 1)
      if (v(idx(j)) <= v(t)) exit
      idx(j + 1) = idx(j)
      j = j - 1
   end do
   idx(j + 1) = t
end do
end function stable_order

! ================================================================ fit and score

!> fit the marginals (when fit_marginals), then the trees level by level up to max_depth
subroutine vine_fit(self, x, stat)
class(vine_copula), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: z(:, :)
type(univariate_holder), allocatable :: mc(:)
type(copula_holder), allocatable :: cc(:)
real(kind=dp), allocatable :: xe(:, :)
integer :: n_assets, depth, level, i, e, ne
if (present(stat)) stat = 0
n_assets = size(x, 2)
if (n_assets <= 2) then
   call raise_error(skf_value_error, 'The number of assets must be higher than 2', stat)
   return
end if
if (self%max_depth == 1) then
   call raise_error(skf_value_error, '`max_depth` must be higher than 1', stat)
   return
end if
self%n_features_in = n_assets
self%log_transform_flags = [(.false., i=1, n_assets)]
if (allocated(self%log_transform)) then
   if (size(self%log_transform) == 1) then
      self%log_transform_flags = self%log_transform(1)
   else if (size(self%log_transform) == n_assets) then
      self%log_transform_flags = self%log_transform
   else
      call raise_error(skf_value_error, 'log_transform must have one value per asset', stat)
      return
   end if
end if
z = x
do i = 1, n_assets
   if (self%log_transform_flags(i)) z(:, i) = log1p(z(:, i))
end do
depth = n_assets - 1
if (self%max_depth > 0) depth = min(self%max_depth, depth)
self%central_assets_set = [(.false., i=1, n_assets)]
if (allocated(self%central_assets)) then
   if (any(self%central_assets < 1 .or. self%central_assets > n_assets)) then
      call raise_error(skf_value_error, 'central_assets must be valid asset indices', stat)
      return
   end if
   self%central_assets_set(self%central_assets) = .true.
end if
if (allocated(self%marginal_candidates)) then
   mc = self%marginal_candidates
else
   mc = default_univariate_candidates()
end if
if (allocated(self%copula_candidates)) then
   cc = self%copula_candidates
else
   cc = default_copula_candidates()
end if
if (self%fit_marginals) then
   if (allocated(self%marginal_distributions)) deallocate (self%marginal_distributions)
   allocate (self%marginal_distributions(n_assets))
   do i = 1, n_assets
      call select_univariate_dist(z(:, i), self%marginal_distributions(i)%dist, mc, &
         self%selection_criterion)
      z(:, i) = self%marginal_distributions(i)%dist%cdf(z(:, i))
   end do
end if
if (.not. all(z >= 0.0_dp .and. z <= 1.0_dp)) then
   call raise_error(skf_value_error, 'If `fit_marginals` is set to False, X must be in the ' // &
      'interval `[0, 1]`, typically obtained via marginal CDF transformation.', stat)
   return
end if
z = min(max(z, uniform_marginal_epsilon), 1.0_dp - uniform_marginal_epsilon)
if (allocated(self%trees)) deallocate (self%trees)
allocate (self%trees(depth + 1))
self%n_trees = depth
do level = 1, depth
   self%trees(level)%level = level - 1
   if (level == 1) then
      allocate (self%trees(1)%nodes(n_assets))
      do i = 1, n_assets
         self%trees(1)%nodes(i)%ref = i
         self%trees(1)%nodes(i)%pseudo_values = z(:, i)
         self%trees(1)%nodes(i)%central = self%central_assets_set(i)
         allocate (self%trees(1)%nodes(i)%edges(0))
      end do
   else
      ne = size(self%trees(level - 1)%edges)
      allocate (self%trees(level)%nodes(ne))
      do e = 1, ne
         self%trees(level)%nodes(e)%ref = e
         self%trees(level)%nodes(e)%central = self%trees(level - 1)%edges(e)%strongly_central
         allocate (self%trees(level)%nodes(e)%edges(0))
      end do
   end if
   call self%set_edges_from_mst(level)
   if (size(self%trees(level)%edges) /= n_assets - level) &
      call raise_error(skf_value_error, 'tree construction failed')
   do e = 1, size(self%trees(level)%edges)
      xe = self%get_x(level, e)
      call select_bivariate_copula(xe, self%trees(level)%edges(e)%copula, cc, &
         self%selection_criterion, self%independence_level)
   end do
end do
ne = size(self%trees(depth)%edges)
self%trees(depth + 1)%level = depth
allocate (self%trees(depth + 1)%nodes(ne))
do e = 1, ne
   self%trees(depth + 1)%nodes(e)%ref = e
   self%trees(depth + 1)%nodes(e)%central = self%trees(depth)%edges(e)%strongly_central
   allocate (self%trees(depth + 1)%nodes(e)%edges(0))
end do
call self%clear_cache()
self%fitted = .true.
end subroutine vine_fit

!> drop the cached node values (the root pseudo-values included)
subroutine vine_clear_cache(self)
class(vine_copula), intent(inout) :: self
integer :: l, k
if (.not. allocated(self%trees)) return
do l = 1, size(self%trees)
   if (.not. allocated(self%trees(l)%nodes)) cycle
   do k = 1, size(self%trees(l)%nodes)
      if (allocated(self%trees(l)%nodes(k)%pseudo_values)) &
         deallocate (self%trees(l)%nodes(k)%pseudo_values)
      if (allocated(self%trees(l)%nodes(k)%u)) deallocate (self%trees(l)%nodes(k)%u)
      if (allocated(self%trees(l)%nodes(k)%v)) deallocate (self%trees(l)%nodes(k)%v)
   end do
end do
end subroutine vine_clear_cache

!> number of parameters: the fitted marginals' and the copulas'
integer function vine_n_params(self)
class(vine_copula), intent(in) :: self
integer :: i, l
vine_n_params = 0
if (self%fit_marginals) then
   do i = 1, size(self%marginal_distributions)
      vine_n_params = vine_n_params + self%marginal_distributions(i)%dist%n_params()
   end do
end if
do l = 1, self%n_trees
   do i = 1, size(self%trees(l)%edges)
      vine_n_params = vine_n_params + self%trees(l)%edges(i)%copula%n_params()
   end do
end do
end function vine_n_params

!> log-likelihood of each observation
function vine_score_samples(self, x) result(s)
class(vine_copula), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: s(size(x, 1))
real(kind=dp), allocatable :: z(:, :)
integer :: i, l, e
if (size(x, 2) /= self%n_features_in) call raise_error(skf_value_error, &
   'X has a different number of features than during fit')
call self%clear_cache()
z = x
s = 0.0_dp
if (any(self%log_transform_flags)) then
   do i = 1, size(z, 2)
      if (self%log_transform_flags(i)) then
         z(:, i) = log1p(z(:, i))
         s = s - z(:, i)
      end if
   end do
end if
if (self%fit_marginals) then
   do i = 1, size(z, 2)
      s = s + self%marginal_distributions(i)%dist%score_samples(z(:, i))
      z(:, i) = self%marginal_distributions(i)%dist%cdf(z(:, i))
   end do
end if
z = min(max(z, uniform_marginal_epsilon), 1.0_dp - uniform_marginal_epsilon)
do i = 1, size(z, 2)
   self%trees(1)%nodes(i)%pseudo_values = z(:, i)
end do
do l = 1, self%n_trees
   do e = 1, size(self%trees(l)%edges)
      s = s + self%trees(l)%edges(e)%copula%score_samples(self%get_x(l, e))
   end do
end do
call self%clear_cache()
end function vine_score_samples

! ================================================================ sampling

!> cumulative counts of each asset in the conditioning sets of the trees (n_trees, n_assets)
function conditioning_count(self) result(c)
class(vine_copula), intent(in) :: self
integer, allocatable :: c(:, :)
integer :: l, e, k
allocate (c(self%n_trees, self%n_features_in))
c = 0
do l = 1, self%n_trees
   if (l > 1) c(l, :) = c(l - 1, :)
   do e = 1, size(self%trees(l)%edges)
      do k = 1, size(self%trees(l)%edges(e)%conditioning)
         c(l, self%trees(l)%edges(e)%conditioning(k)) = &
            c(l, self%trees(l)%edges(e)%conditioning(k)) + 1
      end do
   end do
end do
end function conditioning_count

logical function is_left_branch(edge, cond_vars, counts)
type(vine_edge), intent(in) :: edge
integer, intent(in) :: cond_vars(:), counts(:)
integer :: v1, v2
v1 = edge%conditioned(1)
v2 = edge%conditioned(2)
if (in_list(v1, cond_vars) .and. .not. in_list(v2, cond_vars)) then
   is_left_branch = .false.
else if (.not. in_list(v1, cond_vars) .and. in_list(v2, cond_vars)) then
   is_left_branch = .true.
else
   is_left_branch = counts(v1) <= counts(v2)
end if
end function is_left_branch

!> the variable sampled at node (level, k) on the left or right branch
integer function node_var(self, level, k, is_left)
class(vine_copula), intent(in) :: self
integer, intent(in) :: level, k
logical, intent(in) :: is_left
if (level == 1) then
   node_var = self%trees(1)%nodes(k)%ref
else if (is_left) then
   node_var = self%trees(level - 1)%edges(k)%conditioned(1)
else
   node_var = self%trees(level - 1)%edges(k)%conditioned(2)
end if
end function node_var

!> VineCopula._sampling_order: the nodes (levels(i), index(i)) to initialize, with the branch
!> is_left(i) (meaningless for root nodes), in sampling order
subroutine vine_sampling_order(self, cond_vars, levels, index, is_left)
class(vine_copula), intent(in) :: self
integer, intent(in) :: cond_vars(:)
integer, allocatable, intent(out) :: levels(:), index(:)
logical, allocatable, intent(out) :: is_left(:)
integer, allocatable :: counts(:, :), remaining(:), costs(:), sel(:), ord(:), visited(:), &
   prev_visited(:), next_remaining(:)
logical, allocatable :: sel_left(:)
integer :: nt, e, i, lev, k, edge_idx, edge_lev, n, c1n, c2n, j
logical :: c1, c2, left
counts = conditioning_count(self)
nt = self%n_trees
allocate (levels(0), index(0), is_left(0))
associate (edges => self%trees(nt)%edges)
   if (size(edges) == 1) then
      edge_idx = 1
      left = is_left_branch(edges(1), cond_vars, counts(nt, :))
      levels = [nt + 1]
      index = [1]
      is_left = [left]
   else
      remaining = [(e, e=1, size(edges))]
      allocate (visited(0), prev_visited(0))
      do while (size(remaining) > 0)
         allocate (costs(0), sel(0), sel_left(0))
         do i = 1, size(remaining)
            e = remaining(i)
            c1n = count_not_in(self%trees(nt)%nodes(edges(e)%node1)%edges, prev_visited)
            c2n = count_not_in(self%trees(nt)%nodes(edges(e)%node2)%edges, prev_visited)
            c1 = c1n == 1
            c2 = c2n == 1
            if (c1 .or. c2) then
               if (c1 .and. c2) then
                  left = is_left_branch(edges(e), cond_vars, counts(nt, :))
               else
                  left = c1
               end if
               if (left) then
                  costs = [costs, counts(nt, edges(e)%conditioned(1))]
               else
                  costs = [costs, counts(nt, edges(e)%conditioned(2))]
               end if
               sel = [sel, e]
               sel_left = [sel_left, left]
               visited = [visited, e]
            end if
            edge_idx = e
         end do
         allocate (next_remaining(0))
         do i = 1, size(remaining)
            if (.not. in_list(remaining(i), visited)) next_remaining = [next_remaining, &
               remaining(i)]
         end do
         if (size(next_remaining) == size(remaining)) &
            call raise_error(skf_value_error, 'Sampling order computation failed')
         call move_alloc(next_remaining, remaining)
         ord = stable_order(real(costs, dp))
         do i = 1, size(ord)
            levels = [levels, nt + 1]
            index = [index, sel(ord(i))]
            is_left = [is_left, sel_left(ord(i))]
         end do
         ! the last iterated edge and its branch continue the descent below
         left = sel_left(size(sel_left))
         prev_visited = visited
         deallocate (costs, sel, sel_left)
      end do
   end if
end associate
! descend from the last edge to a root node
edge_lev = nt
i = 2
do
   if (left) then
      k = self%trees(edge_lev)%edges(edge_idx)%node2
   else
      k = self%trees(edge_lev)%edges(edge_idx)%node1
   end if
   lev = edge_lev
   if (lev == 1) then
      levels = [levels, 1]
      index = [index, k]
      is_left = [is_left, .false.]
      exit
   end if
   edge_lev = lev - 1
   edge_idx = k
   left = is_left_branch(self%trees(edge_lev)%edges(edge_idx), cond_vars, counts(nt - i + 1, :))
   levels = [levels, lev]
   index = [index, k]
   is_left = [is_left, left]
   i = i + 1
end do
n = size(levels)
if (size(cond_vars) > 0) then
   do i = 1, n
      j = node_var(self, levels(i), index(i), is_left(i))
      if (in_list(j, cond_vars)) then
         levels(i) = 1
         index(i) = j
         is_left(i) = .false.
      end if
   end do
end if
levels = levels(n:1:-1)
index = index(n:1:-1)
is_left = is_left(n:1:-1)
if (n /= self%n_features_in) call raise_error(skf_value_error, &
   'Sampling order computation failed: ordering is not unique or complete.')
do i = 1, n
   do j = i + 1, n
      if (levels(i) == levels(j) .and. index(i) == index(j) .and. &
         (levels(i) == 1 .or. (is_left(i) .eqv. is_left(j)))) call raise_error(skf_value_error, &
         'Sampling order computation failed: ordering is not unique or complete.')
   end do
end do
contains
   integer function count_not_in(a, b)
   integer, intent(in) :: a(:), b(:)
   integer :: q
   count_not_in = 0
   do q = 1, size(a)
      if (.not. in_list(a(q), b)) count_not_in = count_not_in + 1
   end do
   end function count_not_in
end subroutine vine_sampling_order

!> inverse h-function of the copula of edge e of tree level
function edge_ipd(self, level, e, x, first_margin) result(u)
class(vine_copula), intent(in) :: self
integer, intent(in) :: level, e
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in) :: first_margin
real(kind=dp) :: u(size(x, 1))
u = self%trees(level)%edges(e)%copula%inverse_partial_derivative(x, first_margin=first_margin)
end function edge_ipd

!> n_samples draws, optionally conditioned on some assets (a fixed value, bounds, or one value
!> per sample); rng defaults to a generator seeded with random_state
function vine_sample(self, n_samples, conditioning, rng) result(samples)
class(vine_copula), intent(inout) :: self
integer, intent(in) :: n_samples
type(conditioning_item), intent(in), optional :: conditioning(:)
type(random_generator), intent(inout), optional :: rng
real(kind=dp), allocatable :: samples(:, :)
type(random_generator) :: g
integer, allocatable :: cond_vars(:), levels(:), index(:), qlev(:), qidx(:)
logical, allocatable :: is_left(:), qleft(:)
real(kind=dp), allocatable :: ucond(:, :), xrand(:, :), init(:), xx(:, :), w(:)
integer :: n_assets, i, j, var, row, lev, k, e, n1, n2, head
real(kind=dp) :: umin, umax, lo, hi, thr
logical :: l1, l2, left
if (.not. self%fitted) call raise_error(skf_value_error, 'VineCopula is not fitted')
call self%clear_cache()
n_assets = self%n_features_in
if (present(rng)) then
   g = rng
else
   g = check_random_state(self%random_state)
end if
allocate (cond_vars(0), ucond(n_samples, n_assets))
if (present(conditioning)) then
   if (size(conditioning) >= n_assets) call raise_error(skf_value_error, &
      '`conditioning` must be provided for strictly fewer assets than the total.')
   do i = 1, size(conditioning)
      var = conditioning(i)%asset
      if (var < 1 .or. var > n_assets .or. in_list(var, cond_vars)) &
         call raise_error(skf_value_error, 'invalid conditioning asset')
      cond_vars = [cond_vars, var]
   end do
   if (any(.not. self%central_assets_set(cond_vars))) call skf_warn('When performing ' // &
      'conditional sampling, it is recommended to set conditioning assets as central ' // &
      'during Vine Copula construction (central_assets).')
   do i = 1, size(conditioning)
      var = conditioning(i)%asset
      select case (conditioning(i)%kind)
      case (conditioning_bounds)
         lo = conditioning(i)%lower
         hi = conditioning(i)%upper
         if (.not. (lo < hi)) call raise_error(skf_value_error, &
            'The conditioning tuple lower bound must be lower than its upper bound.')
         if (self%log_transform_flags(var)) then
            if (lo > -huge(1.0_dp)) lo = log1p(lo)
            if (hi < huge(1.0_dp)) hi = log1p(hi)
         end if
         if (self%fit_marginals) then
            umin = 0.0_dp
            umax = 1.0_dp
            if (lo > -huge(1.0_dp)) umin = sum(self%marginal_distributions(var)%dist%cdf([lo]))
            if (hi < huge(1.0_dp)) umax = sum(self%marginal_distributions(var)%dist%cdf([hi]))
         else
            umin = lo
            umax = hi
         end if
         ucond(:, var) = g%uniform_vector(n_samples, umin, umax)
      case (conditioning_array)
         if (size(conditioning(i)%values) /= n_samples) call raise_error(skf_value_error, &
            'When an array is provided in `conditioning`, it must be of length n_samples')
         w = conditioning(i)%values
         if (self%log_transform_flags(var)) w = log1p(w)
         if (self%fit_marginals) w = self%marginal_distributions(var)%dist%cdf(w)
         ucond(:, var) = w
      case default
         w = [conditioning(i)%value]
         if (self%log_transform_flags(var)) w = log1p(w)
         if (self%fit_marginals) w = self%marginal_distributions(var)%dist%cdf(w)
         ucond(:, var) = w(1)
      end select
   end do
end if
call self%sampling_order(cond_vars, levels, index, is_left)
xrand = g%uniform_matrix(n_assets - size(cond_vars), n_samples)
! initialize the nodes in sampling order
allocate (qlev(0), qidx(0), qleft(0))
row = 0
do i = 1, size(levels)
   lev = levels(i)
   k = index(i)
   var = node_var(self, lev, k, is_left(i))
   if (in_list(var, cond_vars)) then
      init = ucond(:, var)
   else
      row = row + 1
      init = xrand(row, :)
   end if
   init = min(max(init, uniform_sample_epsilon), 1.0_dp - uniform_sample_epsilon)
   if (lev == 1) then
      self%trees(1)%nodes(k)%pseudo_values = init
   else
      qlev = [qlev, lev]
      qidx = [qidx, k]
      qleft = [qleft, is_left(i)]
      if (is_left(i)) then
         self%trees(lev)%nodes(k)%u = init
      else
         self%trees(lev)%nodes(k)%v = init
      end if
   end if
end do
! propagate down the trees (a deque: pop left, push left)
allocate (xx(n_samples, 2))
do while (size(qlev) > 0)
   lev = qlev(1)
   k = qidx(1)
   left = qleft(1)
   qlev = qlev(2:)
   qidx = qidx(2:)
   qleft = qleft(2:)
   e = k
   n1 = self%trees(lev - 1)%edges(e)%node1
   n2 = self%trees(lev - 1)%edges(e)%node2
   if (lev - 1 == 1) then
      if (left) then
         xx(:, 1) = self%trees(lev)%nodes(k)%u
         xx(:, 2) = self%trees(1)%nodes(n2)%pseudo_values
         self%trees(1)%nodes(n1)%pseudo_values = edge_ipd(self, 1, e, xx, .false.)
      else
         xx(:, 1) = self%trees(1)%nodes(n1)%pseudo_values
         xx(:, 2) = self%trees(lev)%nodes(k)%v
         self%trees(1)%nodes(n2)%pseudo_values = edge_ipd(self, 1, e, xx, .true.)
      end if
   else
      call shared_node_is_left(self%trees(lev - 2)%edges(n1), self%trees(lev - 2)%edges(n2), &
         l1, l2)
      if (left) then
         xx(:, 1) = self%trees(lev)%nodes(k)%u
         if (l2) then
            xx(:, 2) = self%node_v(lev - 1, n2)
         else
            xx(:, 2) = self%node_u(lev - 1, n2)
         end if
         w = edge_ipd(self, lev - 1, e, xx, .false.)
         if (l1) then
            self%trees(lev - 1)%nodes(n1)%v = w
         else
            self%trees(lev - 1)%nodes(n1)%u = w
         end if
         qlev = [lev - 1, qlev]
         qidx = [n1, qidx]
         qleft = [.not. l1, qleft]
      else
         if (l1) then
            xx(:, 1) = self%node_v(lev - 1, n1)
         else
            xx(:, 1) = self%node_u(lev - 1, n1)
         end if
         xx(:, 2) = self%trees(lev)%nodes(k)%v
         w = edge_ipd(self, lev - 1, e, xx, .true.)
         if (l2) then
            self%trees(lev - 1)%nodes(n2)%v = w
         else
            self%trees(lev - 1)%nodes(n2)%u = w
         end if
         qlev = [lev - 1, qlev]
         qidx = [n2, qidx]
         qleft = [.not. l2, qleft]
      end if
   end if
end do
allocate (samples(n_samples, n_assets))
do j = 1, n_assets
   samples(:, j) = self%trees(1)%nodes(j)%pseudo_values
end do
call self%clear_cache()
samples = min(max(samples, uniform_sample_epsilon), 1.0_dp - uniform_sample_epsilon)
if (self%fit_marginals) then
   do j = 1, n_assets
      samples(:, j) = self%marginal_distributions(j)%dist%ppf(samples(:, j))
   end do
end if
thr = log(3.0_dp)
do j = 1, n_assets
   if (self%log_transform_flags(j)) then
      where (samples(:, j) <= thr)
         samples(:, j) = exp(samples(:, j)) - 1.0_dp
      elsewhere
         samples(:, j) = exp(thr) + (samples(:, j) - thr) - 1.0_dp
      end where
   end if
end do
if (present(conditioning)) then
   do i = 1, size(conditioning)
      var = conditioning(i)%asset
      select case (conditioning(i)%kind)
      case (conditioning_bounds)
         samples(:, var) = min(max(samples(:, var), conditioning(i)%lower), conditioning(i)%upper)
      case (conditioning_array)
         samples(:, var) = conditioning(i)%values
      case default
         samples(:, var) = conditioning(i)%value
      end select
   end do
end if
if (present(rng)) rng = g
end function vine_sample

! ================================================================ display

function vine_repr(self) result(s)
class(vine_copula), intent(in) :: self
character(len=:), allocatable :: s, t
character(len=1), parameter :: nl = new_line('a')
integer :: i, l, e
s = ''
if (self%fit_marginals) then
   s = 'Root Nodes' // nl // repeat('-', 10) // nl
   do i = 1, self%n_features_in
      s = s // 'Node(' // itoa(i - 1) // '): ' // &
         self%marginal_distributions(i)%dist%fitted_repr() // nl
   end do
   s = s // nl
end if
do l = 1, self%n_trees
   t = 'Tree(level ' // itoa(l - 1) // ')'
   s = s // t // nl // repeat('-', len(t)) // nl
   do e = 1, size(self%trees(l)%edges)
      associate (ed => self%trees(l)%edges(e))
         t = '(' // itoa(ed%conditioned(1) - 1) // ', ' // itoa(ed%conditioned(2) - 1) // ')'
         if (size(ed%conditioning) > 0) then
            t = t // ' | {' // itoa(ed%conditioning(1) - 1)
            do i = 2, size(ed%conditioning)
               t = t // ', ' // itoa(ed%conditioning(i) - 1)
            end do
            t = t // '}'
         end if
         s = s // 'Edge(' // t // ', ' // ed%copula%fitted_repr() // ')' // nl
      end associate
   end do
   s = s // nl
end do
end function vine_repr

subroutine vine_display(self)
class(vine_copula), intent(in) :: self
write (*, '(a)') self%fitted_repr()
end subroutine vine_display

function itoa(i) result(s)
integer, intent(in) :: i
character(len=:), allocatable :: s
character(len=16) :: buf
write (buf, '(i0)') i
s = trim(buf)
end function itoa

end module skf_vine_copula

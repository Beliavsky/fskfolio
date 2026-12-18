!> Translation of skfolio/containers/_graph (_graph.py, _graph_series.py; the plotting of
!> _plot.py is not translated), the GraphSeries parts of skfolio/containers/_concat.py and
!> _io.py, and dependency_exposure / _graph_dependency_exposure of
!> skfolio/portfolio/_utils.py.
!>
!> A graph is a weighted directed graph over named nodes stored as a dense adjacency matrix
!> (adjacency(i, j) is the weight of the edge from node i to node j, zero for no edge; skfolio
!> also accepts scipy sparse matrices). A graph_series holds graphs indexed by observation:
!> the distinct graphs and, for each observation, the position of its graph (0 when the
!> observation has no graph), so that observations can share a graph as in skfolio.
!> Observation labels are strings (ISO dates). Series are saved to and loaded from a
!> documented text file (see save_graph_series) instead of skfolio's directory of .npy files.
module skf_graph
use skf_kinds, only: dp, nan, is_nan, is_finite, raise_error, skf_value_error, skf_io_error
use skf_io, only: frame, label_len
implicit none
private
public :: graph, graph_series, make_graph, graph_from_edges, graph_from_frame, &
   make_graph_series, concat, concat_graph_series, save_graph_series, load_graph_series, &
   dependency_exposure, dependency_exposure_series, exposure_columns

!> column names of the dependency exposure tables
character(len=*), parameter :: exposure_columns(4) = ['weight  ', 'direct  ', 'indirect', &
   'total   ']

!> weighted directed graph with named nodes (skfolio Graph)
type :: graph
   character(len=label_len), allocatable :: nodes(:)   !< node identifiers
   real(kind=dp), allocatable :: adjacency(:, :)       !< edge weights, source x target
contains
   procedure :: n_nodes => graph_n_nodes
   procedure :: n_edges => graph_n_edges
   procedure :: edges => graph_edges
   procedure :: to_frame => graph_to_frame
end type graph

!> graphs indexed by observation (skfolio GraphSeries)
type :: graph_series
   character(len=label_len), allocatable :: observations(:)  !< observation labels
   type(graph), allocatable :: graphs(:)                     !< distinct graphs
   integer, allocatable :: references(:)  !< graph position of each observation, 0 if none
contains
   procedure :: n_observations => gs_n_observations
   procedure :: n_graphs => gs_n_graphs
   procedure :: missing_mask => gs_missing_mask
   procedure :: has_graph => gs_has_graph
   procedure :: get => gs_get
   procedure :: select => gs_select
end type graph_series

!> concatenate containers along the observation axis (skfolio containers.concat)
interface concat
   module procedure concat_graph_series
end interface concat

contains

! ------------------------------------------------------------------------------------------
! graph
! ------------------------------------------------------------------------------------------

!> Graph from a square adjacency matrix and unique node labels; weights must be finite
function make_graph(adjacency, nodes, stat) result(g)
real(kind=dp), intent(in) :: adjacency(:, :)
character(len=*), intent(in) :: nodes(:)
integer, intent(out), optional :: stat
type(graph) :: g
if (present(stat)) stat = 0
if (.not. unique_labels(nodes)) then
   call raise_error(skf_value_error, 'nodes must be unique.', stat)
   return
end if
if (size(adjacency, 1) /= size(nodes) .or. size(adjacency, 2) /= size(nodes)) then
   call raise_error(skf_value_error, 'adjacency must be square and match nodes.', stat)
   return
end if
if (.not. all(is_finite(adjacency))) then
   call raise_error(skf_value_error, 'adjacency must contain finite real weights.', stat)
   return
end if
allocate (g%nodes(size(nodes)))
g%nodes = nodes
g%adjacency = adjacency
end function make_graph

!> Graph from weighted edges sources(i) -> targets(i) with weights(i) (skfolio
!> Graph.from_edges); duplicate source-target pairs are not allowed
function graph_from_edges(sources, targets, weights, nodes, stat) result(g)
character(len=*), intent(in) :: sources(:), targets(:), nodes(:)
real(kind=dp), intent(in) :: weights(:)
integer, intent(out), optional :: stat
type(graph) :: g
real(kind=dp), allocatable :: adj(:, :)
logical, allocatable :: seen(:, :)
integer :: e, i, j, n
if (present(stat)) stat = 0
n = size(nodes)
if (size(targets) /= size(sources) .or. size(weights) /= size(sources)) then
   call raise_error(skf_value_error, 'sources, targets and weights must have the same length.', &
      stat)
   return
end if
allocate (adj(n, n), seen(n, n))
adj = 0.0_dp
seen = .false.
do e = 1, size(sources)
   i = findloc(nodes, sources(e), dim=1)
   j = findloc(nodes, targets(e), dim=1)
   if (i == 0 .or. j == 0) then
      if (i == 0) then
         call raise_error(skf_value_error, 'Edge endpoint '''//trim(sources(e))// &
            ''' is absent from nodes.', stat)
      else
         call raise_error(skf_value_error, 'Edge endpoint '''//trim(targets(e))// &
            ''' is absent from nodes.', stat)
      end if
      return
   end if
   if (seen(i, j)) then
      call raise_error(skf_value_error, 'Duplicate source-target pairs are not allowed.', stat)
      return
   end if
   seen(i, j) = .true.
   adj(i, j) = weights(e)
end do
g = make_graph(adj, nodes, stat)
end function graph_from_edges

!> Graph from an adjacency frame whose index and columns are the nodes in the same order
function graph_from_frame(f, stat) result(g)
type(frame), intent(in) :: f
integer, intent(out), optional :: stat
type(graph) :: g
if (present(stat)) stat = 0
if (size(f%index) /= size(f%columns)) then
   call raise_error(skf_value_error, 'adjacency must be square and match nodes.', stat)
   return
end if
if (any(f%index /= f%columns)) then
   call raise_error(skf_value_error, 'DataFrame adjacency index and columns must match '// &
      'nodes in order.', stat)
   return
end if
g = make_graph(f%values, f%index, stat)
end function graph_from_frame

!> number of nodes, including isolated nodes
pure integer function graph_n_nodes(self)
class(graph), intent(in) :: self
graph_n_nodes = 0
if (allocated(self%nodes)) graph_n_nodes = size(self%nodes)
end function graph_n_nodes

!> number of edges (non-zero adjacency entries)
pure integer function graph_n_edges(self)
class(graph), intent(in) :: self
graph_n_edges = 0
if (allocated(self%adjacency)) graph_n_edges = count(self%adjacency /= 0.0_dp)
end function graph_n_edges

!> edge list ordered by source then target position (skfolio to_dataframe('edges'))
subroutine graph_edges(self, sources, targets, weights)
class(graph), intent(in) :: self
character(len=label_len), allocatable, intent(out) :: sources(:), targets(:)
real(kind=dp), allocatable, intent(out) :: weights(:)
integer :: i, j, e, n
n = self%n_edges()
allocate (sources(n), targets(n), weights(n))
e = 0
do i = 1, self%n_nodes()
   do j = 1, self%n_nodes()
      if (self%adjacency(i, j) == 0.0_dp) cycle
      e = e + 1
      sources(e) = self%nodes(i)
      targets(e) = self%nodes(j)
      weights(e) = self%adjacency(i, j)
   end do
end do
end subroutine graph_edges

!> adjacency as a frame with the nodes as index and columns (skfolio
!> to_dataframe('adjacency'))
function graph_to_frame(self) result(f)
class(graph), intent(in) :: self
type(frame) :: f
f%index = self%nodes
f%columns = self%nodes
f%values = self%adjacency
end function graph_to_frame

! ------------------------------------------------------------------------------------------
! graph series
! ------------------------------------------------------------------------------------------

!> Graph series from the distinct graphs and, for each observation, the position of its
!> graph in graphs (0 for an observation without graph). Without observations, the labels
!> are the positions 0, 1, ... as in skfolio.
function make_graph_series(graphs, references, observations, stat) result(s)
type(graph), intent(in) :: graphs(:)
integer, intent(in) :: references(:)
character(len=*), intent(in), optional :: observations(:)
integer, intent(out), optional :: stat
type(graph_series) :: s
integer :: i
if (present(stat)) stat = 0
if (any(references < 0 .or. references > size(graphs))) then
   call raise_error(skf_value_error, 'GraphSeries references must be between 0 and the '// &
      'number of graphs.', stat)
   return
end if
allocate (s%observations(size(references)))
if (present(observations)) then
   if (size(observations) /= size(references)) then
      call raise_error(skf_value_error, 'graphs and observations must have the same length.', &
         stat)
      return
   end if
   s%observations = observations
else
   do i = 1, size(references)
      write (s%observations(i), '(i0)') i - 1
   end do
end if
s%graphs = graphs
s%references = references
end function make_graph_series

pure integer function gs_n_observations(self)
class(graph_series), intent(in) :: self
gs_n_observations = 0
if (allocated(self%references)) gs_n_observations = size(self%references)
end function gs_n_observations

!> number of distinct graphs referenced by the observations
pure integer function gs_n_graphs(self)
class(graph_series), intent(in) :: self
integer :: i
gs_n_graphs = 0
if (.not. allocated(self%graphs)) return
do i = 1, size(self%graphs)
   if (any(self%references == i)) gs_n_graphs = gs_n_graphs + 1
end do
end function gs_n_graphs

!> observations with no graph
pure function gs_missing_mask(self) result(m)
class(graph_series), intent(in) :: self
logical, allocatable :: m(:)
m = self%references == 0
end function gs_missing_mask

!> whether observation i (1-based) has a graph
pure logical function gs_has_graph(self, i)
class(graph_series), intent(in) :: self
integer, intent(in) :: i
gs_has_graph = self%references(i) > 0
end function gs_has_graph

!> graph of observation i (1-based; negative i counts from the end, -1 being the last);
!> stops if it has none (check has_graph first)
function gs_get(self, i) result(g)
class(graph_series), intent(in) :: self
integer, intent(in) :: i
type(graph) :: g
integer :: k
k = i
if (k < 0) k = k + size(self%references) + 1
if (k < 1 .or. k > size(self%references)) then
   call raise_error(skf_value_error, 'GraphSeries index out of range.')
   return
end if
if (self%references(k) == 0) then
   call raise_error(skf_value_error, 'GraphSeries observation has no graph.')
   return
end if
g = self%graphs(self%references(k))
end function gs_get

!> observations selected by position (1-based) or by a logical mask, keeping the shared
!> graphs (skfolio positional __getitem__)
function gs_select(self, positions, mask) result(s)
class(graph_series), intent(in) :: self
integer, intent(in), optional :: positions(:)
logical, intent(in), optional :: mask(:)
type(graph_series) :: s
integer, allocatable :: p(:)
integer :: i
if (present(positions)) then
   p = positions
else if (present(mask)) then
   p = pack([(i, i=1, size(self%references))], mask)
else
   p = [(i, i=1, size(self%references))]
end if
s%observations = self%observations(p)
s%graphs = self%graphs
s%references = self%references(p)
end function gs_select

!> Concatenate graph series along the observation axis (skfolio containers.concat); with
!> verify_observations (default false), the concatenated labels must be unique. Unused
!> graphs are dropped and equal graphs are stored once.
function concat_graph_series(items, verify_observations, stat) result(s)
type(graph_series), intent(in) :: items(:)
logical, intent(in), optional :: verify_observations
integer, intent(out), optional :: stat
type(graph_series) :: s
type(graph), allocatable :: graphs(:)
integer, allocatable :: newpos(:), refs(:)
integer :: k, i, j, ng, offset
if (present(stat)) stat = 0
if (size(items) == 0) then
   call raise_error(skf_value_error, 'items must contain at least one container.', stat)
   return
end if
allocate (graphs(0), refs(0))
allocate (s%observations(0))
ng = 0
do k = 1, size(items)
   allocate (newpos(size(items(k)%graphs)))
   newpos = 0
   do i = 1, size(items(k)%references)
      offset = items(k)%references(i)
      if (offset > 0) then
         if (newpos(offset) == 0) then
            ! graphs are immutable: equal graphs (shared objects in skfolio) are stored once
            do j = 1, ng
               if (same_graph(graphs(j), items(k)%graphs(offset))) then
                  newpos(offset) = j
                  exit
               end if
            end do
         end if
         if (newpos(offset) == 0) then
            ng = ng + 1
            newpos(offset) = ng
            graphs = [graphs, items(k)%graphs(offset)]
         end if
         refs = [refs, newpos(offset)]
      else
         refs = [refs, 0]
      end if
   end do
   s%observations = [s%observations, items(k)%observations]
   deallocate (newpos)
end do
if (present(verify_observations)) then
   if (verify_observations) then
      if (.not. unique_labels(s%observations)) then
         call raise_error(skf_value_error, '`observations` must be unique when '// &
            'verify_observations=True.', stat)
         return
      end if
   end if
end if
call move_alloc(graphs, s%graphs)
call move_alloc(refs, s%references)
end function concat_graph_series

!> Save a graph series to a text file:
!>   line 1: "GraphSeries 1"; line 2: n_observations n_graphs;
!>   n_observations lines with the observation labels; one line with the references;
!>   for each graph: a line with its n_nodes, n_nodes lines with the node labels and n_nodes
!>   lines with the rows of the adjacency matrix.
subroutine save_graph_series(filename, s, stat)
character(len=*), intent(in) :: filename
type(graph_series), intent(in) :: s
integer, intent(out), optional :: stat
integer :: unit, ios, i, k
if (present(stat)) stat = 0
open (newunit=unit, file=filename, status='replace', action='write', iostat=ios)
if (ios /= 0) then
   call raise_error(skf_io_error, 'cannot open '//filename, stat)
   return
end if
write (unit, '(a)') 'GraphSeries 1'
write (unit, '(i0,1x,i0)') size(s%references), size(s%graphs)
do i = 1, size(s%observations)
   write (unit, '(a)') trim(s%observations(i))
end do
write (unit, '(*(i0,:,1x))') s%references
do k = 1, size(s%graphs)
   write (unit, '(i0)') s%graphs(k)%n_nodes()
   do i = 1, s%graphs(k)%n_nodes()
      write (unit, '(a)') trim(s%graphs(k)%nodes(i))
   end do
   do i = 1, s%graphs(k)%n_nodes()
      write (unit, '(*(es24.16e3,:,1x))') s%graphs(k)%adjacency(i, :)
   end do
end do
close (unit)
end subroutine save_graph_series

!> load a graph series written by save_graph_series
subroutine load_graph_series(filename, s, stat)
character(len=*), intent(in) :: filename
type(graph_series), intent(out) :: s
integer, intent(out), optional :: stat
integer :: unit, ios, i, k, n, ng, nn
character(len=64) :: head
if (present(stat)) stat = 0
open (newunit=unit, file=filename, status='old', action='read', iostat=ios)
if (ios /= 0) then
   call raise_error(skf_io_error, 'cannot open '//filename, stat)
   return
end if
read (unit, '(a)', iostat=ios) head
if (ios /= 0 .or. head(1:13) /= 'GraphSeries 1') then
   close (unit)
   call raise_error(skf_io_error, 'not a saved GraphSeries: '//filename, stat)
   return
end if
read (unit, *) n, ng
allocate (s%observations(n), s%references(n), s%graphs(ng))
do i = 1, n
   read (unit, '(a)') s%observations(i)
end do
if (n > 0) read (unit, *) s%references
do k = 1, ng
   read (unit, *) nn
   allocate (s%graphs(k)%nodes(nn), s%graphs(k)%adjacency(nn, nn))
   do i = 1, nn
      read (unit, '(a)') s%graphs(k)%nodes(i)
   end do
   do i = 1, nn
      read (unit, *) s%graphs(k)%adjacency(i, :)
   end do
end do
close (unit)
if (any(s%references < 0 .or. s%references > ng)) then
   call raise_error(skf_value_error, 'Invalid GraphSeries observation references.', stat)
end if
end subroutine load_graph_series

! ------------------------------------------------------------------------------------------
! dependency exposure (skfolio/portfolio/_utils.py)
! ------------------------------------------------------------------------------------------

!> Portfolio exposure to direct and indirect dependencies on a graph (skfolio
!> dependency_exposure with a Graph). Edges point from an asset to what it depends on;
!> for each reported node d, exposure(d, :) holds (weight, direct, indirect, total): the
!> weight held in d itself, the weight of assets with an edge to d, the weight of assets
!> reaching d in two or more hops (at most max_hops when given) and their sum. Edge weights
!> must be nonnegative. nodes defaults to the graph nodes. NaN weights give NaN rows.
subroutine dependency_exposure(g, asset_names, weights, exposure, nodes, max_hops, &
   out_nodes, stat)
type(graph), intent(in) :: g
character(len=*), intent(in) :: asset_names(:)
real(kind=dp), intent(in) :: weights(:)
real(kind=dp), allocatable, intent(out) :: exposure(:, :)
character(len=*), intent(in), optional :: nodes(:)
integer, intent(in), optional :: max_hops
character(len=label_len), allocatable, intent(out), optional :: out_nodes(:)
integer, intent(out), optional :: stat
type(graph_series) :: s
real(kind=dp), allocatable :: e3(:, :, :)
s = make_graph_series([g], [1])
call dependency_exposure_series(s, asset_names, exposure_3d=e3, weights=weights, &
   nodes=nodes, max_hops=max_hops, out_nodes=out_nodes, stat=stat)
if (allocated(e3)) exposure = e3(1, :, :)
end subroutine dependency_exposure

!> Dependency exposure over a graph series (skfolio dependency_exposure with a GraphSeries):
!> exposure_3d(n_observations, n_nodes, 4) with the columns of dependency_exposure. Give
!> weights(n_assets) for all observations or weights_2d(n_observations, n_assets), whose
!> rows may be entirely NaN. Observations without graph or with NaN weights give NaN.
!> nodes defaults to the union of the graph nodes in order of first appearance.
subroutine dependency_exposure_series(s, asset_names, exposure_3d, weights, weights_2d, &
   nodes, max_hops, out_nodes, stat)
type(graph_series), intent(in) :: s
character(len=*), intent(in) :: asset_names(:)
real(kind=dp), allocatable, intent(out) :: exposure_3d(:, :, :)
real(kind=dp), intent(in), optional :: weights(:), weights_2d(:, :)
character(len=*), intent(in), optional :: nodes(:)
integer, intent(in), optional :: max_hops
character(len=label_len), allocatable, intent(out), optional :: out_nodes(:)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: w(:, :)
character(len=label_len), allocatable :: rep(:), all_nodes(:)
logical, allocatable :: missing_row(:), used(:)
integer, allocatable :: order(:)
integer :: nt, na, t, k, i, j, ierr
if (present(stat)) stat = 0
if (present(max_hops)) then
   if (max_hops < 1) then
      call raise_error(skf_value_error, '`max_hops` must be a positive integer.', stat)
      return
   end if
end if
if (.not. unique_labels(asset_names)) then
   call raise_error(skf_value_error, 'asset_names must be unique.', stat)
   return
end if
nt = s%n_observations()
na = size(asset_names)
allocate (w(nt, na))
if (present(weights)) then
   if (size(weights) /= na) then
      call raise_error(skf_value_error, 'weights must have shape (n_assets,), or '// &
         '(n_observations, n_assets) for a GraphSeries.', stat)
      return
   end if
   w = spread(weights, 1, nt)
else if (present(weights_2d)) then
   if (size(weights_2d, 1) /= nt .or. size(weights_2d, 2) /= na) then
      call raise_error(skf_value_error, 'weights must have shape (n_assets,), or '// &
         '(n_observations, n_assets) for a GraphSeries.', stat)
      return
   end if
   w = weights_2d
else
   call raise_error(skf_value_error, 'weights is required.', stat)
   return
end if
allocate (missing_row(nt))
do t = 1, nt
   missing_row(t) = any(is_nan(w(t, :)))
   if (missing_row(t) .and. .not. all(is_nan(w(t, :)))) then
      call raise_error(skf_value_error, 'weights must be finite or contain an entirely NaN '// &
         'row.', stat)
      return
   end if
end do
! distinct graphs in order of first use
allocate (order(0), used(size(s%graphs)))
used = .false.
do t = 1, nt
   k = s%references(t)
   if (k > 0) then
      if (.not. used(k)) then
         used(k) = .true.
         order = [order, k]
      end if
   end if
end do
allocate (all_nodes(0))
do i = 1, size(order)
   do j = 1, s%graphs(order(i))%n_nodes()
      if (.not. any(all_nodes == s%graphs(order(i))%nodes(j))) &
         all_nodes = [all_nodes, s%graphs(order(i))%nodes(j)]
   end do
end do
if (present(nodes)) then
   if (.not. unique_labels(nodes)) then
      call raise_error(skf_value_error, 'nodes must be unique.', stat)
      return
   end if
   allocate (rep(size(nodes)))
   rep = nodes
   if (size(order) > 0) then
      do i = 1, size(rep)
         if (.not. any(all_nodes == rep(i))) then
            call raise_error(skf_value_error, 'Nodes absent from graphs: '//trim(rep(i))// &
               '.', stat)
            return
         end if
      end do
   end if
else
   if (nt > 0 .and. size(order) == 0) then
      call raise_error(skf_value_error, 'nodes is required when every graph is missing.', &
         stat)
      return
   end if
   rep = all_nodes
end if
allocate (exposure_3d(nt, size(rep), 4))
exposure_3d = nan()
do i = 1, size(order)
   k = order(i)
   call graph_exposure(s%graphs(k), asset_names, w, s%references == k .and. .not. &
      missing_row, rep, max_hops, s%observations, exposure_3d, ierr, stat)
   if (ierr /= 0) return
end do
exposure_3d(:, :, 4) = exposure_3d(:, :, 1) + exposure_3d(:, :, 2) + exposure_3d(:, :, 3)
if (present(out_nodes)) out_nodes = rep
end subroutine dependency_exposure_series

!> skfolio _graph_dependency_exposure for the observations rows sharing graph g
subroutine graph_exposure(g, asset_names, w, rows, rep, max_hops, observations, ex, ierr, &
   stat)
type(graph), intent(in) :: g
character(len=*), intent(in) :: asset_names(:), rep(:), observations(:)
real(kind=dp), intent(in) :: w(:, :)
logical, intent(in) :: rows(:)
integer, intent(in), optional :: max_hops
real(kind=dp), intent(inout) :: ex(:, :, :)
integer, intent(out) :: ierr
integer, intent(out), optional :: stat
integer, allocatable :: apos(:), npos(:), hops(:), r(:)
logical, allocatable :: held(:)
integer :: na, a, t, d, h, nr
ierr = 1
if (any(g%adjacency < 0.0_dp)) then
   call raise_error(skf_value_error, 'dependency_exposure requires nonnegative graph edge '// &
      'weights.', stat)
   return
end if
r = pack([(t, t=1, size(rows))], rows)
nr = size(r)
if (nr == 0) then
   ierr = 0
   return
end if
na = size(asset_names)
allocate (apos(na), npos(size(rep)), held(na))
do a = 1, na
   apos(a) = findloc(g%nodes, asset_names(a), dim=1)
end do
do t = 1, nr
   do a = 1, na
      if (apos(a) == 0 .and. w(r(t), a) /= 0.0_dp) then
         call raise_error(skf_value_error, 'Assets absent from graph at observation '''// &
            trim(observations(r(t)))//''': '//trim(asset_names(a))//'.', stat)
         return
      end if
   end do
end do
do d = 1, size(rep)
   npos(d) = findloc(g%nodes, rep(d), dim=1)
end do
do t = 1, nr
   ex(r(t), :, 1:3) = 0.0_dp
end do
do a = 1, na
   held(a) = any(w(r, a) /= 0.0_dp)
end do
do a = 1, na
   if (.not. held(a)) cycle
   hops = bfs_hops(g%adjacency, apos(a), max_hops)
   do d = 1, size(rep)
      if (npos(d) == 0) cycle
      h = hops(npos(d))
      if (h < 0) cycle
      do t = 1, nr
         select case (h)
         case (0)
            ex(r(t), d, 1) = ex(r(t), d, 1) + w(r(t), a)
         case (1)
            ex(r(t), d, 2) = ex(r(t), d, 2) + w(r(t), a)
         case default
            ex(r(t), d, 3) = ex(r(t), d, 3) + w(r(t), a)
         end select
      end do
   end do
end do
ierr = 0
end subroutine graph_exposure

!> unweighted shortest-path hop counts from node src along directed edges (non-zero
!> adjacency entries); -1 for unreachable nodes or nodes beyond max_hops (scipy dijkstra
!> with unweighted=True and limit=max_hops)
function bfs_hops(adj, src, max_hops) result(hops)
real(kind=dp), intent(in) :: adj(:, :)
integer, intent(in) :: src
integer, intent(in), optional :: max_hops
integer, allocatable :: hops(:)
integer, allocatable :: queue(:)
integer :: n, head, tail, u, v, limit
n = size(adj, 1)
limit = huge(1)
if (present(max_hops)) limit = max_hops
allocate (hops(n), queue(n))
hops = -1
hops(src) = 0
head = 1
tail = 1
queue(1) = src
do while (head <= tail)
   u = queue(head)
   head = head + 1
   if (hops(u) >= limit) cycle
   do v = 1, n
      if (adj(u, v) /= 0.0_dp .and. hops(v) < 0) then
         hops(v) = hops(u) + 1
         tail = tail + 1
         queue(tail) = v
      end if
   end do
end do
end function bfs_hops

!> whether two graphs have the same nodes and edge weights
pure logical function same_graph(a, b)
type(graph), intent(in) :: a, b
same_graph = .false.
if (size(a%nodes) /= size(b%nodes)) return
if (any(a%nodes /= b%nodes)) return
same_graph = all(a%adjacency == b%adjacency)
end function same_graph

!> whether the labels are unique
pure logical function unique_labels(a)
character(len=*), intent(in) :: a(:)
integer :: i
unique_labels = .true.
do i = 2, size(a)
   if (any(a(1:i - 1) == a(i))) then
      unique_labels = .false.
      return
   end if
end do
end function unique_labels

end module skf_graph

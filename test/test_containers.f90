!> Tests of skf_asset_panel and skf_graph (AssetPanel, Graph, GraphSeries, concat and
!> dependency_exposure) against skfolio (reference values from tools/ref_containers.py).
program test_containers
use skf_kinds, only: dp, nan, is_nan, set_warnings
use skf_io, only: frame, label_len
use skf_asset_panel
use skf_graph
use skf_test_utils, only: load_reference, ref, ref_matrix, check, check_true, finish_tests
implicit none
integer, parameter :: nt = 12, na = 4
character(len=label_len) :: obs(nt), assets(na), nodes(6)
character(len=label_len), allocatable :: lab2(:, :), lo(:), la(:), fnames(:), levs(:), &
   src(:), tgt(:), outn(:)
character(len=:), allocatable :: fn(:), info, expected_info
real(kind=dp), allocatable :: price(:, :), volume(:, :), expo(:, :, :), v(:, :), v3(:, :, :), &
   lv(:, :), adj(:, :), gw(:), ex(:, :), ex3(:, :, :), w2(:, :), mp(:), ew(:)
integer, allocatable :: sector(:, :), nent(:)
logical, allocatable :: active(:, :), estimation(:, :), lest(:)
type(asset_panel) :: panel, p, parts(3), c
type(frame) :: d
type(graph) :: g, g2
type(graph_series) :: series, s2, cs
integer :: i, stat, n_removed

call load_reference('test/reference_containers.txt')
call set_warnings(.false.)
do i = 1, nt
   write (obs(i), '(a,i2.2)') '2024-01-', i
end do
assets = [character(len=label_len) :: 'AAA', 'BBB', 'CCC', 'DDD']
active = ref_matrix('active', na) > 0.5_dp
estimation = ref_matrix('estimation', na) > 0.5_dp
price = ref_matrix('price', na)
volume = ref_matrix('volume', na)
sector = nint(ref_matrix('sector', na))
expo = reshape(ref('expo'), [nt, na, 3], order=[3, 2, 1])

panel = make_panel()
call check_true('n_obs', panel%n_observations() == nt .and. panel%n_assets() == na .and. &
   panel%n_fields() == 4)
fn = panel%keys()
call check_true('keys', fn(1) == 'price' .and. fn(4) == 'expo')
call check_true('has_field', panel%has_field('sector') .and. .not. panel%has_field('foo'))

! describe and info
d = panel%describe()
call check('describe', reshape(transpose(d%values), [8]))
call panel%describe_by('sector', fnames, levs, nent, mp)
call check('describe_by', reshape(transpose(reshape([real(nent, dp), mp], [size(mp), 2])), &
   [2*size(mp)]))
call check_true('describe_by_labels', fnames(1) == 'price' .and. levs(4) == 'Energy')
info = panel%info()
expected_info = read_text('test/reference_containers_info.txt')
call check_true('info', info == expected_info)
if (info /= expected_info) then
   print '(a)', info
   print '(a)', expected_info
end if

! fills
p = make_panel()
call p%ffill(['price'])
call check('ffill', flat(p%get_values('price')))
p = make_panel()
call p%bfill(['price'], limit=1)
call check('bfill1', flat(p%get_values('price')))
p = make_panel()
call p%ffill(['price'], limit=1)
call check('ffill1', flat(p%get_values('price')))

! align active mask
p = make_panel()
n_removed = p%align_active_mask_to(['price'])
call check('align_n', [real(n_removed, dp)])
call check('align_active', flat(merge(1.0_dp, 0.0_dp, p%active_mask)))
call check('align_estimation', flat(merge(1.0_dp, 0.0_dp, p%estimation_mask)))
call check('align_volume', flat(p%get_values('volume')))
call check('align_sector', flat(p%get_values('sector')))
call check('align_expo', reshape(reshape(p%get_values_3d('expo'), [3, na, nt], &
   order=[3, 2, 1]), [nt*na*3]))

! masks
p = make_panel()
active = p%active_mask
estimation = p%estimation_mask
active(11, 1) = .false.
estimation(12, 2) = .false.
call p%set_masks(active, estimation)
call check('edit_price', flat(p%get_values('price')))
call check('edit_volume', flat(p%get_values('volume')))
call check('edit_sector', flat(p%get_values('sector')))
call check('edit_estimation', flat(merge(1.0_dp, 0.0_dp, p%estimation_mask)))
active = ref_matrix('active', na) > 0.5_dp
estimation = ref_matrix('estimation', na) > 0.5_dp

! selections
p = panel%sel(observation_start='2024-01-03', observation_stop='2024-01-07', &
   assets=['CCC', 'AAA'])
call check('sel_price', flat(p%get_values('price')))
call check('sel_active', flat(merge(1.0_dp, 0.0_dp, p%active_mask)))
p = panel%isel(observations=[2, 5, -1], assets=[1, 3])
call check('isel_volume', flat(p%get_values('volume')))
p = panel%drop(observations=['2024-01-02'], assets=['BBB'])
call check('drop_price', flat(p%get_values('price')))
call check_true('drop_labels', size(p%observations) == nt - 1 .and. p%asset_names(2) == 'CCC')
v3 = panel%sel_3d('expo', labels=['size', 'mom '])
call check('sel3d_labels', flat3(v3))
v3 = panel%sel_3d('expo', groups=['style'])
call check('sel3d_groups', flat3(v3))
p = panel%sel(fields=['sector', 'price '])
call check_true('sel_fields', p%n_fields() == 2 .and. p%fields(1)%name == 'sector')
p = panel%sel(observations=['2024-01-01'], assets=['AAA'], stat=stat)
call check_true('sel_inactive_error', stat == 0)
p = panel%sel(observations=['2024-01-01'], assets=['DDD'], stat=stat)
call check_true('sel_all_inactive_error', stat /= 0)
lab2 = panel%decode_categorical_field('sector')
levs = [character(len=label_len) :: 'Tech', 'Energy', 'Health']
call check_true('decode', lab2(1, 4) == 'MISSING' .and. lab2(1, 1) == levs(sector(1, 1) + 1))

! concat
parts(1) = panel%isel(observations=[(i, i=1, 5)])
parts(2) = panel%isel(observations=[(i, i=6, 9)])
parts(3) = panel%isel(observations=[(i, i=10, 12)])
c = concat(parts)
v = c%get_values('price')
call check('concat_equal', [merge(1.0_dp, 0.0_dp, all(v == price .or. &
   (is_nan(v) .and. is_nan(price))))])
call check_true('concat_masks', all(c%active_mask .eqv. panel%active_mask) .and. &
   all(c%estimation_mask .eqv. panel%estimation_mask))
parts(2) = parts(2)%drop(assets=['BBB'])
c = concat(parts, stat=stat)
call check_true('concat_assets_error', stat /= 0)

! long format
call panel%to_long(lo, la, fn, lv, lest, fields=['price ', 'volume', 'sector'])
call check('long_values', reshape(transpose(lv), [size(lv)]))
call check('long_estimation', merge(1.0_dp, 0.0_dp, lest))
call check_true('long_labels', lo(1) == obs(1) .and. la(4) == 'AAA')
d = panel%to_frame('volume', ['BBB'])
call check('to_frame', d%values(:, 1), expected=volume(:, 2))

! field validation
call panel%add_2d_field('bad', volume, stat=stat)
call check_true('policy_error', stat /= 0)
call panel%add_2d_field('vol2', volume, inactive_policy=inactive_zero, stat=stat)
call check_true('add_2d', stat == 0 .and. panel%n_fields() == 5)
call panel%add_2d_field('CON.x', volume, inactive_policy=inactive_ignore, stat=stat)
call check_true('reserved_name', stat /= 0)
call panel%set_values('sector', volume, stat=stat)
call check_true('raw_replace_error', stat /= 0)
call panel%rename(['vol2'], ['vol3'])
call check_true('rename', panel%has_field('vol3') .and. .not. panel%has_field('vol2'))
call panel%rename(['vol3'], ['price'], stat=stat)
call check_true('rename_conflict', stat /= 0)
call panel%delete_field('vol3')
call check_true('delete', panel%n_fields() == 4)

! save and load
call save_asset_panel('build/test_containers_panel.txt', panel)
call load_asset_panel('build/test_containers_panel.txt', p)
v = p%get_values('price')
call check_true('load_price', all(v == price .or. (is_nan(v) .and. is_nan(price))))
call check_true('load_masks', all(p%active_mask .eqv. panel%active_mask) .and. &
   all(p%estimation_mask .eqv. panel%estimation_mask))
call check_true('load_sector', all(p%get_codes('sector') == sector))
v3 = p%get_values_3d('expo')
call check_true('load_expo', all(v3 == expo .or. (is_nan(v3) .and. is_nan(expo))))
call check_true('load_meta', p%fields(4)%third_axis_groups(3) == 'size' .and. &
   p%fields(2)%inactive_policy == inactive_zero .and. p%fields(3)%levels(2) == 'Energy')
call load_asset_panel('build/test_containers_panel.txt', p, fields=['volume'])
call check_true('load_fields', p%n_fields() == 1)

! graphs
nodes = [character(len=label_len) :: 'AAA', 'BBB', 'CCC', 'DDD', 'X', 'Y']
adj = ref_matrix('adj', 6)
g = make_graph(adj, nodes)
call check('g_n_edges', [real(g%n_edges(), dp)])
call g%edges(src, tgt, ew)
call check_true('g_edges', src(1) == 'AAA' .and. tgt(1) == 'X' .and. ew(4) == 2.0_dp)
gw = ref('gw')
call dependency_exposure(g, assets, gw, ex)
call check('dep', flat(ex))
call dependency_exposure(g, assets, gw, ex, nodes=['Y  ', 'X  ', 'AAA'], max_hops=2, &
   out_nodes=outn)
call check('dep_hops', flat(ex))
call check_true('dep_nodes', outn(1) == 'Y')
g2 = graph_from_edges(['AAA', 'BBB', 'DDD'], ['BBB', 'CCC', 'X  '], [1.0_dp, 1.0_dp, 1.0_dp], &
   ['AAA', 'BBB', 'CCC', 'DDD', 'X  '])
call check('g2_adj', flat(g2%adjacency))
g2 = graph_from_edges(['AAA', 'AAA'], ['BBB', 'BBB'], [1.0_dp, 1.0_dp], ['AAA', 'BBB'], stat)
call check_true('dup_edges', stat /= 0)
g2 = graph_from_edges(['AAA', 'BBB', 'DDD'], ['BBB', 'CCC', 'X  '], [1.0_dp, 1.0_dp, 1.0_dp], &
   ['AAA', 'BBB', 'CCC', 'DDD', 'X  '])
w2 = ref_matrix('W2', na)
series = make_graph_series([g, g2], [1, 0, 2, 1, 2], ['2024-01-01', '2024-01-02', &
   '2024-01-03', '2024-01-04', '2024-01-05'])
call check_true('series_n', series%n_observations() == 5 .and. series%n_graphs() == 2)
call dependency_exposure_series(series, assets, ex3, weights_2d=w2)
call check('dep_series_shape', [real(size(ex3, 1)*size(ex3, 2), dp)])
where (is_nan(ex3)) ex3 = -999.0_dp
call check('dep_series', series_flat(ex3))
s2 = series%select([3, 4, 5])
call dependency_exposure_series(s2, assets, ex3, weights_2d=w2(3:, :), nodes=['X  ', 'CCC'])
where (is_nan(ex3)) ex3 = -999.0_dp
call check('dep_series_nodes', series_flat(ex3))
cs = concat([series%select([1, 2]), series%select([4, 5])])
call check('concat_series_missing', merge(1.0_dp, 0.0_dp, cs%missing_mask()))
call check_true('concat_series_graphs', size(cs%graphs) == 2 .and. cs%n_graphs() == 2)
g2 = cs%get(-1)
call check_true('series_get', g2%n_nodes() == 5)
call save_graph_series('build/test_containers_series.txt', series)
call load_graph_series('build/test_containers_series.txt', cs)
call check_true('series_load', all(cs%references == series%references) .and. &
   all(cs%graphs(1)%adjacency == adj) .and. cs%observations(5) == '2024-01-05')
adj(1, 2) = -1.0_dp
g = make_graph(adj, nodes)
call dependency_exposure(g, assets, gw, ex, stat=stat)
call check_true('dep_negative', stat /= 0)

call finish_tests('test_containers')

contains

function make_panel() result(pn)
type(asset_panel) :: pn
pn = make_asset_panel([field_2d('price', price), &
   field_2d('volume', volume, inactive_policy=inactive_zero), &
   field_categorical('sector', sector, ['Tech  ', 'Energy', 'Health']), &
   field_3d('expo', expo, 'factor', ['mom ', 'val ', 'size'], ['style', 'style', 'size ' &
   ])], obs, assets, active, estimation)
end function make_panel

!> row-major flattening (numpy ravel)
function flat(a) result(x)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), allocatable :: x(:)
x = reshape(transpose(a), [size(a)])
end function flat

function flat3(a) result(x)
real(kind=dp), intent(in) :: a(:, :, :)
real(kind=dp), allocatable :: x(:)
x = reshape(reshape(a, [size(a, 3), size(a, 2), size(a, 1)], order=[3, 2, 1]), [size(a)])
end function flat3

!> dependency exposures (n_obs, n_nodes, 4) in the row order of skfolio's MultiIndex frame
function series_flat(a) result(x)
real(kind=dp), intent(in) :: a(:, :, :)
real(kind=dp), allocatable :: x(:)
x = flat3(a)
end function series_flat

function read_text(filename) result(s)
character(len=*), intent(in) :: filename
character(len=:), allocatable :: s
character(len=1000) :: line
integer :: unit, ios, n
s = ''
open (newunit=unit, file=filename, status='old', action='read')
do
   read (unit, '(a)', iostat=ios) line
   if (ios /= 0) exit
   n = len_trim(line)
   if (n > 0) then
      if (line(n:n) == achar(13)) n = n - 1
   end if
   s = s//line(1:n)//new_line('a')
end do
close (unit)
end function read_text

end program test_containers

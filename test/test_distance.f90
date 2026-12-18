!> Tests of skf_distance, skf_cluster and skf_seriation against skfolio's distance
!> estimators, HierarchicalClustering (scipy linkage) and seriation estimators.
program test_distance
use skf_kinds, only: dp, nan
use skf_io, only: frame
use skf_datasets, only: load_sp500_dataset
use skf_preprocessing, only: prices_to_returns
use skf_distance, only: pearson_distance, kendall_distance, spearman_distance, &
   covariance_distance, distance_correlation, mutual_information, graph_distance, &
   base_distance, nbins_knuth
use skf_covariance, only: ledoit_wolf
use skf_cluster, only: hierarchical_clustering, fcluster_maxclust, optimal_leaf_ordering, &
   linkage_single, linkage_complete, linkage_average, linkage_weighted, linkage_centroid, &
   linkage_median, linkage_ward, linkage_method_name
use skf_seriation, only: hierarchical_seriation, spectral_seriation
use skf_test_utils, only: load_reference, ref, ref_matrix, check, finish_tests
implicit none
type(frame) :: prices, ret
real(kind=dp), allocatable :: x(:, :), xs(:, :), cov(:, :), d(:, :), dk(:, :), dn(:, :), &
   adj(:, :), xc(:, :)
type(pearson_distance) :: pd
type(kendall_distance) :: kd
type(spearman_distance) :: sd
type(covariance_distance) :: cd
type(distance_correlation) :: dc
type(mutual_information) :: mi
type(graph_distance) :: gd
type(hierarchical_clustering) :: hc
type(hierarchical_seriation) :: hs
type(spectral_seriation) :: ss
integer :: i0, n, m, k, j
integer, parameter :: methods(7) = [linkage_single, linkage_complete, linkage_average, &
   linkage_weighted, linkage_centroid, linkage_median, linkage_ward]
integer, parameter :: ks(5) = [1, 3, 7, 19, 20]
character(len=8) :: buf
call load_reference('test/reference_distance.txt')
call load_sp500_dataset(prices)
i0 = findloc(prices%index >= '2018-01-01', .true., dim=1)
prices%index = prices%index(i0:)
prices%values = prices%values(i0:, :)
call prices_to_returns(prices, ret)
x = ret%values
n = size(x, 1)
m = size(x, 2)
call check('shape', [real(n, dp), real(m, dp)])
xs = x(n - 399:, :)

call pd%fit(x)
call check_dist('pearson', pd)
pd = pearson_distance(absolute=.true., power=1.5_dp)
call pd%fit(x)
call check_dist('pearson_abs', pd)
pd = pearson_distance(power=2.0_dp)
call pd%fit(x)
call check_dist('pearson_sq', pd)
call kd%fit(x)
call check_dist('kendall', kd)
kd = kendall_distance(absolute=.true.)
call kd%fit(x)
call check_dist('kendall_abs', kd)
call sd%fit(x)
call check_dist('spearman', sd)
sd = spearman_distance(power=3.0_dp)
call sd%fit(x)
call check_dist('spearman_p3', sd)
call cd%fit(x)
call check_dist('cov_gerber', cd)
cd = covariance_distance(absolute=.true.)
allocate (cd%covariance_estimator, source=ledoit_wolf())
call cd%fit(x)
call check_dist('cov_lw', cd)
xc = x
do j = 1, m
   xc(:, j) = xc(:, j) - sum(xc(:, j))/n
end do
cov = matmul(transpose(xc), xc)/(n - 1)
cov(4, :) = nan()
cov(:, 4) = nan()
cd = covariance_distance(precomputed=.true.)
call cd%fit(cov)
call check_dist('cov_pre', cd)
call dc%fit(xs)
call check_dist('dcorr', dc)
call mi%fit(x)
call check_dist('mi', mi)
mi = mutual_information(normalize=.false., n_bins=12)
call mi%fit(x)
call check_dist('mi_raw', mi)
mi = mutual_information(n_bins_method=nbins_knuth)
call mi%fit(xs)
call check_dist('mi_knuth', mi)

! graph distance
allocate (gd%adjacency(5, 5))
gd%adjacency = 0.0_dp
gd%adjacency(1, 4) = 1.0_dp
gd%adjacency(2, 4) = 3.0_dp
gd%adjacency(2, 5) = 1.0_dp
gd%adjacency(3, 5) = 1.0_dp
gd%asset_nodes = [1, 2, 3]
call gd%fit(x(1:1, 1:3))
call check_dist('graph1', gd)
adj = ref_matrix('graph2_adj', 8)
gd = graph_distance(adjacency=adj, asset_nodes=[1, 3, 7, 6, 0])
call gd%fit(x(1:1, 1:5))
call check_dist('graph2', gd)
gd = graph_distance(adjacency=adj, asset_nodes=[1, 3, 7, 6, 0], max_hops=3, decay=0.7_dp)
call gd%fit(x(1:1, 1:5))
call check_dist('graph2_h3', gd)
gd = graph_distance(adjacency=adj, asset_nodes=[1, 3, 7, 6, 0], normalize_adjacency=.false.)
call gd%fit(x(1:1, 1:5))
call check_dist('graph2_nn', gd)
gd = graph_distance(adjacency=adj, asset_nodes=[1, 3, 7, 6, 0], max_hops=1)
call gd%fit(x(1:1, 1:5))
call check_dist('graph2_h1', gd)

! hierarchical clustering
pd = pearson_distance()
call pd%fit(x)
d = pd%distance
do k = 1, size(methods)
   hc = hierarchical_clustering(linkage_method=methods(k))
   call hc%fit(d)
   buf = linkage_method_name(methods(k))
   call check('hc_'//trim(buf)//'_linkage', flat(hc%linkage_matrix))
   call check('hc_'//trim(buf)//'_labels', real(hc%labels, dp))
   call check('hc_'//trim(buf)//'_nclusters', [real(hc%n_clusters, dp)])
   call check('hc_'//trim(buf)//'_olo', flat(optimal_leaf_ordering(hc%linkage_matrix, &
      hc%condensed_distance)))
   do j = 1, size(ks)
      write (buf, '(i0)') ks(j)
      call check('hc_'//linkage_method_name(methods(k))//'_fcluster'//trim(buf), &
         real(fcluster_maxclust(hc%linkage_matrix, ks(j)), dp))
   end do
end do
hc = hierarchical_clustering(max_clusters=5, linkage_method=linkage_average)
call hc%fit(d)
call check('hc_max5_labels', real(hc%labels, dp))
kd = kendall_distance(absolute=.true.)
call kd%fit(x)
dk = kd%distance
hc = hierarchical_clustering(linkage_method=linkage_complete)
call hc%fit(dk)
call check('hc_kendall_linkage', flat(hc%linkage_matrix))
call check('hc_kendall_labels', real(hc%labels, dp))

! seriation
call hs%fit(d)
call check('ser_hier_order', real(hs%ordering - 1, dp))
call check('ser_hier_linkage', flat(hs%ordered_linkage_matrix))
hs = hierarchical_seriation(optimal_ordering=.false.)
call hs%fit(d)
call check('ser_hier_noopt_order', real(hs%ordering - 1, dp))
hs = hierarchical_seriation()
allocate (hs%hierarchical_clustering_estimator)
hs%hierarchical_clustering_estimator%linkage_method = linkage_single
call hs%fit(dk)
call check('ser_hier_single_order', real(hs%ordering - 1, dp))
dn = d
dn(6, :) = nan()
dn(:, 6) = nan()
hs = hierarchical_seriation()
call hs%fit(dn)
call check('ser_hier_nan_order', real(hs%ordering - 1, dp))
call ss%fit(d)
call check('ser_spec_order', real(ss%ordering - 1, dp))
call check('ser_spec_coord', ss%coordinates, atol=1.0e-9_dp, rtol=1.0e-7_dp)
call check('ser_spec_mult', [real(ss%eigenvalue_multiplicity, dp)])
call check('ser_spec_gap', [ss%spectral_gap], rtol=1.0e-7_dp)
pd = pearson_distance()
call pd%fit(x(1:300, :))
call ss%partial_fit(pd%distance)
call check('ser_spec_pf_order', real(ss%ordering - 1, dp))
call check('ser_spec_pf_coord', ss%coordinates, atol=1.0e-9_dp, rtol=1.0e-7_dp)
ss = spectral_seriation()
call ss%fit(dn)
call check('ser_spec_nan_order', real(ss%ordering - 1, dp))
call check('ser_spec_nan_coord', ss%coordinates, atol=1.0e-9_dp, rtol=1.0e-7_dp)
call finish_tests('test_distance')
contains
function flat(a) result(v)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), allocatable :: v(:)
v = reshape(transpose(a), [size(a)])
end function flat
subroutine check_dist(name, est)
character(len=*), intent(in) :: name
class(base_distance), intent(in) :: est
call check(name//'_codep', flat(est%codependence))
call check(name//'_dist', flat(est%distance), atol=1.0e-7_dp)
end subroutine check_dist
end program test_distance

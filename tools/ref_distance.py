"""Reference values for test/test_distance.f90: distances, hierarchical clustering and
seriation (skfolio.distance, skfolio.cluster, skfolio.seriation)."""
import numpy as np
import pandas as pd
import scipy.cluster.hierarchy as sch
from ref_common import Ref, sp500_returns
from skfolio.cluster import HierarchicalClustering, LinkageMethod
from skfolio.containers import Graph, GraphSeries
from skfolio.distance import (CovarianceDistance, DistanceCorrelation, GraphDistance,
                              KendallDistance, MutualInformation, NBinsMethod,
                              PearsonDistance, SpearmanDistance)
from skfolio.moments import LedoitWolf
from skfolio.seriation import HierarchicalSeriation, SpectralSeriation

r = Ref("reference_distance.txt")
X = sp500_returns(start="2018-01-01").values
r.put("shape", X.shape)


def put_dist(name, est, x=X, **kw):
    est.fit(x, **kw)
    r.put(name + "_codep", est.codependence_)
    r.put(name + "_dist", est.distance_)


put_dist("pearson", PearsonDistance())
put_dist("pearson_abs", PearsonDistance(absolute=True, power=1.5))
put_dist("pearson_sq", PearsonDistance(power=2))
put_dist("kendall", KendallDistance())
put_dist("kendall_abs", KendallDistance(absolute=True))
put_dist("spearman", SpearmanDistance())
put_dist("spearman_p3", SpearmanDistance(power=3))
put_dist("cov_gerber", CovarianceDistance())
put_dist("cov_lw", CovarianceDistance(covariance_estimator=LedoitWolf(), absolute=True))
cov = np.cov(X.T)
cov[3, :] = np.nan
cov[:, 3] = np.nan
put_dist("cov_pre", CovarianceDistance(covariance_estimator="precomputed"), x=cov)
Xs = X[-400:]
put_dist("dcorr", DistanceCorrelation(), x=Xs)
put_dist("mi", MutualInformation())
put_dist("mi_raw", MutualInformation(normalize=False, n_bins=12))
put_dist("mi_knuth", MutualInformation(n_bins_method=NBinsMethod.KNUTH), x=Xs)

# graph distance: docstring example and a random graph
Xg = pd.DataFrame({"A": [0.01], "B": [-0.02], "C": [0.03]})
graph = Graph.from_edges([("A", "Supplier 1", 1), ("B", "Supplier 1", 3),
                          ("B", "Supplier 2", 1), ("C", "Supplier 2", 1)],
                         nodes=["A", "B", "C", "Supplier 1", "Supplier 2"])
gd = GraphDistance().fit(Xg, graphs=GraphSeries([graph], observations=Xg.index))
r.put("graph1_codep", gd.codependence_)
r.put("graph1_dist", gd.distance_)
rng = np.random.default_rng(3)
nodes = [f"N{i}" for i in range(8)]
adj = rng.uniform(size=(8, 8)) * (rng.uniform(size=(8, 8)) < 0.4)
np.fill_diagonal(adj, 0)
adj[6, :] = 0  # node without dependencies
edges = [(nodes[i], nodes[j], adj[i, j]) for i in range(8) for j in range(8) if adj[i, j] > 0]
graph = Graph.from_edges(edges, nodes=nodes)
r.put("graph2_adj", adj)
Xg = pd.DataFrame(np.zeros((1, 5)), columns=["N0", "N2", "N6", "N5", "ZZ"])
for name, kw in [("graph2", {}), ("graph2_h3", dict(max_hops=3, decay=0.7)),
                 ("graph2_nn", dict(normalize_adjacency=False)),
                 ("graph2_h1", dict(max_hops=1))]:
    gd = GraphDistance(**kw).fit(Xg, graphs=GraphSeries([graph], observations=Xg.index))
    r.put(name + "_codep", gd.codependence_)
    r.put(name + "_dist", gd.distance_)

# hierarchical clustering
D = PearsonDistance().fit(X).distance_
for m in LinkageMethod:
    hc = HierarchicalClustering(linkage_method=m).fit(D)
    r.put(f"hc_{m.value}_linkage", hc.linkage_matrix_)
    r.put(f"hc_{m.value}_labels", hc.labels_)
    r.put(f"hc_{m.value}_nclusters", hc.n_clusters_)
    r.put(f"hc_{m.value}_olo", sch.optimal_leaf_ordering(hc.linkage_matrix_,
                                                         hc.condensed_distance_))
    for k in [1, 3, 7, 19, 20]:
        r.put(f"hc_{m.value}_fcluster{k}", sch.fcluster(hc.linkage_matrix_, k, "maxclust"))
hc = HierarchicalClustering(max_clusters=5, linkage_method=LinkageMethod.AVERAGE).fit(D)
r.put("hc_max5_labels", hc.labels_)
Dk = KendallDistance(absolute=True).fit(X).distance_
hc = HierarchicalClustering(linkage_method=LinkageMethod.COMPLETE).fit(Dk)
r.put("hc_kendall_linkage", hc.linkage_matrix_)
r.put("hc_kendall_labels", hc.labels_)

# seriation
s = HierarchicalSeriation().fit(D)
r.put("ser_hier_order", s.ordering_)
r.put("ser_hier_linkage", s.ordered_linkage_matrix_)
s = HierarchicalSeriation(optimal_ordering=False).fit(D)
r.put("ser_hier_noopt_order", s.ordering_)
s = HierarchicalSeriation(hierarchical_clustering_estimator=HierarchicalClustering(
    linkage_method=LinkageMethod.SINGLE)).fit(Dk)
r.put("ser_hier_single_order", s.ordering_)
Dn = D.copy()
Dn[5, :] = np.nan
Dn[:, 5] = np.nan
s = HierarchicalSeriation().fit(Dn)
r.put("ser_hier_nan_order", s.ordering_)
s = SpectralSeriation().fit(D)
r.put("ser_spec_order", s.ordering_)
r.put("ser_spec_coord", s.coordinates_)
r.put("ser_spec_mult", s.eigenvalue_multiplicity_)
r.put("ser_spec_gap", s.spectral_gap_)
s.partial_fit(PearsonDistance().fit(X[:300]).distance_)
r.put("ser_spec_pf_order", s.ordering_)
r.put("ser_spec_pf_coord", s.coordinates_)
s = SpectralSeriation().fit(Dn)
r.put("ser_spec_nan_order", s.ordering_)
r.put("ser_spec_nan_coord", s.coordinates_)
r.save()

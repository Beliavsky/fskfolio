"""Reference values for test/test_stats.f90: skfolio.utils.stats."""
import numpy as np
import scipy.cluster.hierarchy as sch
import scipy.spatial.distance as scd

from ref_common import Ref, sp500_returns
import skfolio.utils.stats as st

r = Ref("reference_stats.txt")
X = sp500_returns().values[-750:]
r.put("x_shape", X.shape)

# conversions
cov = np.cov(X, rowvar=False)
corr, std = st.cov_to_corr(cov)
r.put("corr", corr)
r.put("std", std)
r.put("corr_to_cov", st.corr_to_cov(corr, std))

# nearest positive definite covariance of a non-PD matrix
a = np.array(
    [
        [1.0, 0.9, 0.7, -0.4],
        [0.9, 1.0, 0.95, 0.2],
        [0.7, 0.95, 1.0, 0.6],
        [-0.4, 0.2, 0.6, 1.0],
    ]
)
s = np.array([0.1, 0.2, 0.15, 0.3])
bad = a * np.outer(s, s)
r.put("bad_cov", bad)
r.put("nearest_clip", st.cov_nearest(bad))
r.put("nearest_higham", st.cov_nearest(bad, higham=True))
r.put("nearest_unchanged", st.cov_nearest(cov))
x15 = X[-15:]
cov15 = np.cov(x15, rowvar=False)
r.put("nearest_singular", st.cov_nearest(cov15))
r.put("nearest_singular_higham", st.cov_nearest(cov15, higham=True))
r.put(
    "checks",
    [
        st.is_cholesky_dec(cov),
        st.is_cholesky_dec(bad),
        st.is_positive_definite(cov),
        st.is_positive_definite(bad),
        st.is_positive_semidefinite(cov15, atol=1e-12),
        st.is_positive_semidefinite(bad),
    ],
)
r.put("safe_cholesky_singular", st.safe_cholesky(cov15))

# bins
r.put("n_bins", [st.n_bins_freedman(X[:, 0]), st.n_bins_knuth(X[:, 0]),
                 st.n_bins_freedman(X[:100, 3]), st.n_bins_knuth(X[:100, 3])])

# optimal number of clusters
dist = np.sqrt(0.5 * (1 - corr))
np.fill_diagonal(dist, 0)
link = sch.linkage(scd.squareform(dist, checks=False), method="ward")
r.put("distance", dist)
r.put("linkage", link)
r.put("n_clusters", [st.compute_optimal_n_clusters(dist, link)])
link2 = sch.linkage(scd.squareform(dist, checks=False), method="single")
r.put("linkage_single", link2)
r.put("n_clusters_single", [st.compute_optimal_n_clusters(dist, link2)])

# relative weight deviation
w0 = np.array([0.05, 0.3, 0.1, 0.25, 0.2, 0.1])
lo = np.full(6, 0.08)
hi = np.full(6, 0.22)
r.put("rel_dev", st.minimize_relative_weight_deviation(w0, lo, hi))
lo2 = np.array([0.0, 0.0, 0.15, 0.0, 0.0, 0.0])
hi2 = np.array([1.0, 0.25, 1.0, 1.0, 0.15, 1.0])
r.put("rel_dev2", st.minimize_relative_weight_deviation(w0, lo2, hi2))

# combinatorics and matrices
r.put("combination", st.combination_by_index(1234, 20, 5))
r.put("combination_last", st.combination_by_index(15503, 20, 5))
r.put("step_up_43", st.symmetric_step_up_matrix(4, 3))
r.put("step_up_34", st.symmetric_step_up_matrix(3, 4))
r.put("commutation", st.commutation_matrix(np.zeros((2, 3))).toarray())
m = cov[:4, :4]
b = X[:4, :3]
r.put("inverse_multiply", st.inverse_multiply(m, b))
r.put("multiply_by_inverse", st.multiply_by_inverse(b.T, m))

# distances
mean = X[:500].mean(axis=0)
r.put("mahalanobis", st.squared_mahalanobis_dist(X[500:510], cov, mean=mean))
r.put("mahalanobis_1d", [st.squared_mahalanobis_dist(X[600], cov)])
r.put("std_euclid", [st.squared_standardized_euclidean_dist(X[600], cov)])
r.put("inv_vol", st.inverse_volatility_weights(cov))
r.put("safe_divide", st.safe_divide(np.array([1.0, 2.0, 3.0, 0.0]),
                                    np.array([2.0, 0.0, 1e-9, 0.0]), fill_value=-1.0,
                                    atol=1e-6))

# cross-sectional statistics
xa = X[:30, :].copy()
xb = X[30:60, :].copy()
xa[3, 2] = np.nan
xb[5, 2] = np.nan
xa[7, 9] = np.nan
wts = np.linspace(0.5, 2.0, 20)
r.put("cs_a", np.nan_to_num(xa, nan=-999.0))
r.put("cs_b", np.nan_to_num(xb, nan=-999.0))
r.put("pearson_1d", [st.cs_pearson_correlation(xa[3], xb[3])])
r.put("pearson_1d_w", [st.cs_pearson_correlation(xa[3], xb[3], weights=wts)])
r.put("pearson_axis1", st.cs_pearson_correlation(xa, xb, axis=1))
r.put("pearson_axis1_w", st.cs_pearson_correlation(xa, xb, weights=wts, axis=1))
r.put("pearson_axis0", st.cs_pearson_correlation(xa, xb, axis=0))
b3 = np.stack([xb, xb ** 2, -xa], axis=2)
r.put("pearson_3d", st.cs_pearson_correlation(xa, b3, axis=1))
r.put("pearson_3d_w", st.cs_pearson_correlation(xa, b3, weights=wts, axis=1))
ties = np.array([3.0, 1.0, 2.0, 3.0, np.nan, 1.0, 5.0])
r.put("rank_ties", st.cs_rank(ties))
r.put("rank_axis1", st.cs_rank(np.round(xa[:5] * 100), axis=1))
r.put("spearman_axis1", st.cs_spearman_correlation(xa, xb, axis=1))
r.put("spearman_1d", [st.cs_spearman_correlation(xa[3], xb[3])])

xf = X[:40, :3].copy()
xf[5, 1] = np.nan
xf[10:13, 2] = np.nan
r.put("forward_mean", np.nan_to_num(st._forward_mean_return(xf, horizon=5, lag=1), nan=-999.0))
r.put("forward_mean_h1l0", np.nan_to_num(st._forward_mean_return(xf, horizon=1, lag=0),
                                         nan=-999.0))
caps = np.abs(X[:40, :3]) * 100 + 1.0
r.put("market_returns", st._market_returns(np.nan_to_num(xf, nan=0.0) + np.where(
    np.isnan(xf), np.nan, 0.0), caps))
r.save()

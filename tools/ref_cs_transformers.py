"""Reference values for test/test_cs_transformers.f90 (cross-sectional transformers)."""
import numpy as np

from ref_common import Ref
from skfolio.preprocessing import (CSGaussianRankScaler, CSPercentileRankScaler, CSStandardScaler,
                                   CSTanhShrinker, CSWinsorizer)

r = Ref("reference_cs_transformers.txt")
rng = np.random.default_rng(3)
n, m = 6, 25
X = rng.standard_t(3, size=(n, m))
X[1, 3] = np.nan
X[2, :5] = np.nan
X[4, 7] = 8.0
W = rng.uniform(0, 2, size=(n, m))
W[:, 10] = 0.0
G = rng.integers(0, 3, size=(n, m))
G[0, :2] = -1
G[3, :] = np.where(np.arange(m) < 4, 2, G[3, :] % 2)
r.put("X", np.nan_to_num(X, nan=-999))
r.put("W", W)
r.put("G", G)


def put(name, a):
    r.put(name, np.nan_to_num(a, nan=-999))


put("win", CSWinsorizer(low=0.05, high=0.9).fit_transform(X))
put("win_w", CSWinsorizer().fit_transform(X, cs_weights=W))
put("pr", CSPercentileRankScaler().fit_transform(X))
put("pr_w", CSPercentileRankScaler().fit_transform(X, cs_weights=W))
put("pr_g", CSPercentileRankScaler(min_group_size=5).fit_transform(X, cs_groups=G))
put("gr", CSGaussianRankScaler().fit_transform(X))
put("gr_w_g", CSGaussianRankScaler(min_group_size=5).fit_transform(X, cs_weights=W, cs_groups=G))
put("gr_noscale", CSGaussianRankScaler(scale=False).fit_transform(X, cs_weights=W))
put("ss", CSStandardScaler().fit_transform(X))
put("ss_w", CSStandardScaler().fit_transform(X, cs_weights=W))
put("ss_g", CSStandardScaler(min_group_size=5).fit_transform(X, cs_groups=G))
put("ss_w_g", CSStandardScaler(min_group_size=5).fit_transform(X, cs_weights=W, cs_groups=G))
put("th", CSTanhShrinker().fit_transform(X))
put("th_w", CSTanhShrinker(knee=2.0).fit_transform(X, cs_weights=W))
r.save()

"""Reference values for test/test_distribution.f90: special functions, univariate
distributions, bivariate copulas and vine copulas (skfolio.distribution)."""
import numpy as np
import scipy.special as sp
import scipy.stats as st

from ref_common import Ref, sp500_returns
from skfolio.distribution import (
    ClaytonCopula, GaussianCopula, Gaussian, GumbelCopula, IndependentCopula, JoeCopula,
    JohnsonSU, NormalInverseGaussian, StudentT, StudentTCopula, select_bivariate_copula,
    select_univariate_dist, SelectionCriterion, compute_pseudo_observations, CopulaRotation,
    VineCopula, DependenceMethod,
)
from skfolio.distribution.copula._utils import empirical_tail_concentration

r = Ref("reference_distribution.txt")

# ------------------------------------------------------------------ special functions
xs = np.array([1e-3, 0.1, 0.5, 1.0, 1.9, 2.0, 2.1, 3.0, 7.5, 20.0, 150.0])
r.put("k1e_x", xs)
r.put("k1e", sp.k1e(xs))
ts = np.array([-30.0, -4.0, -1.3, -0.2, 0.0, 0.7, 2.5, 12.0])
dfs = np.array([2.0, 2.7, 5.0, 31.5])
r.put("stdtr_t", ts)
r.put("stdtr_df", dfs)
r.put("stdtr", np.array([[sp.stdtr(d, t) for t in ts] for d in dfs]))
ps = np.array([1e-9, 1e-4, 0.01, 0.3, 0.5, 0.77, 0.999, 1 - 1e-7])
r.put("stdtrit_p", ps)
r.put("stdtrit", np.array([[sp.stdtrit(d, p) for p in ps] for d in dfs]))
r.put("ndtri", sp.ndtri(ps))
r.put("ndtr", sp.ndtr(ts / 3))
bv = []
for rho in [-0.95, -0.5, 0.1, 0.6, 0.93]:
    for (x, y) in [(-1.0, 0.5), (0.3, 0.2), (2.0, -1.5), (-3.0, -2.0)]:
        bv.append(st.multivariate_normal.cdf([x, y], mean=[0, 0], cov=[[1, rho], [rho, 1]]))
r.put("bvn", bv)
r.put("digamma", sp.digamma(np.array([1.05, 2.0, 3.7, 25.0])))

# ------------------------------------------------------------------ data
X = sp500_returns(start="2018-01-01", n_assets=6)
x0 = X.iloc[:, [0]].values
r.put("x_shape", X.shape)
r.put("x_colsum", X.sum().values)
tau, pval = st.kendalltau(X.iloc[:, 0], X.iloc[:, 1])
r.put("kendall_01", [tau, pval])
tau, pval = st.kendalltau(X.iloc[:30, 2], X.iloc[:30, 3])
r.put("kendall_small", [tau, pval])
tau, pval = st.kendalltau(np.round(X.iloc[:, 2] * 100), np.round(X.iloc[:, 3] * 100))
r.put("kendall_ties", [tau, pval])

# ------------------------------------------------------------------ univariate
pts = np.array([[-0.05], [-0.012], [0.0], [0.004], [0.03]])
qs = np.array([[0.001], [0.05], [0.5], [0.9], [0.999]])


def put_univariate(name, model, params):
    r.put(name + "_params", params)
    r.put(name + "_score", model.score(x0))
    r.put(name + "_aic", model.aic(x0))
    r.put(name + "_bic", model.bic(x0))
    r.put(name + "_nparams", model.n_params)
    r.put(name + "_logpdf", model.score_samples(pts))
    r.put(name + "_cdf", model.cdf(pts))
    r.put(name + "_ppf", model.ppf(qs))


m = Gaussian().fit(x0)
put_univariate("gaussian", m, [m.loc_, m.scale_])
m = Gaussian(scale=0.02).fit(x0)
put_univariate("gaussian_fscale", m, [m.loc_, m.scale_])
m = StudentT().fit(x0)
put_univariate("student_t", m, [m.dof_, m.loc_, m.scale_])
m = StudentT(loc=0.0).fit(x0)
put_univariate("student_t_floc", m, [m.dof_, m.loc_, m.scale_])
m = JohnsonSU().fit(x0)
put_univariate("johnson_su", m, [m.a_, m.b_, m.loc_, m.scale_])
m = NormalInverseGaussian().fit(x0)
put_univariate("nig", m, [m.a_, m.b_, m.loc_, m.scale_])
names = {"Gaussian": 1, "StudentT": 2, "JohnsonSU": 3, "NormalInverseGaussian": 4}
sel = []
for i in range(X.shape[1]):
    for crit in [SelectionCriterion.AIC, SelectionCriterion.BIC]:
        d = select_univariate_dist(X.iloc[:, [i]].values, selection_criterion=crit)
        sel.append(names[type(d).__name__])
r.put("univariate_selection", sel)

r.save()

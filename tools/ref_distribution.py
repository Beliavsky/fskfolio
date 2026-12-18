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


# ------------------------------------------------------------------ copulas
U = compute_pseudo_observations(X)
r.put("pobs_colsum", U.sum(axis=0))
r.put("pobs_row7", U[7])
U_pos = U[:, [0, 1]]
U_neg = np.column_stack([U[:, 0], 1.0 - U[:, 1]])
cpts = np.array([[0.1, 0.2], [0.35, 0.8], [0.5, 0.5], [0.9, 0.7], [0.97, 0.99]])
qtc = np.array([0.0, 0.1, 0.5, 0.9, 1.0])
r.put("emp_tail", empirical_tail_concentration(U_pos, np.array([0.05, 0.3, 0.5, 0.7, 0.95])))
rot_id = {CopulaRotation.R0: 0, CopulaRotation.R90: 1, CopulaRotation.R180: 2,
          CopulaRotation.R270: 3}


def params_of(c):
    if isinstance(c, StudentTCopula):
        return [c.rho_, c.dof_]
    if isinstance(c, GaussianCopula):
        return [c.rho_]
    if isinstance(c, IndependentCopula):
        return []
    return [c.theta_, rot_id[c.rotation_]]


def put_copula(name, c, data):
    r.put(name + "_params", params_of(c))
    r.put(name + "_score", c.score(data))
    r.put(name + "_aic", c.aic(data))
    r.put(name + "_bic", c.bic(data))
    r.put(name + "_cdf", c.cdf(cpts))
    r.put(name + "_survival", c.survival_probability(cpts))
    r.put(name + "_pd0", c.partial_derivative(cpts, first_margin=False))
    r.put(name + "_pd1", c.partial_derivative(cpts, first_margin=True))
    r.put(name + "_ipd0", c.inverse_partial_derivative(cpts, first_margin=False))
    r.put(name + "_ipd1", c.inverse_partial_derivative(cpts, first_margin=True))
    r.put(name + "_logpdf", c.score_samples(cpts))
    r.put(name + "_tails", [c.lower_tail_dependence, c.upper_tail_dependence])
    r.put(name + "_tail_conc", c.tail_concentration(qtc))


classes = {"gaussian": GaussianCopula, "student_t": StudentTCopula, "clayton": ClaytonCopula,
           "gumbel": GumbelCopula, "joe": JoeCopula}
for cname, cls in classes.items():
    for itau in [True, False]:
        for dname, data in [("pos", U_pos), ("neg", U_neg)]:
            c = cls(itau=itau).fit(data)
            put_copula(f"cop_{cname}_{int(itau)}_{dname}", c, data)
put_copula("cop_independent", IndependentCopula().fit(U_pos), U_pos)

type_id = {"IndependentCopula": 0, "GaussianCopula": 1, "StudentTCopula": 2, "ClaytonCopula": 3,
           "GumbelCopula": 4, "JoeCopula": 5}
sel = []
pairs = [(i, j) for i in range(6) for j in range(i + 1, 6)]
for (i, j) in pairs:
    for crit in [SelectionCriterion.AIC, SelectionCriterion.BIC]:
        c = select_bivariate_copula(U[:, [i, j]], selection_criterion=crit)
        p = params_of(c) + [0.0, 0.0]
        sel += [type_id[type(c).__name__], p[0], p[1]]
c = select_bivariate_copula(U_neg)
p = params_of(c) + [0.0, 0.0]
sel += [type_id[type(c).__name__], p[0], p[1]]
c = select_bivariate_copula(np.column_stack([U[:, 0], U[::-1, 1]]))
p = params_of(c) + [0.0, 0.0]
sel += [type_id[type(c).__name__], p[0], p[1]]
r.put("copula_selection", sel)

# ------------------------------------------------------------------ vine copulas
from scipy.stats import wasserstein_distance
from sklearn.feature_selection import mutual_info_regression
from skfolio.distribution.multivariate._utils import RootNode

r.put("wasserstein_01", wasserstein_distance(U[:, 0], U[:, 1] ** 2))
r.put("mutual_info_01", mutual_info_regression(U[:, [0]], U[:, 1])[0])


def put_vine(name, v, data):
    rows = []
    for t in v.trees_:
        for e in t.edges:
            cs = e.cond_sets
            cond = sorted(cs.conditioning) + [-1] * (4 - len(cs.conditioning))
            p = params_of(e.copula) + [0.0, 0.0]
            rows += [t.level, cs.conditioned[0], cs.conditioned[1]] + cond + \
                [type_id[type(e.copula).__name__], p[0], p[1]]
    r.put(name + "_structure", rows)
    r.put(name + "_nparams", v.n_params)
    r.put(name + "_score", v.score(data))
    r.put(name + "_score_samples", v.score_samples(data[:5]))
    r.put(name + "_aic", v.aic(data))
    r.put(name + "_bic", v.bic(data))
    for cname, cond in [("", None), ("_cond", {0: 0.5 if not v.fit_marginals else -0.02})]:
        cv = set() if cond is None else {0}
        order = v._sampling_order(conditioning_vars=cv)
        flat = []
        for node, is_left in order:
            if isinstance(node, RootNode):
                flat += [0, node.ref, -1]
            else:
                flat += [node.tree.level if node.tree is not None else len(v.trees_),
                         node.get_var(is_left), int(is_left)]
        r.put(name + "_order" + cname, flat)


Xv = X.values
v = VineCopula().fit(Xv)
put_vine("vine_a", v, Xv)
v = VineCopula(fit_marginals=False, max_depth=None, central_assets=[0]).fit(U)
put_vine("vine_b", v, U)
v = VineCopula(log_transform=True, selection_criterion=SelectionCriterion.BIC, max_depth=3,
               dependence_method=DependenceMethod.WASSERSTEIN_DISTANCE).fit(Xv)
put_vine("vine_c", v, Xv)
v = VineCopula(fit_marginals=False, max_depth=2,
               dependence_method=DependenceMethod.MUTUAL_INFORMATION).fit(U)
put_vine("vine_d", v, U)

r.save()

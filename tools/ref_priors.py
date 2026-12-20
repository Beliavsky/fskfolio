"""Reference values for test/test_priors.f90: BlackLitterman, EntropyPooling, OpinionPooling,
TimeSeriesFactorModel, FactorModel (time-series), CovarianceSqrt and FamilyConstraintBasis."""
import numpy as np
from ref_common import Ref, sp500_returns
from skfolio.datasets import load_factors_dataset, load_sp500_dataset
from skfolio.preprocessing import prices_to_returns
from skfolio.prior import (
    BlackLitterman,
    EntropyPooling,
    OpinionPooling,
    TimeSeriesFactorModel,
    LoadingMatrixRegression,
)
from skfolio.prior._model._family_constraint_basis import compute_family_constraint_basis
from sklearn.linear_model import LinearRegression

r = Ref("reference_priors.txt")

# ---------------------------------------------------------------- Black-Litterman
X = sp500_returns(start="2018-01-01")
views = ["AAPL - BBY == 0.0003", "CVX - KO == 0.0004", "MSFT == 0.0004"]
rd = BlackLitterman(views=views).fit(X).return_distribution_
r.put("bl_mu", rd.mu)
r.put("bl_cov", rd.covariance)
bl = BlackLitterman(views=views, view_confidences=[0.5, 0.2, 1.0], tau=0.1,
                    risk_free_rate=0.0001).fit(X)
r.put("bl2_mu", bl.return_distribution_.mu)
r.put("bl2_cov", bl.return_distribution_.covariance)
groups = {a: ["Tech" if a in ("AAPL", "AMD", "MSFT") else "Other"] for a in X.columns}
groups = [[groups[a][0] for a in X.columns]]
bl = BlackLitterman(views=["Tech - Other == 0.0002"], groups=groups).fit(X)
r.put("bl3_mu", bl.return_distribution_.mu)
r.put("bl3_p", bl.picking_matrix_)

# ---------------------------------------------------------------- Entropy Pooling
def ep_put(name, ep):
    rd = ep.return_distribution_
    r.put(name + "_sw", rd.sample_weight)
    r.put(name + "_mu", rd.mu)
    r.put(name + "_cov", rd.covariance)
    r.put(name + "_re", ep.relative_entropy_)
    r.put(name + "_ens", ep.effective_number_of_scenarios_)


ep_put("ep1", EntropyPooling(mean_views=["AAPL == 0.0015", "JPM >= prior(JPM) * 1.2",
                                         "BAC <= 0.0005"]).fit(X))
ep_put("ep2", EntropyPooling(mean_views=["AAPL == 0.0015"],
                             variance_views=["AAPL == prior(AAPL) * 1.5", "KO <= 0.0002"]).fit(X))
ep_put("ep3", EntropyPooling(correlation_views=["(AAPL, MSFT) == 0.5",
                                                "(JPM, BAC) <= 0.8 * prior(JPM, BAC)"],
                             skew_views=["XOM == -0.5"],
                             kurtosis_views=["PG >= 12"]).fit(X))
ep_put("ep4", EntropyPooling(value_at_risk_views=["AMD == 0.04", "BAC >= 0.035"]).fit(X))
ep_put("ep5", EntropyPooling(cvar_views=["GE == 0.06"]).fit(X))
ep_put("ep6", EntropyPooling(cvar_views=["GE == 0.06", "AMD == 0.07"]).fit(X))
grp = [["Tech" if a in ("AAPL", "AMD", "MSFT") else "Other" for a in X.columns]]
ep_put("ep7", EntropyPooling(mean_views=["Tech == 0.003", "Other >= 0.0005"],
                             groups=grp).fit(X))
ep_put("ep8", EntropyPooling(mean_views=["AAPL == 0.0015"], variance_views=["KO <= 0.0002"],
                             solver="CLARABEL",
                             solver_params=dict(tol_gap_abs=1e-11, tol_gap_rel=1e-11,
                                                tol_feas=1e-11, max_iter=500)).fit(X))

# ---------------------------------------------------------------- Opinion Pooling
e1 = EntropyPooling(mean_views=["AAPL == 0.0015"])
e2 = EntropyPooling(mean_views=["JPM == 0.001"], variance_views=["KO <= 0.0002"])
for name, kw in [("op1", {}),
                 ("op2", dict(opinion_probabilities=[0.4, 0.3])),
                 ("op3", dict(is_linear_pooling=False, opinion_probabilities=[0.6, 0.4])),
                 ("op4", dict(divergence_penalty=2.0, opinion_probabilities=[0.5, 0.3]))]:
    op = OpinionPooling(estimators=[("e1", e1), ("e2", e2)], **kw).fit(X)
    r.put(name + "_sw", op.return_distribution_.sample_weight)
    r.put(name + "_mu", op.return_distribution_.mu)
    r.put(name + "_cov", op.return_distribution_.covariance)
    r.put(name + "_probs", op.opinion_probabilities_)

# ---------------------------------------------------------------- TimeSeriesFactorModel
prices = load_sp500_dataset()
factor_prices = load_factors_dataset()
X2, F = prices_to_returns(prices, factor_prices)
X2 = X2.values
F = F.values
X2 = X2[-600:]
F = F[-600:]
tsfm = TimeSeriesFactorModel().fit(X2, factors=F)
rd = tsfm.return_distribution_
fm = rd.factor_model
r.put("ts_loading", fm.loading_matrix)
r.put("ts_alphas", [e.alpha_ for e in tsfm.loading_matrix_estimator_.multi_output_regressor_.estimators_])
r.put("ts_mu", rd.mu)
r.put("ts_cov", rd.covariance)
r.put("ts_ret", rd.returns[:5])
r.put("ts_idio", fm.idio_covariance)
cs = fm.covariance_sqrt
r.put("ts_sqrt_sys", cs.components[0])
r.put("ts_sqrt_diag", cs.diagonal)
r.put("ts_corr", fm.factor_forecast_correlation())
r.put("ts_corr_sub", fm.factor_forecast_correlation(factors=["x3", "x1"]))
sm = fm.summary()
r.put("ts_summary", sm[["annualized_mean", "annualized_vol", "annualized_sharpe",
                         "autocorrelation"]].values)
tsfm = TimeSeriesFactorModel(
    loading_matrix_estimator=LoadingMatrixRegression(linear_regressor=LinearRegression())
).fit(X2, factors=F)
rd = tsfm.return_distribution_
r.put("tsl_loading", rd.factor_model.loading_matrix)
r.put("tsl_mu", rd.mu)
r.put("tsl_cov", rd.covariance)
w = np.ones(20) / 20
att = rd.factor_model.predicted_attribution(w)
r.put("tsl_attr_total_vol", att.total.vol)
r.put("tsl_attr_sys_vol", att.systematic.vol)
r.put("tsl_attr_factor_vol_contrib", att.factors.vol_contrib)

# ---------------------------------------------------------------- FamilyConstraintBasis
rng = np.random.default_rng(0)
T, N = 6, 9
ind = np.array([0, 1, 2, 0, 1, 2, 0, 1, 2])
exposures = np.zeros((T, N, 6))
exposures[:, :, 0] = 1.0
exposures[:, :, 1] = rng.normal(size=(T, N))
for k in range(3):
    exposures[:, :, 2 + k] = (ind == k).astype(float)
exposures[:, :, 5] = rng.normal(size=(T, N))
exposures[1, 3, 5] = np.nan
bw = rng.uniform(0.5, 2.0, size=(T, N))
names = np.array(["mkt", "s1", "i0", "i1", "i2", "s2"])
fams = np.array(["market", "style", "industry", "industry", "industry", "style"])
r.put("fcb_exposures", exposures)
r.put("fcb_bw", bw)
basis, resolved = compute_family_constraint_basis([("industry", None)], exposures, bw, names,
                                                  fams)
r.put("fcb_ratios", basis.constraint_ratios)
r.put("fcb_dropped", [list(names).index(resolved[0][1]) + 1])
red = basis.reduce_exposures(np.nan_to_num(exposures))
r.put("fcb_red_exp", red)
lm = np.nan_to_num(exposures[-1])
r.put("fcb_red_lm", basis.reduce_loading_matrix(lm))
g = rng.normal(size=(T, 5))
r.put("fcb_g", g)
r.put("fcb_expand_ret", basis.expand_factor_returns(g))
c = rng.normal(size=(5, 5))
c = c @ c.T
r.put("fcb_c", c)
r.put("fcb_expand_cov", basis.expand_factor_covariance(c))
r.put("fcb_expand_cov_t2", basis.expand_factor_covariance(c, observation_index=2))
r.put("fcb_expand_mu", basis.expand_factor_mu(g[0]))
x = rng.normal(size=(T, 6))
r.put("fcb_x", x)
r.put("fcb_project", basis.project_factor_coordinates(x))
r.put("fcb_project1", basis.project_factor_coordinates(x[0]))
basis2, resolved2 = compute_family_constraint_basis([("industry", "i1")], exposures, bw, names,
                                                    fams)
r.put("fcb2_ratios", basis2.constraint_ratios)
r.save()

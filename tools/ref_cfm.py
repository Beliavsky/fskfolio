"""Reference values for test/test_characteristics_factor_model.f90: CharacteristicsFactorModel
on synthetic characteristics and the FactorModel diagnostics of its output."""
import numpy as np
from ref_common import Ref
from skfolio.containers import AssetPanel
from skfolio.descriptor import Passthrough
from skfolio.factor_exposure import FixedWeightedFactor, GlobalFactor, OneHotCategoricalFactors
from skfolio.prior import CharacteristicsFactorModel
from skfolio.utils.stats import CorrelationMethod, CSWeighting

r = Ref("reference_cfm.txt")
rng = np.random.default_rng(7)
T, N = 160, 40
mcap = np.exp(rng.normal(22, 1.0, size=(1, N)) + np.cumsum(rng.normal(0, 0.01, size=(T, N)), 0))
s1 = rng.normal(size=(T, N)).cumsum(0) * 0.1 + rng.normal(size=(1, N))
s2 = rng.normal(size=(T, N))
s1[:3, :] = np.nan                       # warm-up rows
s2[10, 5] = np.nan
industry = np.tile(rng.integers(0, 4, size=N), (T, 1))
industry[50:, 7] = (industry[50:, 7] + 1) % 4
f_true = rng.normal(0, 0.01, size=(T, 7))
expo = np.zeros((T, N, 7))
expo[:, :, 0] = 1
expo[:, :, 1] = np.nan_to_num(s1)
expo[:, :, 2] = np.nan_to_num(s2)
for k in range(4):
    expo[:, :, 3 + k] = industry == k
returns = np.einsum("tnk,tk->tn", expo, f_true) + rng.normal(0, 0.02, size=(T, N))
returns[20, 3] = np.nan
estimation = np.ones((T, N), dtype=bool)
estimation[:, 0] = False

for name, v in [("returns", returns), ("mcap", mcap), ("s1", s1), ("s2", s2),
                ("industry", industry)]:
    r.put("in_" + name, v)


def panel():
    p = AssetPanel(fields={"returns": returns, "market_cap": mcap, "s1": s1, "s2": s2},
                   asset_names=np.array([f"a{i}" for i in range(N)]),
                   observations=np.arange(T), estimation_mask=estimation)
    p.add_categorical_field("industry", industry, levels=["ind0", "ind1", "ind2", "ind3"])
    return p


def style(field):
    return FixedWeightedFactor(descriptors=[("d", Passthrough(field))],
                               outlier_transformer="passthrough",
                               scoring_transformer="passthrough", family="style")


factors = [("global", GlobalFactor()), ("s1", style("s1")), ("s2", style("s2")),
           ("industry", OneHotCategoricalFactors("industry", family="industry"))]


def put_model(name, m):
    rd = m.return_distribution_
    fm = m.factor_model_
    r.put(name + "_mu", rd.mu)
    r.put(name + "_cov", rd.covariance)
    r.put(name + "_ret", rd.returns[-5:])
    r.put(name + "_nret", rd.returns.shape[0])
    r.put(name + "_fr", fm.factor_returns)
    r.put(name + "_fmu", fm.factor_mu)
    r.put(name + "_fcov", fm.factor_covariance)
    r.put(name + "_idio", fm.idio_returns)
    r.put(name + "_iv", fm.idio_variances)
    r.put(name + "_idiocov", fm.idio_covariance)
    r.put(name + "_rw", fm.regression_weights)
    r.put(name + "_bw", fm.benchmark_weights)
    r.put(name + "_lm", fm.loading_matrix)
    r.put(name + "_nobs", len(fm.observations))
    if rd.sample_weight is not None:
        r.put(name + "_sw", rd.sample_weight)


m1 = CharacteristicsFactorModel(factors=factors).fit(characteristics=panel())
put_model("m1", m1)
m2 = CharacteristicsFactorModel(factors=factors, constrained_families=[("industry", None)],
                                neutralize_against={"s2": ["s1"]},
                                inv_idio_variance_weight_shrinkage=0.5,
                                benchmark_mcap_power=0.5, regression_mcap_power=1.0,
                                idio_corr_threshold=0.2, max_history=100,
                                exposure_lag=2).fit(characteristics=panel())
put_model("m2", m2)
r.put("m2_ratios", m2.factor_model_.family_constraint_basis.constraint_ratios)

# FactorModel diagnostics
for name, m in [("m1", m1), ("m2", m2)]:
    fm = m.factor_model_
    r.put(name + "_scores", fm.cs_regression_scores.values)
    r.put(name + "_tstats", fm.cs_regression_t_stats.values)
    r.put(name + "_vif", fm.exposure_vif.values)
    r.put(name + "_cond", fm.exposure_condition_number.values)
    r.put(name + "_exceed", fm.cs_regression_t_stat_exceedance_rate().values)
    r.put(name + "_expcorr", fm.exposure_correlation())
    r.put(name + "_expcorr_id", fm.exposure_correlation(cs_weighting=CSWeighting.IDENTITY))
    r.put(name + "_ic_sp", fm.exposure_ic_summary().values)
    r.put(name + "_ic_pe", fm.exposure_ic_summary(correlation_method=CorrelationMethod.PEARSON,
                                                   horizon=3).values)
    r.put(name + "_idio_ic", fm.idio_vol_ic.values)
    r.put(name + "_idio_dep", fm.idio_vol_residual_dependence.values)
    r.put(name + "_idio_cal", fm.idio_calibration_summary().values)
    r.put(name + "_tail", fm.idio_tail_rate(2.0).values)
    sm = fm.summary()
    r.put(name + "_summary", sm[["annualized_mean", "annualized_vol", "annualized_sharpe",
                                 "autocorrelation", "mean_abs_t_stat",
                                 "t_stat_exceedance_rate", "mean_vif", "stability",
                                 "coverage"]].values)
    r.put(name + "_eff_lm", fm.effective_loading_matrix)
    cs = fm.covariance_sqrt
    r.put(name + "_sqrt_sys", cs.components[0])
    sub = fm.select_assets(np.arange(N) % 3 == 0)
    r.put(name + "_sub_lm", sub.loading_matrix)
    so = fm.select_observations(np.arange(len(fm.observations)) >= 10)
    r.put(name + "_so_fr", so.factor_returns)
    w = np.full(N, 1.0 / N)
    att = fm.predicted_attribution(w)
    r.put(name + "_att_vol", [att.total.vol, att.systematic.vol, att.idio.vol])
    ra = fm.realized_attribution(w, portfolio_returns=np.nan_to_num(fm.idio_returns).mean(1),
                                 compute_uncertainty=False)
    r.put(name + "_ratt_vol", [ra.total.vol, ra.systematic.vol])
r.save()

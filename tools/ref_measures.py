"""Reference values for test/test_measures.f90: skfolio.measures on S&P 500 returns."""
import numpy as np

import skfolio.measures as mt
from ref_common import Ref, sp500_returns

r = Ref("reference_measures.txt")
X = sp500_returns(start="2018-01-01").values  # (n, 20)
n, m = X.shape
r.put("shape", X.shape)
rng = np.random.default_rng(0)
w = rng.uniform(0.0, 1.0, n)
w[::7] = 0.0
w = w / w.sum()
r.put("sample_weight", w)
Xn = X.copy()
Xn[3:10, 2] = np.nan
Xn[100:150, 5] = np.nan
Xn[0, 0] = np.nan
r.put("nan_rows", [3, 10, 100, 150])

for tag, wt in [("", None), ("w_", w)]:
    r.put(tag + "mean", mt.mean(X, sample_weight=wt))
    r.put(tag + "mad", mt.mean_absolute_deviation(X, sample_weight=wt))
    r.put(tag + "mad_mar", mt.mean_absolute_deviation(X, min_acceptable_return=0.001, sample_weight=wt))
    r.put(tag + "flpm", mt.first_lower_partial_moment(X, sample_weight=wt))
    r.put(tag + "flpm_mar", mt.first_lower_partial_moment(X, min_acceptable_return=0.0005, sample_weight=wt))
    r.put(tag + "variance", mt.variance(X, sample_weight=wt))
    r.put(tag + "variance_biased", mt.variance(X, biased=True, sample_weight=wt))
    r.put(tag + "semi_variance", mt.semi_variance(X, sample_weight=wt))
    r.put(tag + "semi_variance_mar", mt.semi_variance(X, min_acceptable_return=0.0, sample_weight=wt))
    r.put(tag + "semi_variance_biased", mt.semi_variance(X, biased=True, sample_weight=wt))
    r.put(tag + "std", mt.standard_deviation(X, sample_weight=wt))
    r.put(tag + "semi_deviation", mt.semi_deviation(X, sample_weight=wt))
    r.put(tag + "third_cm", mt.third_central_moment(X, sample_weight=wt))
    r.put(tag + "fourth_cm", mt.fourth_central_moment(X, sample_weight=wt))
    r.put(tag + "fourth_lpm", mt.fourth_lower_partial_moment(X, sample_weight=wt))
    r.put(tag + "skew", mt.skew(X, sample_weight=wt))
    r.put(tag + "kurtosis", mt.kurtosis(X, sample_weight=wt))
    for beta in [0.95, 0.9, 0.5, 0.99, 0.0, 1.0]:
        b = str(beta).replace(".", "")
        r.put(f"{tag}var_{b}", mt.value_at_risk(X, beta=beta, sample_weight=wt))
        r.put(f"{tag}cvar_{b}", mt.cvar(X, beta=beta, sample_weight=wt))
        r.put(f"{tag}evar_{b}", mt.evar(X, beta=beta, sample_weight=wt))
    r.put(tag + "erm", mt.entropic_risk_measure(X, sample_weight=wt))
    r.put(tag + "erm_theta", mt.entropic_risk_measure(X, theta=0.5, beta=0.9, sample_weight=wt))
    D = mt.get_drawdowns(X)
    Dc = mt.get_drawdowns(X, compounded=True)
    r.put(tag + "dar", mt.drawdown_at_risk(D, sample_weight=wt))
    r.put(tag + "cdar", mt.cdar(D, sample_weight=wt))
    r.put(tag + "cdar_c", mt.cdar(Dc, beta=0.9, sample_weight=wt))
    r.put(tag + "edar", mt.edar(D, sample_weight=wt))
    r.put(tag + "add", mt.average_drawdown(D, sample_weight=wt))
    r.put(tag + "ulcer", mt.ulcer_index(D, sample_weight=wt))
    r.put(tag + "gmd", mt.gini_mean_difference(X, sample_weight=wt))
    r.put(tag + "corr", mt.correlation(X[:, :5], sample_weight=wt))

r.put("worst", mt.worst_realization(X))
r.put("mdd", mt.max_drawdown(mt.get_drawdowns(X)))
r.put("cumret_last", mt.get_cumulative_returns(X)[-1])
r.put("cumret_c_last", mt.get_cumulative_returns(X, compounded=True)[-1])
r.put("dd_c_min", mt.get_drawdowns(X, compounded=True).min(axis=0))
r.put("owa5", mt.owa_gmd_weights(5))
r.put("ena", mt.effective_number_assets(np.array([0.5, 0.3, 0.2])))
r.put("emsr", mt.expected_max_sharpe_ratio(100, 0.5, 0.1))
r.put("psr", mt.probabilistic_sharpe_ratio(X, benchmark_sharpe_ratio=0.01))
r.put("dsr", mt.deflated_sharpe_ratio(X, trial_sharpe_ratios=X.mean(0) / X.std(0)))

# missing values
r.put("nan_mean", mt.mean(Xn))
r.put("nan_variance", mt.variance(Xn))
r.put("nan_semi_variance", mt.semi_variance(Xn))
r.put("nan_cvar", mt.cvar(Xn))
r.put("nan_evar", mt.evar(Xn))
r.put("nan_gmd", mt.gini_mean_difference(Xn))
r.put("nan_skew", mt.skew(Xn))
r.put("nan_w_variance", mt.variance(Xn, sample_weight=w))
r.put("nan_w_cvar", mt.cvar(Xn, sample_weight=w))
r.put("nan_dd_c", mt.get_drawdowns(Xn[:, 2], compounded=True)[:20])
r.save()

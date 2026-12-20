"""Reference values for test/test_alpha.f90 (skfolio.alpha: FixedWeightedAlpha,
EWSharpeOptimalAlpha, PredictorAlpha and alpha_forecast_evaluation) on the synthetic panel of
ref_panel.py (with idiosyncratic returns, variances and exposures)."""
import numpy as np
from sklearn.linear_model import Ridge

from ref_common import Ref
from ref_panel import put_panel, synthetic_panel
from skfolio.alpha import (
    EWSharpeOptimalAlpha,
    FixedWeightedAlpha,
    ForecastUnit,
    PredictorAlpha,
    alpha_forecast_evaluation,
)
from skfolio.descriptor import BookToPrice, EWMomentum, LogMarketCap
from skfolio.utils.stats import CSWeighting

r = Ref("reference_alpha.txt")
X = synthetic_panel(extra=True)
put_panel(r, X)


def descs():
    return [
        ("mom", EWMomentum(half_life=10, skip=5)),
        ("btp", BookToPrice()),
        ("size", LogMarketCap()),
    ]


def put_alpha(name, est):
    a = est.alpha_
    r.put(name, np.full(X.n_assets, np.nan) if a is None else a)


# FixedWeightedAlpha
f = FixedWeightedAlpha(descriptors=descs()[:2], forecast_scale=0.01)
r.put("fwa", f.fit_transform(X))
put_alpha("fwa_alpha", f)
f = FixedWeightedAlpha(descriptors=descs(), forecast_scale=0.02, weights=[0.6, -0.3, 0.1],
                       min_coverage=0.6, forecast_unit=ForecastUnit.IDIO_SHARPE,
                       neutralize_against=["style"])
r.put("fwa_sharpe", f.fit_transform(X))

# EWSharpeOptimalAlpha
e = EWSharpeOptimalAlpha(descriptors=descs(), half_life=20)
r.put("ewsa", e.fit_transform(X))
put_alpha("ewsa_alpha", e)
r.put("ewsa_coef", e.coef_)
e = EWSharpeOptimalAlpha(descriptors=descs()[:2], half_life=15, horizon=2, signal_lag=2,
                         forecast_unit=ForecastUnit.IDIO_SHARPE, neutralize_against=["mkt", "val"],
                         transform_by_group="industry", forecast_scale=0.5)
r.put("ewsa_sharpe", e.fit_transform(X))
e = EWSharpeOptimalAlpha(descriptors=descs(), half_life=20)
a = e.partial_fit_transform(X[:70])
b = e.partial_fit_transform(X[70:])
r.put("ewsa_online", np.vstack([a, b]))
put_alpha("ewsa_online_alpha", e)

# PredictorAlpha
p = PredictorAlpha(predictor=Ridge(alpha=1.0), descriptors=descs())
p.fit(X)
put_alpha("pa_alpha", p)
r.put("pa_calibration", p.calibration_coef_)
p = PredictorAlpha(predictor=Ridge(alpha=0.5), descriptors=descs()[:2],
                   calibrate_to_return_units=False, horizon=3, forecast_scale=2.0)
p.fit(X)
put_alpha("pa_nocal_alpha", p)
p = PredictorAlpha(predictor=Ridge(alpha=1.0), descriptors=descs(), cv=3,
                   forecast_unit=ForecastUnit.IDIO_SHARPE, half_life=10)
p.fit(X)
put_alpha("pa_sharpe_alpha", p)
r.put("pa_sharpe_calibration", p.calibration_coef_)

# alpha_forecast_evaluation
ev = alpha_forecast_evaluation(
    EWSharpeOptimalAlpha(descriptors=descs(), half_life=20), X, holding_period=1,
    n_forward_periods=4, quantiles=(0.2, 0.4)
)
r.put("ev_index", np.flatnonzero(np.isin(X.observations, ev.observations)))
for k in ("spearman_ic", "pearson_ic", "rank_weighted_portfolio_return",
          "zscore_weighted_portfolio_return", "rank_weighted_turnover",
          "zscore_weighted_turnover", "quantile_spread", "n_valid_assets", "coverage",
          "factor_correlation"):
    r.put("ev_" + k, getattr(ev, k))
r.put("ev_scalars", [ev.calibration_slope, ev.mean_forecast, ev.std_forecast, ev.mean_target,
                     ev.std_target])
r.put("ev_calibration_curve", ev.calibration_curve.to_numpy(dtype=float))
r.put("ev_ic_summary", ev.ic_summary().to_numpy(dtype=float))
r.put("ev_portfolio_summary", ev.portfolio_summary().to_numpy(dtype=float))
r.put("ev_quantile_summary", ev.quantile_summary().to_numpy(dtype=float))
r.put("ev_coverage_summary", ev.coverage_summary().to_numpy(dtype=float))
r.put("ev_factor_summary", ev.factor_correlation_summary().to_numpy(dtype=float))
r.put("ev_holding", ev.holding_period_summary().to_numpy(dtype=float))
r.put("ev_decay", ev.decay_summary().to_numpy(dtype=float))
print(ev.holding_period_summary().columns.tolist())
print(ev.ic_summary().columns.tolist())

ev2 = alpha_forecast_evaluation(
    FixedWeightedAlpha(descriptors=descs()[:2], forecast_scale=0.01), X, holding_period=2,
    signal_lag=0, evaluation_step=1, n_forward_periods=3,
    cs_weighting=CSWeighting.INVERSE_IDIO_VARIANCE, factor_exposures="exposures",
    factor_correlation_method=None, min_count=4
)
r.put("ev2_spearman_ic", ev2.spearman_ic)
r.put("ev2_pearson_ic", ev2.pearson_ic)
r.put("ev2_quantile_spread", ev2.quantile_spread)
r.put("ev2_scalars", [ev2.calibration_slope, ev2.mean_forecast, ev2.std_forecast,
                      ev2.mean_target, ev2.std_target])
r.put("ev2_ic_summary", ev2.ic_summary().to_numpy(dtype=float))
r.put("ev2_holding", ev2.holding_period_summary().to_numpy(dtype=float))
r.put("ev2_decay", ev2.decay_summary().to_numpy(dtype=float))
r.save()

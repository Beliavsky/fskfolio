"""Reference values for test/test_moments.f90: skfolio.moments (expected returns, covariance,
variance) on the last 750 daily returns of the bundled S&P 500 dataset."""
import numpy as np

from ref_common import Ref, sp500_returns
from skfolio.moments import (
    DenoiseCovariance,
    DetoneCovariance,
    EmpiricalCovariance,
    EmpiricalMu,
    EmpiricalVariance,
    EquilibriumMu,
    EWCovariance,
    EWMu,
    EWVariance,
    GeodesicShrinkageCovariance,
    GerberCovariance,
    GraphicalLassoCV,
    ImpliedCovariance,
    LedoitWolf,
    OAS,
    RegimeAdjustedEWCovariance,
    RegimeAdjustedEWVariance,
    ShrunkCovariance,
    ShrunkMu,
    ShrunkMuMethods,
)
from skfolio.moments.covariance import RegimeAdjustmentMethod, RegimeAdjustmentTarget
from skfolio.moments.covariance._geodesic_shrinkage_covariance import (
    GeodesicShrinkageTarget,
)

r = Ref("reference_moments.txt")
X = sp500_returns().values[-750:]
n, p = X.shape
x15 = X[-15:]
x60 = X[-60:]

# data with missing values: asset 3 listed at row 50, asset 8 delisted at row 600,
# holidays for asset 6 (rows 100-102) and asset 12 (rows 200, 300) (0-based indices)
xn = X.copy()
active = np.ones(X.shape, dtype=bool)
xn[:50, 2] = np.nan
active[:50, 2] = False
xn[600:, 7] = np.nan
active[600:, 7] = False
xn[100:103, 5] = np.nan
xn[[200, 300], 11] = np.nan
estim = np.ones(X.shape, dtype=bool)
estim[:, 0] = False


def put_cov(name, est):
    r.put(name, est.covariance_)


# ---------------- covariance ----------------
put_cov("emp_cov", EmpiricalCovariance().fit(X))
r.put("emp_cov_location", EmpiricalCovariance().fit(X).location_)
put_cov("emp_cov_w250_ddof0", EmpiricalCovariance(window_size=250, ddof=0).fit(X))
put_cov("emp_cov_centered", EmpiricalCovariance(assume_centered=True).fit(X))
sw = 0.99 ** np.arange(n - 1, -1, -1)
e = EmpiricalCovariance().fit(X, sample_weight=sw)
put_cov("emp_cov_sw", e)
r.put("emp_cov_sw_location", e.location_)
put_cov("emp_cov_x15", EmpiricalCovariance().fit(x15))
put_cov("emp_cov_x15_higham", EmpiricalCovariance(higham=True).fit(x15))
put_cov("emp_cov_x15_raw", EmpiricalCovariance(nearest=False).fit(x15))

put_cov("gerber", GerberCovariance().fit(X))
put_cov("gerber_nonpsd", GerberCovariance(psd_variant=False).fit(X))
put_cov("gerber_t03_w500", GerberCovariance(threshold=0.3, window_size=500).fit(X))

for name, data in [("denoise", X), ("denoise_x60", x60)]:
    put_cov(name, DenoiseCovariance().fit(data))
put_cov("denoise_lw", DenoiseCovariance(covariance_estimator=LedoitWolf()).fit(X))
put_cov("detone", DetoneCovariance().fit(X))
put_cov("detone_2", DetoneCovariance(n_markets=2).fit(X))

lw = LedoitWolf().fit(X)
put_cov("lw", lw)
r.put("lw_shrinkage", [lw.shrinkage_])
lw = LedoitWolf(assume_centered=True).fit(X)
put_cov("lw_centered", lw)
r.put("lw_centered_shrinkage", [lw.shrinkage_])
put_cov("lw_x15", LedoitWolf().fit(x15))
o = OAS().fit(X)
put_cov("oas", o)
r.put("oas_shrinkage", [o.shrinkage_])
put_cov("oas_x15", OAS().fit(x15))
put_cov("shrunk", ShrunkCovariance().fit(X))
put_cov("shrunk_05_centered", ShrunkCovariance(shrinkage=0.5, assume_centered=True).fit(X))

g = GraphicalLassoCV().fit(X[:, :10])
put_cov("glasso", g)
r.put("glasso_alpha", [g.alpha_])
r.put("glasso_precision", g.precision_)
r.put("glasso_cv_alphas", g.cv_results_["alphas"])
r.put("glasso_cv_mean", g.cv_results_["mean_test_score"])
g = GraphicalLassoCV(alphas=[1e-5, 1e-6, 1e-7], cv=3).fit(X[:300, :8])
put_cov("glasso_grid", g)
r.put("glasso_grid_alpha", [g.alpha_])

put_cov("geodesic", GeodesicShrinkageCovariance().fit(X))
put_cov("geodesic_diag_03",
        GeodesicShrinkageCovariance(shrinkage=0.3,
                                    target=GeodesicShrinkageTarget.DIAGONAL).fit(X))
target = ShrunkCovariance(shrinkage=0.5).fit(X).covariance_
put_cov("geodesic_matrix", GeodesicShrinkageCovariance(shrinkage=0.6, target=target).fit(X))
put_cov("geodesic_lw_x15",
        GeodesicShrinkageCovariance(covariance_estimator=LedoitWolf()).fit(x15))

# synthetic annualized implied volatilities
t = np.arange(n)[:, None]
j = np.arange(p)[None, :]
iv = 0.15 + 0.01 * j + 0.05 * np.sin(t / 37.0 + j) + 0.03 * np.cos(t / 11.0 + 2 * j)
r.put("implied_vol", iv)
ic = ImpliedCovariance().fit(X, implied_vol=iv)
put_cov("implied", ic)
r.put("implied_coefs", ic.coefs_)
r.put("implied_intercepts", ic.intercepts_)
r.put("implied_r2", ic.r2_scores_)
r.put("implied_pred", ic.pred_realised_vols_)
ic = ImpliedCovariance(window_size=10, prior_covariance_estimator=LedoitWolf()).fit(
    X, implied_vol=iv)
put_cov("implied_w10_lw", ic)
put_cov("implied_vrp", ImpliedCovariance(volatility_risk_premium_adj=1.2).fit(
    X, implied_vol=iv))
put_cov("implied_vrp_assets",
        ImpliedCovariance(volatility_risk_premium_adj=np.linspace(1.0, 2.0, p),
                          annualization_factor=1).fit(X, implied_vol=iv / np.sqrt(252)))

put_cov("ew_cov", EWCovariance().fit(X))
put_cov("ew_cov_hl20_min5", EWCovariance(half_life=20, min_observations=5).fit(X))
e = EWCovariance(assume_centered=False).fit(X)
put_cov("ew_cov_noncentered", e)
r.put("ew_cov_noncentered_location", e.location_)
put_cov("ew_cov_w300", EWCovariance(window_size=300).fit(X))
put_cov("ew_cov_nan_mask", EWCovariance().fit(xn, active_mask=active))
put_cov("ew_cov_nan", EWCovariance().fit(xn))
put_cov("ew_cov_nan_mask_nc", EWCovariance(assume_centered=False).fit(xn, active_mask=active))
e = EWCovariance()
e.partial_fit(xn[:400], active_mask=active[:400])
e.partial_fit(xn[400:], active_mask=active[400:])
put_cov("ew_cov_partial", e)

regime_cases = [
    ("regime_default", dict(), dict()),
    ("regime_maha_log", dict(regime_target=RegimeAdjustmentTarget.MAHALANOBIS,
                             regime_method=RegimeAdjustmentMethod.LOG), dict()),
    ("regime_diag_rms", dict(regime_target=RegimeAdjustmentTarget.DIAGONAL,
                             regime_method=RegimeAdjustmentMethod.RMS,
                             regime_multiplier_clip=None), dict()),
    ("regime_ptf_weights", dict(regime_portfolio_weights=np.vstack(
        [np.ones(p), np.linspace(1, 2, p)]), regime_half_life=10), dict()),
    ("regime_corr_hl", dict(corr_half_life=80, half_life=30), dict()),
    ("regime_hac", dict(hac_lags=3, regime_min_observations=5), dict()),
    ("regime_noncentered", dict(assume_centered=False), dict()),
    ("regime_nan", dict(), dict(active_mask=active)),
    ("regime_nan_corr_hl", dict(corr_half_life=60, regime_target=RegimeAdjustmentTarget.
                                MAHALANOBIS), dict(active_mask=active, estimation_mask=estim)),
    ("regime_nan_hac", dict(hac_lags=2, assume_centered=False), dict(active_mask=active)),
]
for name, params, fit_params in regime_cases:
    data = xn if "active_mask" in fit_params else X
    e = RegimeAdjustedEWCovariance(**params).fit(data, **fit_params)
    put_cov(name, e)
    r.put(name + "_multiplier", [e.regime_multiplier_])

# score and mahalanobis
e = EmpiricalCovariance().fit(X[:500])
r.put("score", [e.score(X[500:])])
r.put("mahalanobis", e.mahalanobis(X[500:510]))
r.put("score_nan", [e.score(xn[95:110])])
r.put("mahalanobis_nan", e.mahalanobis(xn[95:110]))
e = EWCovariance().fit(xn, active_mask=active)
r.put("score_ew_nan", [e.score(xn[590:620])])

# ---------------- expected returns ----------------
r.put("emp_mu", EmpiricalMu().fit(X).mu_)
r.put("emp_mu_w100", EmpiricalMu(window_size=100).fit(X).mu_)
r.put("ew_mu", EWMu().fit(X).mu_)
r.put("ew_mu_hl20_w300", EWMu(half_life=20, window_size=300).fit(X).mu_)
r.put("ew_mu_nan_mask", EWMu().fit(xn, active_mask=active).mu_)
r.put("ew_mu_nan", EWMu(min_observations=1).fit(xn).mu_)
e = EWMu()
e.partial_fit(xn[:400], active_mask=active[:400])
e.partial_fit(xn[400:], active_mask=active[400:])
r.put("ew_mu_partial", e.mu_)
for method in ShrunkMuMethods:
    for vw in (False, True):
        e = ShrunkMu(method=method, vol_weighted_target=vw).fit(X)
        name = f"shrunk_mu_{method.name.lower()}_{int(vw)}"
        r.put(name, e.mu_)
        r.put(name + "_ab", [e.alpha_, e.beta_])
r.put("eq_mu", EquilibriumMu().fit(X).mu_)
r.put("eq_mu_w_lw", EquilibriumMu(risk_aversion=2.0, weights=np.linspace(0.0, 0.1, p),
                                  covariance_estimator=LedoitWolf()).fit(X).mu_)

# ---------------- variance ----------------
r.put("emp_var", EmpiricalVariance().fit(X).variance_)
r.put("emp_var_ddof0_w200", EmpiricalVariance(ddof=0, window_size=200).fit(X).variance_)
r.put("emp_var_centered", EmpiricalVariance(assume_centered=True).fit(X).variance_)
r.put("ew_var", EWVariance().fit(X).variance_)
r.put("ew_var_nan_mask", EWVariance().fit(xn, active_mask=active).variance_)
e = EWVariance(assume_centered=False, half_life=15).fit(xn, active_mask=active)
r.put("ew_var_nc", e.variance_)
r.put("ew_var_nc_location", e.location_)
var_cases = [
    ("rvar_default", dict(), dict()),
    ("rvar_log", dict(regime_method=RegimeAdjustmentMethod.LOG), dict()),
    ("rvar_rms_noclip", dict(regime_method=RegimeAdjustmentMethod.RMS,
                             regime_multiplier_clip=None), dict()),
    ("rvar_hac", dict(hac_lags=3, regime_half_life=10), dict()),
    ("rvar_nan", dict(assume_centered=False), dict(active_mask=active)),
    ("rvar_nan_est", dict(hac_lags=2), dict(active_mask=active, estimation_mask=estim)),
]
for name, params, fit_params in var_cases:
    data = xn if "active_mask" in fit_params else X
    e = RegimeAdjustedEWVariance(**params).fit(data, **fit_params)
    r.put(name, e.variance_)
    r.put(name + "_multiplier", [e.regime_multiplier_])
r.save()

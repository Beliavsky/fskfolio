"""Reference values for test/test_attribution.f90: predicted, realized and rolling realized
factor attribution (skfolio.attribution) on fixed synthetic arrays.

Asset names are A0..A5, factor names F0..F4 and the families below; the inputs are written to
the reference file so that the Fortran test uses exactly the same arrays.
"""
import numpy as np

from ref_common import Ref
from skfolio.attribution import (
    predicted_factor_attribution,
    realized_factor_attribution,
    rolling_realized_factor_attribution,
)
from skfolio.prior._model._family_constraint_basis import (
    FamilyConstraint,
    FamilyConstraintBasis,
)

r = Ref("reference_attribution.txt")
rng = np.random.default_rng(42)
T, N, K = 40, 6, 5
assets = [f"A{i}" for i in range(N)]
factors = [f"F{k}" for k in range(K)]
families = np.array(["style", "style", "industry", "industry", "currency"])
families_nocur = np.array(["style", "style", "industry", "industry", "market"])

w = rng.uniform(0.05, 0.3, N)
w /= w.sum()
B = rng.uniform(-0.5, 1.5, (N, K))
A = rng.normal(0, 0.01, (K, K))
F = A @ A.T + np.diag(rng.uniform(1e-5, 4e-5, K))
idio_var = rng.uniform(2e-5, 8e-5, N)
fmu = rng.normal(2e-4, 1e-4, K)
imu = rng.normal(0, 5e-5, N)
D2 = np.diag(idio_var) + 1e-6 * np.ones((N, N))

r.put("w", w)
r.put("B", B)
r.put("F", F)
r.put("idio_var", idio_var)
r.put("fmu", fmu)
r.put("imu", imu)
r.put("D2", D2)

# time series inputs
fr = rng.normal(3e-4, 0.01, (T, K))
B3 = B[None] + rng.normal(0, 0.1, (T, N, K))
eps = rng.normal(0, 0.005, (T, N))
W2 = w[None] + rng.uniform(-0.02, 0.02, (T, N))
W2 /= W2.sum(axis=1, keepdims=True)
q = rng.uniform(0.5, 2.0, (T, N))
s2 = rng.uniform(1e-5, 5e-5, (T, N))
noise = rng.normal(0, 0.0005, T)
r.put("fr", fr)
r.put("B3", B3)
r.put("eps", eps)
r.put("W2", W2)
r.put("q", q)
r.put("s2", s2)
r.put("noise", noise)


def put_component(tag, c):
    unc = np.nan if c.mu_uncertainty is None else c.mu_uncertainty
    r.put(tag, [c.vol_contrib, c.pct_total_variance, c.mu_contrib, c.vol, c.corr_with_ptf, unc])


def put_attr(tag, a, families_used=None):
    put_component(tag + "_sys", a.systematic)
    put_component(tag + "_idio", a.idio)
    put_component(tag + "_total", a.total)
    if a.unattributed is not None:
        put_component(tag + "_unattr", a.unattributed)
    f = a.factors
    r.put(tag + "_f_exposure", f.exposure)
    if f.exposure_std is not None:
        r.put(tag + "_f_exposure_std", f.exposure_std)
    r.put(tag + "_f_vol", f.vol)
    r.put(tag + "_f_mu", f.mu)
    r.put(tag + "_f_corr", f.corr_with_ptf)
    r.put(tag + "_f_vol_contrib", f.vol_contrib)
    r.put(tag + "_f_pct", f.pct_total_variance)
    r.put(tag + "_f_mu_contrib", f.mu_contrib)
    if f.mu_contrib_uncertainty is not None:
        r.put(tag + "_f_unc", f.mu_contrib_uncertainty)
    if a.families is not None:
        fam = a.families
        u = sorted(set(families_used))
        r.put(tag + "_fam_order", [u.index(n) + 1 for n in fam.names])
        r.put(tag + "_fam_exposure", fam.exposure)
        if fam.exposure_std is not None:
            r.put(tag + "_fam_exposure_std", fam.exposure_std)
        r.put(tag + "_fam_vol_contrib", fam.vol_contrib)
        r.put(tag + "_fam_pct", fam.pct_total_variance)
        r.put(tag + "_fam_mu_contrib", fam.mu_contrib)
        if fam.mu_contrib_uncertainty is not None:
            r.put(tag + "_fam_unc", fam.mu_contrib_uncertainty)
    if a.assets is not None:
        s = a.assets
        for name in ["weight", "vol", "mu", "corr_with_ptf", "systematic_vol_contrib",
                     "idio_vol_contrib", "vol_contrib", "pct_total_variance",
                     "systematic_mu_contrib", "idio_mu_contrib", "mu_contrib"]:
            r.put(tag + "_a_" + name, getattr(s, name))
        if s.weight_std is not None:
            r.put(tag + "_a_weight_std", s.weight_std)
    if a.asset_by_factor_contrib is not None:
        r.put(tag + "_abf_vol", a.asset_by_factor_contrib.vol_contrib)
        r.put(tag + "_abf_mu", a.asset_by_factor_contrib.mu_contrib)


# predicted: diagonal idiosyncratic variances, with families
a = predicted_factor_attribution(weights=w, loading_matrix=B, factor_covariance=F,
                                 idio_covariance=idio_var, asset_names=assets,
                                 factor_names=factors, factor_families=families, factor_mu=fmu,
                                 idio_mu=imu)
put_attr("p1", a, families)
# predicted: full idiosyncratic covariance, no families, monthly annualization
a = predicted_factor_attribution(weights=w, loading_matrix=B, factor_covariance=F,
                                 idio_covariance=D2, asset_names=assets, factor_names=factors,
                                 annualization_factor=12.0)
put_attr("p2", a)
# predicted: non-investable asset with zero weight
Bn = B.copy()
Bn[2, 1] = np.nan
wn = w.copy()
wn[2] = 0.0
iv = idio_var.copy()
iv[4] = np.nan
wn[4] = 0.0
wn /= wn.sum()
r.put("wn", wn)
a = predicted_factor_attribution(weights=wn, loading_matrix=Bn, factor_covariance=F,
                                 idio_covariance=iv, asset_names=assets, factor_names=factors,
                                 factor_mu=fmu)
put_attr("p3", a)

# realized, static exposures and weights
pr1 = (fr @ B.T + eps) @ w + noise
r.put("pr1", pr1)
a = realized_factor_attribution(asset_names=assets, factor_names=factors,
                                factor_families=families_nocur, weights=w, factor_returns=fr,
                                portfolio_returns=pr1, exposures=B, idio_returns=eps)
put_attr("r1", a, families_nocur)

# realized, static exposures, time-varying weights, uncertainty
pr2 = ((fr @ B.T + eps) * W2).sum(axis=1)
r.put("pr2", pr2)
a = realized_factor_attribution(asset_names=assets, factor_names=factors,
                                factor_families=families, weights=W2, factor_returns=fr,
                                portfolio_returns=pr2, exposures=B, idio_returns=eps,
                                regression_weights=q, idio_variances=s2,
                                compute_uncertainty=True, annualization_factor=12.0)
put_attr("r2", a, families)

# realized, time-varying exposures (lag 1) with inactive entries, uncertainty
B3n = B3.copy()
B3n[5:9, 3, :] = np.nan
epsn = eps.copy()
epsn[20:23, 1] = np.nan
s2n = s2.copy()
s2n[0:4, 0] = np.nan
r.put("nan_spec", [0])
pr3 = np.einsum("tnk,tk->tn", np.concatenate([B3[:1], B3[:-1]]), fr) @ w + noise
r.put("pr3", pr3)
a = realized_factor_attribution(asset_names=assets, factor_names=factors,
                                factor_families=families, weights=W2, factor_returns=fr,
                                portfolio_returns=pr3, exposures=B3n, idio_returns=epsn,
                                regression_weights=q, idio_variances=s2n,
                                compute_uncertainty=True)
put_attr("r3", a, families)

# realized, static exposures with NaN idiosyncratic returns (expanded to time-varying)
a = realized_factor_attribution(asset_names=assets, factor_names=factors,
                                factor_families=families_nocur, weights=w, factor_returns=fr,
                                portfolio_returns=pr1, exposures=B, idio_returns=epsn,
                                regression_weights=q, idio_variances=s2,
                                compute_uncertainty=True)
put_attr("r4", a, families_nocur)

# realized with a family-constraint basis (industry family F2, F3 with F2 dropped)
ratios = rng.uniform(0.5, 1.5, (T, 1))
r.put("ratios", ratios)
basis = FamilyConstraintBasis(
    n_full_factors=K,
    family_constraints=(FamilyConstraint("industry", np.array([2, 3]), 0),),
    constraint_ratios=ratios,
)
a = realized_factor_attribution(asset_names=assets, factor_names=factors,
                                factor_families=families, weights=w, factor_returns=fr,
                                portfolio_returns=pr3, exposures=B3, idio_returns=eps,
                                regression_weights=q, idio_variances=s2,
                                compute_uncertainty=True, family_constraint_basis=basis)
put_attr("r5", a, families)

# rolling realized attribution
obs = [f"2024-01-{i + 1:02d}" if i < 31 else f"2024-02-{i - 30:02d}" for i in range(T)]
a = rolling_realized_factor_attribution(observations=np.array(obs), window_size=15, step=6,
                                        asset_names=assets, factor_names=factors,
                                        factor_families=families, weights=W2,
                                        factor_returns=fr, portfolio_returns=pr3,
                                        exposures=B3n, idio_returns=epsn,
                                        regression_weights=q, idio_variances=s2n,
                                        compute_uncertainty=True,
                                        compute_asset_factor_contribs=True)
n_windows = len(a.observations)
r.put("roll_n", [n_windows])
r.put("roll_obs_pos", [obs.index(o) + 1 for o in a.observations])
for i in range(n_windows):
    put_attr(f"w{i}", a[i], families)

r.save()

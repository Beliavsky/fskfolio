"""Reference values for test/test_cs_linear_model.f90."""
import numpy as np
from sklearn.linear_model import Ridge

from ref_common import Ref
from skfolio.linear_model import CSLinearRegression, CSLinearRegressorWrapper

r = Ref("reference_cs_linear_model.txt")
rng = np.random.default_rng(5)
T, N, K = 4, 30, 3
X = rng.normal(size=(T, N, K))
beta = rng.normal(size=(T, K))
y = np.einsum("tnk,tk->tn", X, beta) + 0.3 * rng.normal(size=(T, N)) + 0.1
W = rng.uniform(0.0, 2.0, size=(T, N))
W[:, :3] = 0.0
X[1, 0, 1] = np.nan  # zero weight, so allowed
r.put("X", np.nan_to_num(X, nan=-999))
r.put("y", y)
r.put("W", W)
m = CSLinearRegression().fit(X, y, cs_weights=W)
r.put("lr_coef", m.coef_)
r.put("lr_intercept", m.intercept_)
r.put("lr_score", m.score(X, y, cs_weights=W))
m = CSLinearRegression(fit_intercept=True).fit(X, y, cs_weights=W)
r.put("lri_coef", m.coef_)
r.put("lri_intercept", m.intercept_)
r.put("lri_nvalid", m.n_valid_assets_)
m = CSLinearRegressorWrapper(Ridge(alpha=2.0)).fit(X, y, cs_weights=W)
r.put("ridge_coef", m.coef_)
r.put("ridge_intercept", m.intercept_)
r.save()

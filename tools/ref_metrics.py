"""Reference values for test/test_metrics.f90 (covariance forecast metrics)."""
import numpy as np
import scipy.stats as sst

import skfolio.metrics as sm
from ref_common import Ref, sp500_returns
from skfolio.moments import EmpiricalCovariance

r = Ref("reference_metrics.txt")
X = sp500_returns(start="2021-01-01").values
train, test = X[:300], X[300:330].copy()
test[2, 4] = np.nan
test[:, 7] = np.nan
est = EmpiricalCovariance().fit(train)
r.put("cov", est.covariance_)
r.put("test", np.nan_to_num(test, nan=-999))
r.put("maha", sm.mahalanobis_calibration_ratio(est, test))
r.put("diag", sm.diagonal_calibration_ratio(est, test))
r.put("pvar", sm.portfolio_variance_calibration_ratio(est, test))
W = np.vstack([np.full(20, 0.05), np.linspace(1, 2, 20)])
r.put("W", W)
r.put("pvar_w", sm.portfolio_variance_calibration_ratio(est, test, portfolio_weights=W))
r.put("qlike_w", sm.portfolio_variance_qlike_loss(est, test, portfolio_weights=W))
d = np.array([1.0, 5.0, 30.0, 40.0, np.nan, 12.0])
r.put("exceed", sm.exceedance_rate(d, n_features=10, confidence_level=0.95))
r.put("chi2", [sst.chi2.ppf(0.95, 10), sst.chi2.ppf(0.01, 3), sst.chi2.ppf(0.999, 40)])
r.put("qlike", sm.qlike_loss(test[:, 0], np.full(30, 4e-4)))
r.save()

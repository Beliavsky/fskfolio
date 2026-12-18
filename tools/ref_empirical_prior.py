"""Reference values for test/test_empirical_prior.f90."""
from ref_common import Ref, sp500_returns
from skfolio.moments import EWCovariance, EWMu, LedoitWolf
from skfolio.prior import EmpiricalPrior

r = Ref("reference_empirical_prior.txt")
X = sp500_returns(start="2020-01-01").values
rd = EmpiricalPrior().fit(X).return_distribution_
r.put("mu", rd.mu)
r.put("cov", rd.covariance)
rd = EmpiricalPrior(is_log_normal=True, investment_horizon=252).fit(X).return_distribution_
r.put("ln_mu", rd.mu)
r.put("ln_cov", rd.covariance)
rd = EmpiricalPrior(covariance_estimator=LedoitWolf()).fit(X).return_distribution_
r.put("lw_cov", rd.covariance)
p = EmpiricalPrior(mu_estimator=EWMu(), covariance_estimator=EWCovariance(), max_history=300)
p.partial_fit(X[:400])
p.partial_fit(X[400:])
rd = p.return_distribution_
r.put("pf_mu", rd.mu)
r.put("pf_cov", rd.covariance)
r.put("pf_nret", rd.returns.shape[0])
r.save()

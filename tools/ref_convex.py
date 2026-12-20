"""Reference values for test/test_convex.f90: MeanRisk, RiskBudgeting, MaximumDiversification,
DistributionallyRobustCVaR, BenchmarkTracker and the uncertainty sets (solver CLARABEL).

S&P 500 dataset returns from 2020-01-01 (20 assets). Fitted weights are written as
"<case>_w" (efficient frontiers row by row).
"""
import time

import numpy as np

from ref_common import Ref, sp500_returns
from skfolio.datasets import load_sp500_index
from skfolio.measures import RiskMeasure
from skfolio.optimization import (
    BenchmarkTracker,
    DistributionallyRobustCVaR,
    MaximumDiversification,
    MeanRisk,
    ObjectiveFunction,
    RiskBudgeting,
)
from skfolio.preprocessing import prices_to_returns
from skfolio.prior import BasePrior, ReturnDistribution, TimeSeriesFactorModel
from skfolio.uncertainty_set import (
    BootstrapCovarianceUncertaintySet,
    BootstrapMuUncertaintySet,
    EmpiricalCovarianceUncertaintySet,
    EmpiricalMuUncertaintySet,
    OrthogonalCovarianceUncertaintySet,
    OrthogonalMuUncertaintySet,
)

r = Ref("reference_convex.txt")
X = sp500_returns(start="2020-01-01")
x = X.to_numpy()
n, m = x.shape
r.put("shape", x.shape)
names = list(X.columns)

OF = ObjectiveFunction
RM = RiskMeasure


def put(name, model, data=X, y=None, **kw):
    t = time.time()
    model.fit(data, y, **kw)
    w = model.weights_
    r.put(name + "_w", w)
    print(f"{name:28s} {time.time() - t:6.2f}s")
    return model


# min risk for every measure
MEASURES = [
    RM.VARIANCE, RM.SEMI_VARIANCE, RM.STANDARD_DEVIATION, RM.SEMI_DEVIATION,
    RM.MEAN_ABSOLUTE_DEVIATION, RM.CVAR, RM.EVAR, RM.WORST_REALIZATION, RM.CDAR,
    RM.MAX_DRAWDOWN, RM.AVERAGE_DRAWDOWN, RM.EDAR, RM.FIRST_LOWER_PARTIAL_MOMENT,
    RM.ULCER_INDEX, RM.GINI_MEAN_DIFFERENCE,
]
for k, rm in enumerate(MEASURES):
    # the sorting network of the Gini mean difference is large: last 250 observations
    data = X.iloc[-250:] if rm == RM.GINI_MEAN_DIFFERENCE else X
    put(f"minrisk_{k + 1}", MeanRisk(risk_measure=rm), data=data)

# max ratio
for k, rm in enumerate([RM.VARIANCE, RM.STANDARD_DEVIATION, RM.SEMI_DEVIATION, RM.CVAR,
                        RM.CDAR, RM.EVAR, RM.MEAN_ABSOLUTE_DEVIATION, RM.ULCER_INDEX]):
    put(f"ratio_{k + 1}", MeanRisk(objective_function=OF.MAXIMIZE_RATIO, risk_measure=rm))
put("ratio_gmd", MeanRisk(objective_function=OF.MAXIMIZE_RATIO,
                          risk_measure=RM.GINI_MEAN_DIFFERENCE), data=X.iloc[-250:])
put("ratio_rf", MeanRisk(objective_function=OF.MAXIMIZE_RATIO, risk_free_rate=0.0002))

# max utility
put("util_var", MeanRisk(objective_function=OF.MAXIMIZE_UTILITY, risk_aversion=10.0))
put("util_cvar", MeanRisk(objective_function=OF.MAXIMIZE_UTILITY, risk_measure=RM.CVAR,
                          risk_aversion=0.5))
put("util_semivar", MeanRisk(objective_function=OF.MAXIMIZE_UTILITY,
                             risk_measure=RM.SEMI_VARIANCE, risk_aversion=20.0))

# max return with risk limits
put("maxret_var", MeanRisk(objective_function=OF.MAXIMIZE_RETURN, max_variance=0.0003))
put("maxret_cvar", MeanRisk(objective_function=OF.MAXIMIZE_RETURN, max_cvar=0.03))
put("maxret_cdar", MeanRisk(objective_function=OF.MAXIMIZE_RETURN, max_cdar=0.15))
put("maxret_multi", MeanRisk(objective_function=OF.MAXIMIZE_RETURN, max_std=None)
    if False else MeanRisk(objective_function=OF.MAXIMIZE_RETURN, max_standard_deviation=0.018,
                           max_worst_realization=0.08, max_semi_variance=0.0002))
put("ratio_maxvar", MeanRisk(objective_function=OF.MAXIMIZE_RATIO, max_variance=0.0003))
put("minrisk_minret", MeanRisk(risk_measure=RM.CVAR, min_return=0.001))
mr = put("minret_array", MeanRisk(min_return=[0.0008, 0.001, 0.0012]))

# efficient frontiers
put("ef_var", MeanRisk(efficient_frontier_size=5))
put("ef_cvar", MeanRisk(risk_measure=RM.CVAR, efficient_frontier_size=5))

# bounds and budgets
minw = np.zeros(m)
minw[:3] = 0.02
maxw = np.full(m, 0.15)
maxw[5] = 0.05
put("bounds", MeanRisk(min_weights=minw, max_weights=maxw))
r.put("minw", minw)
r.put("maxw", maxw)
put("budget_half", MeanRisk(objective_function=OF.MAXIMIZE_UTILITY, budget=0.5))
put("budget_range", MeanRisk(objective_function=OF.MAXIMIZE_RETURN, budget=None,
                             min_budget=0.3, max_budget=0.8, max_variance=0.0002))
put("longshort", MeanRisk(objective_function=OF.MAXIMIZE_UTILITY, risk_aversion=5.0,
                          min_weights=-0.2, max_weights=0.5, max_short=0.3, max_long=1.3))
put("longshort_ratio", MeanRisk(objective_function=OF.MAXIMIZE_RATIO, min_weights=-0.3,
                                max_weights=0.6, budget=1.0, max_short=0.5))

# groups and linear constraints
groups = [["Equity"] * 3 + ["Fund"] * 4 + ["Bond"] * (m - 7),
          ["US"] * 2 + ["Europe"] * 8 + ["Japan"] * (m - 10)]
eqs = ["Equity <= 0.5 * Bond", "US >= 0.1", "Europe >= 0.5 * Fund", "Japan <= 0.3",
       f"{names[0]} >= 0.05"]
r.put("groups_equity", [1.0 if g == "Equity" else 0.0 for g in groups[0]])
put("linear", MeanRisk(groups=groups, linear_constraints=eqs))
put("linear_ratio", MeanRisk(objective_function=OF.MAXIMIZE_RATIO, risk_measure=RM.CVAR,
                             groups=groups, linear_constraints=eqs))
left = np.zeros((2, m))
left[0, :5] = 1.0
left[1, 10] = -1.0
left[1, 11] = 1.0
right = np.array([0.3, 0.0])
r.put("left_ineq", left)
r.put("right_ineq", right)
put("ineq_matrix", MeanRisk(objective_function=OF.MAXIMIZE_UTILITY, risk_aversion=3.0,
                            left_inequality=left, right_inequality=right))

# costs, fees, turnover
prev = np.zeros(m)
prev[:10] = 0.1
tc = np.linspace(0.0005, 0.002, m)
fees = np.linspace(0.00001, 0.00005, m)
r.put("prev", prev)
r.put("tc", tc)
r.put("fees", fees)
put("costs_util", MeanRisk(objective_function=OF.MAXIMIZE_UTILITY, risk_aversion=5.0,
                           transaction_costs=tc, management_fees=fees, previous_weights=prev))
put("costs_cvar", MeanRisk(risk_measure=RM.CVAR, transaction_costs=tc, management_fees=fees,
                           previous_weights=prev))
put("costs_ratio", MeanRisk(objective_function=OF.MAXIMIZE_RATIO, transaction_costs=tc,
                            management_fees=fees, previous_weights=prev))
put("turnover", MeanRisk(max_turnover=0.05, previous_weights=prev))
put("l1", MeanRisk(objective_function=OF.MAXIMIZE_UTILITY, l1_coef=0.0005, min_weights=-1.0,
                   risk_aversion=5.0))
put("l2", MeanRisk(objective_function=OF.MAXIMIZE_RETURN, l2_coef=0.001, max_cvar=0.04))
put("l2_ratio", MeanRisk(objective_function=OF.MAXIMIZE_RATIO, l2_coef=0.0001))
target = np.full(m, 1.0 / m)
put("target", MeanRisk(target_weights=target, max_weights=0.2))
put("mar", MeanRisk(risk_measure=RM.SEMI_DEVIATION, min_acceptable_return=0.0005))

# tracking error against the S&P 500 index
index = prices_to_returns(load_sp500_index().loc["2020-01-01":]).to_numpy().ravel()
assert len(index) == n
put("tracking", MeanRisk(objective_function=OF.MAXIMIZE_RETURN, max_tracking_error=0.006),
    y=index)


# sample weights through a fixed prior
class FixedPrior(BasePrior):
    def __init__(self, rd=None):
        self.rd = rd

    def fit(self, X, y=None, **kw):
        self.return_distribution_ = self.rd
        return self


sw = np.linspace(1.0, 3.0, n)
sw /= sw.sum()
cov_w = np.cov(x, rowvar=False, aweights=sw)
mu_w = sw @ x
rd = ReturnDistribution(mu=mu_w, covariance=cov_w, returns=x, sample_weight=sw)
r.put("sw", sw)
r.put("sw_mu", mu_w)
r.put("sw_cov", cov_w)
for k, rm in enumerate([RM.CVAR, RM.SEMI_VARIANCE, RM.MEAN_ABSOLUTE_DEVIATION, RM.CDAR,
                        RM.EVAR, RM.SEMI_DEVIATION]):
    put(f"sw_{k + 1}", MeanRisk(risk_measure=rm, prior_estimator=FixedPrior(rd)))

# risk budgeting
put("rb_var", RiskBudgeting())
budget = np.linspace(1.0, 2.0, m)
r.put("risk_budget", budget)
put("rb_var_budget", RiskBudgeting(risk_budget=budget))
put("rb_cvar", RiskBudgeting(risk_measure=RM.CVAR))
put("rb_cdar_budget", RiskBudgeting(risk_measure=RM.CDAR, risk_budget=budget, max_weights=0.1))

# maximum diversification, DRO, benchmark tracker
put("maxdiv", MaximumDiversification())
put("maxdiv_bounds", MaximumDiversification(max_weights=0.1))
put("dro", DistributionallyRobustCVaR())
put("dro_2", DistributionallyRobustCVaR(risk_aversion=2.0, wasserstein_ball_radius=0.005,
                                        cvar_beta=0.9))
put("bt", BenchmarkTracker(), y=index)
put("bt_cvar", BenchmarkTracker(risk_measure=RM.CVAR), y=index)

# uncertainty sets
us = EmpiricalMuUncertaintySet().fit(X).uncertainty_set_
r.put("emp_mu_radius", us.radius)
r.put("emp_mu_geometry", us.geometry)
us = EmpiricalMuUncertaintySet(diagonal=False, confidence_level=0.9).fit(X).uncertainty_set_
r.put("emp_mu_nd_radius", us.radius)
r.put("emp_mu_nd_geometry", us.geometry)
X5 = X.iloc[:, :5]
us = EmpiricalCovarianceUncertaintySet().fit(X5).uncertainty_set_
r.put("emp_cov_radius", us.radius)
r.put("emp_cov_geometry", us.geometry)
us = EmpiricalCovarianceUncertaintySet(diagonal=False).fit(X5).uncertainty_set_
r.put("emp_cov_nd_geometry", us.geometry)
us = BootstrapMuUncertaintySet(n_bootstrap_samples=200, seed=42).fit(X).uncertainty_set_
r.put("boot_mu_radius", us.radius)
r.put("boot_mu_geometry", us.geometry)
us = BootstrapCovarianceUncertaintySet(n_bootstrap_samples=100, seed=7, block_size=5.0).fit(
    X5).uncertainty_set_
r.put("boot_cov_geometry", us.geometry)

put("robust_mu", MeanRisk(objective_function=OF.MAXIMIZE_UTILITY, risk_aversion=5.0,
                          mu_uncertainty_set_estimator=EmpiricalMuUncertaintySet()))
put("robust_mu_ratio", MeanRisk(objective_function=OF.MAXIMIZE_RATIO,
                                mu_uncertainty_set_estimator=EmpiricalMuUncertaintySet(
                                    confidence_level=0.5)))
put("robust_cov", MeanRisk(covariance_uncertainty_set_estimator=EmpiricalCovarianceUncertaintySet(
    confidence_level=0.5)), data=X5)
put("robust_cov_util", MeanRisk(
    objective_function=OF.MAXIMIZE_UTILITY, risk_aversion=20.0,
    covariance_uncertainty_set_estimator=EmpiricalCovarianceUncertaintySet(confidence_level=0.5)),
    data=X5)
put("robust_cov_ratio", MeanRisk(
    objective_function=OF.MAXIMIZE_RATIO,
    covariance_uncertainty_set_estimator=EmpiricalCovarianceUncertaintySet(confidence_level=0.5)),
    data=X5)
put("robust_boot_mu", MeanRisk(
    objective_function=OF.MAXIMIZE_UTILITY, risk_aversion=5.0,
    mu_uncertainty_set_estimator=BootstrapMuUncertaintySet(n_bootstrap_samples=200, seed=42)))

# orthogonal sets with a factor model prior
from skfolio.datasets import load_factors_dataset  # noqa: E402

F = prices_to_returns(load_factors_dataset().loc["2020-01-01":])
Xf = X.loc[F.index]
fm = TimeSeriesFactorModel().fit(Xf, factors=F)
rdf = fm.return_distribution_
fmod = rdf.factor_model
cs_w = fmod._resolve_cs_weighting(OrthogonalCovarianceUncertaintySet().cs_weighting, latest=True)
r.put("fm_mu", rdf.mu)
r.put("fm_cov", rdf.covariance)
r.put("fm_returns", rdf.returns)
r.put("fm_loading", fmod.effective_loading_matrix)
r.put("fm_csw", cs_w)
idio = fmod.idio_covariance
r.put("fm_idio", idio if idio.ndim == 1 else np.diag(idio))
ocs = OrthogonalCovarianceUncertaintySet(radius=2.0).fit(Xf, return_distribution=rdf)
r.put("orth_cov_metric", ocs.uncertainty_set_.metric_sqrt)
r.put("orth_cov_rank", ocs.uncertainty_set_.basis.shape[1])
oms = OrthogonalMuUncertaintySet().fit(Xf, return_distribution=rdf).uncertainty_set_
r.put("orth_mu_radius", oms.radius)
r.put("orth_mu_ggt", oms.geometry @ oms.geometry.T)
oms2 = OrthogonalMuUncertaintySet(uncertainty_shape="idio_variance").fit(
    Xf, return_distribution=rdf).uncertainty_set_
r.put("orth_mu2_ggt", oms2.geometry @ oms2.geometry.T)
put("orth_cov", MeanRisk(prior_estimator=TimeSeriesFactorModel(),
                         covariance_uncertainty_set_estimator=OrthogonalCovarianceUncertaintySet(
                             radius=2.0)), data=Xf, factors=F)
put("orth_cov_ratio", MeanRisk(
    objective_function=OF.MAXIMIZE_RATIO, prior_estimator=TimeSeriesFactorModel(),
    covariance_uncertainty_set_estimator=OrthogonalCovarianceUncertaintySet(radius=2.0)),
    data=Xf, factors=F)
put("orth_mu", MeanRisk(objective_function=OF.MAXIMIZE_UTILITY, risk_aversion=5.0,
                        prior_estimator=TimeSeriesFactorModel(),
                        mu_uncertainty_set_estimator=OrthogonalMuUncertaintySet()),
    data=Xf, factors=F)

r.save()

"""Reference values for test/test_hierarchical.f90: naive allocations, HRP, HERC, Schur
complementary allocation, NestedClustersOptimization and StackingOptimization."""
import numpy as np
from ref_common import Ref, sp500_returns
from skfolio import ExtraRiskMeasure, RiskMeasure
from skfolio.cluster import HierarchicalClustering, LinkageMethod
from skfolio.distance import KendallDistance, SpearmanDistance
from skfolio.moments import LedoitWolf
from skfolio.optimization import (EqualWeighted, HierarchicalEqualRiskContribution,
                                  HierarchicalRiskParity, InverseVolatility,
                                  NestedClustersOptimization, SchurComplementary,
                                  StackingOptimization)
from skfolio.prior import EmpiricalPrior
from skfolio.seriation import HierarchicalSeriation, SpectralSeriation

r = Ref("reference_hierarchical.txt")
X = sp500_returns(start="2018-01-01").values
r.put("shape", X.shape)

# naive
r.put("ew", EqualWeighted().fit(X).weights_)
r.put("iv", InverseVolatility().fit(X).weights_)
r.put("iv_lw", InverseVolatility(
    prior_estimator=EmpiricalPrior(covariance_estimator=LedoitWolf())).fit(X).weights_)

# HRP
measures = [("variance", RiskMeasure.VARIANCE), ("std", RiskMeasure.STANDARD_DEVIATION),
            ("semidev", RiskMeasure.SEMI_DEVIATION), ("mad", RiskMeasure.MEAN_ABSOLUTE_DEVIATION),
            ("cvar", RiskMeasure.CVAR), ("evar", RiskMeasure.EVAR),
            ("worst", RiskMeasure.WORST_REALIZATION), ("cdar", RiskMeasure.CDAR),
            ("mdd", RiskMeasure.MAX_DRAWDOWN), ("add", RiskMeasure.AVERAGE_DRAWDOWN),
            ("edar", RiskMeasure.EDAR), ("ulcer", RiskMeasure.ULCER_INDEX),
            ("gini", RiskMeasure.GINI_MEAN_DIFFERENCE), ("flpm", RiskMeasure.FIRST_LOWER_PARTIAL_MOMENT),
            ("var", ExtraRiskMeasure.VALUE_AT_RISK), ("dar", ExtraRiskMeasure.DRAWDOWN_AT_RISK),
            ("erm", ExtraRiskMeasure.ENTROPIC_RISK_MEASURE),
            ("fcm", ExtraRiskMeasure.FOURTH_CENTRAL_MOMENT)]
for name, rm in measures:
    r.put("hrp_" + name, HierarchicalRiskParity(risk_measure=rm).fit(X).weights_)
for m in LinkageMethod:
    hc = HierarchicalClustering(linkage_method=m)
    r.put(f"hrp_link_{m.value}", HierarchicalRiskParity(
        risk_measure=RiskMeasure.CVAR, hierarchical_clustering_estimator=hc).fit(X).weights_)
r.put("hrp_bounds", HierarchicalRiskParity(min_weights=0.02, max_weights=0.1).fit(X).weights_)
r.put("hrp_kendall", HierarchicalRiskParity(
    distance_estimator=KendallDistance(absolute=True)).fit(X).weights_)
r.put("hrp_spectral", HierarchicalRiskParity(
    seriation_estimator=SpectralSeriation()).fit(X).weights_)
r.put("hrp_noopt", HierarchicalRiskParity(
    seriation_estimator=HierarchicalSeriation(optimal_ordering=False)).fit(X).weights_)
r.put("hrp_xprior", HierarchicalRiskParity(
    distance_estimator=SpearmanDistance(), distance_from_prior=False,
    prior_estimator=EmpiricalPrior(covariance_estimator=LedoitWolf())).fit(X).weights_)
prev = np.full(X.shape[1], 1 / X.shape[1])
tc = np.linspace(0.001, 0.003, X.shape[1])
r.put("hrp_costs", HierarchicalRiskParity(
    risk_measure=RiskMeasure.CVAR, previous_weights=prev, transaction_costs=tc,
    management_fees=0.0001).fit(X).weights_)

# HERC
for name, rm in [("variance", RiskMeasure.VARIANCE), ("cvar", RiskMeasure.CVAR),
                 ("cdar", RiskMeasure.CDAR), ("mad", RiskMeasure.MEAN_ABSOLUTE_DEVIATION)]:
    est = HierarchicalEqualRiskContribution(risk_measure=rm).fit(X)
    r.put("herc_" + name, est.weights_)
r.put("herc_nclusters", est.hierarchical_clustering_estimator_.n_clusters_)
for m in [LinkageMethod.SINGLE, LinkageMethod.AVERAGE, LinkageMethod.COMPLETE]:
    r.put(f"herc_link_{m.value}", HierarchicalEqualRiskContribution(
        hierarchical_clustering_estimator=HierarchicalClustering(linkage_method=m)).fit(X).weights_)
r.put("herc_max4", HierarchicalEqualRiskContribution(
    hierarchical_clustering_estimator=HierarchicalClustering(max_clusters=4)).fit(X).weights_)
r.put("herc_bounds", HierarchicalEqualRiskContribution(max_weights=0.08).fit(X).weights_)

# Schur
for g in [0.0, 0.25, 0.5, 1.0]:
    est = SchurComplementary(gamma=g).fit(X)
    r.put(f"schur_{g}", est.weights_)
    r.put(f"schur_{g}_eff", est.effective_gamma_)
for g in [0.1, 0.3]:
    est = SchurComplementary(gamma=g, keep_monotonic=False).fit(X)
    r.put(f"schur_nm_{g}", est.weights_)
r.put("schur_bounds", SchurComplementary(min_weights=0.01, max_weights=0.15).fit(X).weights_)

# NCO
nco = NestedClustersOptimization(inner_estimator=HierarchicalRiskParity(),
                                 outer_estimator=InverseVolatility()).fit(X)
r.put("nco_hrp_iv", nco.weights_)
nco = NestedClustersOptimization(inner_estimator=InverseVolatility(),
                                 outer_estimator=HierarchicalRiskParity(), cv="ignore").fit(X)
r.put("nco_iv_hrp_ignore", nco.weights_)
nco = NestedClustersOptimization(
    inner_estimator=EqualWeighted(), outer_estimator=InverseVolatility(), cv=3,
    clustering_estimator=HierarchicalClustering(max_clusters=4)).fit(X)
r.put("nco_ew_iv_cv3", nco.weights_)

# stacking
ests = [("iv", InverseVolatility()), ("hrp", HierarchicalRiskParity()),
        ("herc", HierarchicalEqualRiskContribution())]
st = StackingOptimization(estimators=ests, final_estimator=InverseVolatility()).fit(X)
r.put("stack_iv", st.weights_)
st = StackingOptimization(estimators=ests, final_estimator=HierarchicalRiskParity(),
                          cv="ignore").fit(X)
r.put("stack_hrp_ignore", st.weights_)
# defaults: MeanRisk inner/outer/final estimators
nco = NestedClustersOptimization().fit(X)
r.put("nco_default", nco.weights_)
st = StackingOptimization(estimators=[("iv", InverseVolatility()), ("hrp", HierarchicalRiskParity()),
                                      ("herc", HierarchicalEqualRiskContribution())]).fit(X)
r.put("stack_default", st.weights_)
r.save()

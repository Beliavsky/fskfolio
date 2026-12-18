"""Reference values for test/test_portfolio.f90: Portfolio, MultiPeriodPortfolio, Population."""
import numpy as np

from ref_common import Ref, sp500_returns
from skfolio import MultiPeriodPortfolio, Population, Portfolio
from skfolio.measures import ExtraRiskMeasure, PerfMeasure, RatioMeasure, RiskMeasure

r = Ref("reference_portfolio.txt")
X = sp500_returns(start="2020-01-01")
n, m = X.shape
r.put("shape", X.shape)
w = np.linspace(1.0, 2.0, m)
w = w / w.sum()
prev = np.full(m, 1.0 / m)
tc = np.linspace(0.001, 0.003, m)
fees = np.full(m, 0.0001)
r.put("weights", w)
r.put("prev", prev)
r.put("tc", tc)
r.put("fees", fees)

ALL = list(PerfMeasure) + list(RiskMeasure) + list(ExtraRiskMeasure) + list(RatioMeasure)


def put_measures(tag, p):
    r.put(tag + "_measures", [getattr(p, e.value) for e in ALL])


p = Portfolio(X, weights=w)
put_measures("p", p)
r.put("p_returns_head", p.returns[:10])
r.put("p_contrib_cvar", p.contribution(RiskMeasure.CVAR))
r.put("p_contrib_std", p.contribution(RiskMeasure.STANDARD_DEVIATION))
r.put("p_rolling_sharpe", np.nan_to_num(p.rolling_measure(RatioMeasure.SHARPE_RATIO, window=30).values, nan=-999))
r.put("p_rolling_cdar", np.nan_to_num(p.rolling_measure(RiskMeasure.CDAR, window=50, min_periods=10).values, nan=-999))
r.put("p_diversification", p.diversification)
r.put("p_sric", p.sric)
r.put("p_fitness", p.fitness)

p2 = Portfolio(X, weights=w, previous_weights=prev, transaction_costs=tc, management_fees=fees,
               compounded=True, risk_free_rate=0.0001, min_acceptable_return=0.0002, cvar_beta=0.9,
               evar_beta=0.8, cdar_beta=0.9, edar_beta=0.85, value_at_risk_beta=0.99,
               drawdown_at_risk_beta=0.9, entropic_risk_measure_theta=2.0,
               entropic_risk_measure_beta=0.9, annualization_factor=260)
put_measures("p2", p2)
r.put("p2_cost_fee_turnover", [p2.total_cost, p2.total_fee, p2.turnover])

p3 = Portfolio(X, weights=w * 0.9, weight_drift=True)
put_measures("p3", p3)
r.put("p3_ending", p3.ending_weights)

sw = np.linspace(1, 3, n)
sw = sw / sw.sum()
p4 = Portfolio(X, weights=w, sample_weight=sw)
put_measures("p4", p4)

# multi-period
k = n // 3
parts = []
for i in range(3):
    lo, hi = i * k, (i + 1) * k if i < 2 else n
    wi = np.roll(w, i)
    parts.append(Portfolio(X.iloc[lo:hi], weights=wi, previous_weights=prev if i == 0 else np.roll(w, i - 1),
                           transaction_costs=tc))
mpp = MultiPeriodPortfolio(parts)
put_measures("mpp", mpp)
r.put("mpp_turnover", mpp.turnover.values)
r.put("mpp_split", [k])

# population
rng = np.random.default_rng(1)
pops = []
W = rng.dirichlet(np.ones(m), size=12)
r.put("pop_weights", W)
for i in range(12):
    pops.append(Portfolio(X, weights=W[i], name=f"p{i}", fitness_measures=[PerfMeasure.MEAN, RiskMeasure.CVAR]))
pop = Population(pops)
fronts = pop.non_dominated_sort()
flat = []
for f in fronts:
    flat.append(len(f))
    flat.extend(sorted(f))
r.put("pop_fronts", flat)
r.put("pop_sharpe", pop.measures(RatioMeasure.SHARPE_RATIO))
srt = pop.sort_measure(RiskMeasure.CVAR)
r.put("pop_sort_cvar", [int(p.name[1:]) for p in srt])
r.put("pop_quantile", [int(pop.quantile(RiskMeasure.CVAR, 0.3).name[1:]),
                       int(pop.min_measure(RatioMeasure.SHARPE_RATIO).name[1:]),
                       int(pop.max_measure(RatioMeasure.SHARPE_RATIO).name[1:])])
r.save()

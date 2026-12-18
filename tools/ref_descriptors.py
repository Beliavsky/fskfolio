"""Reference values for test/test_descriptors.f90 (skfolio.descriptor) on the synthetic panel of
ref_panel.py: every descriptor in batch mode (fit_transform), the online mode
(partial_fit_transform over two batches) and the S&P 500 returns for the return-only
descriptors.
"""
import numpy as np

from ref_common import Ref
from ref_panel import put_panel, synthetic_panel
from skfolio.containers import AssetPanel, Field2D
from skfolio.datasets import load_sp500_dataset
from skfolio.descriptor import (
    AccrualsCashFlow,
    AnalystDispersionToPrice,
    AssetsGrowthRate,
    AssetTurnover,
    BookLeverage,
    BookToPrice,
    CapexToAssetsChangeInIntensity,
    CashFlowToAssets,
    CashFlowToPrice,
    DaysToCover,
    DebtToAssets,
    DividendToPrice,
    EarningsChangeToPrice,
    EarningsToPrice,
    EbitdaToEnterpriseValue,
    EWAmihudIlliquidity,
    EWDownsideBeta,
    EWDownsideVolatility,
    EWMacroSensitivity,
    EWMarketBeta,
    EWMomentum,
    EWResidualDownsideVolatility,
    EWResidualVolatility,
    EWShareTurnover,
    EWVolatility,
    ForwardDividendToPrice,
    ForwardEarningsToPrice,
    GrossMargin,
    GrossProfitability,
    IssuanceGrowthRate,
    LogMarketCap,
    MarketLeverage,
    MaxReturn,
    Passthrough,
    ReturnOnAssets,
    ReturnOnEquity,
    Reversal,
    RollingMomentum,
    SalesGrowthRate,
    SalesToEnterpriseValue,
    SalesToPrice,
    ShareholderYield,
    ShortInterest,
)

r = Ref("reference_descriptors.txt")
X = synthetic_panel()
put_panel(r, X)
rng = np.random.default_rng(5)
ref_returns = rng.normal(0.0, 0.01, X.n_observations)
ref_returns[40] = np.nan
r.put("reference_returns", ref_returns)

descriptors = {
    "passthrough": Passthrough("sales_ttm"),
    "dividend_to_price": DividendToPrice(),
    "forward_dividend_to_price": ForwardDividendToPrice(),
    "shareholder_yield": ShareholderYield(),
    "accruals_cash_flow": AccrualsCashFlow(),
    "analyst_dispersion_to_price": AnalystDispersionToPrice(),
    "earnings_to_price": EarningsToPrice(),
    "ebitda_to_enterprise_value": EbitdaToEnterpriseValue(),
    "forward_earnings_to_price": ForwardEarningsToPrice(),
    "book_leverage": BookLeverage(),
    "debt_to_assets": DebtToAssets(),
    "market_leverage": MarketLeverage(),
    "asset_turnover": AssetTurnover(),
    "cash_flow_to_assets": CashFlowToAssets(),
    "gross_margin": GrossMargin(),
    "gross_profitability": GrossProfitability(),
    "return_on_assets": ReturnOnAssets(),
    "return_on_equity": ReturnOnEquity(),
    "sales_to_enterprise_value": SalesToEnterpriseValue(),
    "book_to_price": BookToPrice(),
    "cash_flow_to_price": CashFlowToPrice(),
    "sales_to_price": SalesToPrice(),
    "log_market_cap": LogMarketCap(),
    "short_interest": ShortInterest(),
    "assets_growth_rate": AssetsGrowthRate(lag=20),
    "sales_growth_rate": SalesGrowthRate(lag=20),
    "issuance_growth_rate": IssuanceGrowthRate(lag=20),
    "earnings_change_to_price": EarningsChangeToPrice(lag=20),
    "capex_change_in_intensity": CapexToAssetsChangeInIntensity(lag=20),
    "ew_momentum": EWMomentum(half_life=10, skip=5),
    "ew_momentum_exp": EWMomentum(half_life=8, skip=0, min_periods=3, exponentiate=True),
    "rolling_momentum": RollingMomentum(window=20, skip=5, exponentiate=True),
    "reversal": Reversal(window=10),
    "max_return": MaxReturn(window=10),
    "ew_share_turnover": EWShareTurnover(half_life=10),
    "ew_amihud": EWAmihudIlliquidity(half_life=10, min_periods=5),
    "days_to_cover": DaysToCover(half_life=10),
    "ew_volatility": EWVolatility(half_life=10),
    "ew_downside_volatility": EWDownsideVolatility(half_life=10, min_acceptable_return=0.001),
    "ew_residual_volatility": EWResidualVolatility(half_life=10, beta_half_life=15),
    "ew_residual_downside_volatility": EWResidualDownsideVolatility(
        half_life=10, beta_half_life=15, min_acceptable_return=-0.001
    ),
    "ew_market_beta": EWMarketBeta(half_life=20),
    "ew_market_beta_agg": EWMarketBeta(half_life=10, aggregation_period=3, min_periods=4),
    "ew_market_beta_shrink": EWMarketBeta(
        half_life=20, shrinkage_group="industry", min_group_size=2,
        shrinkage_bounds=(0.1, 0.9)
    ),
    "ew_downside_beta": EWDownsideBeta(half_life=20, min_acceptable_return=0.0005),
}
for name, d in descriptors.items():
    r.put(name, d.fit_transform(X))

macro = EWMacroSensitivity(half_life=20)
r.put("ew_macro", macro.fit_transform(X, reference_returns=ref_returns))
macro = EWMacroSensitivity(half_life=10, aggregation_period=2, min_periods=5)
r.put("ew_macro_agg", macro.fit_transform(X, reference_returns=ref_returns))

# online: two batches of partial_fit_transform
split = 70
online = ["assets_growth_rate", "ew_momentum", "rolling_momentum", "reversal", "max_return",
          "ew_amihud", "days_to_cover", "ew_residual_volatility", "ew_market_beta_agg",
          "ew_market_beta_shrink", "ew_downside_beta", "capex_change_in_intensity"]
for name in online:
    d = descriptors[name]
    d.fit_transform(X[:1])  # reset the state through a fit, then start over
    d2 = type(d)(**d.get_params())
    a = d2.partial_fit_transform(X[:split])
    b = d2.partial_fit_transform(X[split:])
    r.put("online_" + name, np.vstack([a, b]))

# S&P 500 returns for the return-only descriptors
prices = load_sp500_dataset().iloc[-300:, :8]
ret = prices.pct_change().iloc[1:].to_numpy()
S = AssetPanel(fields={"returns": Field2D(ret)}, observations=prices.index[1:],
               asset_names=list(prices.columns))
r.put("sp_returns", ret)
r.put("sp_ew_momentum", EWMomentum(half_life=40, skip=10).fit_transform(S))
r.put("sp_reversal", Reversal(window=21).fit_transform(S))
r.put("sp_max_return", MaxReturn(window=21).fit_transform(S))
r.put("sp_ew_volatility", EWVolatility(half_life=20).fit_transform(S))
r.save()

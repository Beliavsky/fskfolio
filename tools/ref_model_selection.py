"""Reference values for test/test_model_selection.f90: cross_val_predict with WalkForward,
KFold, CombinatorialPurgedCV and MultipleRandomizedCV, online validation and search,
covariance forecast evaluation (batch and online) and GridSearchCV with skfolio splitters."""
import numpy as np
from ref_common import Ref, sp500_returns
from skfolio.metrics import make_scorer
from sklearn.model_selection import GridSearchCV, KFold
from skfolio import RatioMeasure, RiskMeasure
from skfolio.model_selection import (CombinatorialPurgedCV, MultipleRandomizedCV,
                                     OnlineGridSearch, WalkForward,
                                     covariance_forecast_evaluation, cross_val_predict,
                                     online_covariance_forecast_evaluation, online_predict,
                                     online_score)
from skfolio.moments import EmpiricalCovariance, EWCovariance, EWMu
from skfolio.optimization import (EqualWeighted, HierarchicalRiskParity,
                                  InverseVolatility)
from skfolio.prior import EmpiricalPrior

r = Ref("reference_model_selection.txt")
X = sp500_returns(start="2018-01-01")
r.put("shape", X.shape)
XV = X.values

MEASURES = [("mean", "mean"), ("std", "standard_deviation"), ("sharpe", "sharpe_ratio"),
            ("asharpe", "annualized_sharpe_ratio"), ("cvar", "cvar"),
            ("mdd", "max_drawdown"), ("sortino", "sortino_ratio")]


def put_mpp(prefix, mpp):
    r.put(prefix + "_returns", mpp.returns)
    r.put(prefix + "_n", len(mpp.portfolios))
    for key, attr in MEASURES:
        r.put(prefix + "_" + key, getattr(mpp, attr))


def put_pop(prefix, pop):
    r.put(prefix + "_size", len(pop))
    for key, attr in MEASURES:
        r.put(prefix + "_" + key, [getattr(p, attr) for p in pop])
    r.put(prefix + "_nobs", [len(p.returns) for p in pop])


# ---------------------------------------------------------------- cross_val_predict
wf = WalkForward(train_size=252, test_size=63)
mpp = cross_val_predict(InverseVolatility(), XV, cv=wf)
put_mpp("wf_iv", mpp)
r.put("wf_iv_turnover", [p.turnover for p in mpp.portfolios])
r.put("wf_iv_w0", mpp.portfolios[0].weights)
r.put("wf_iv_w3", mpp.portfolios[3].weights)

mpp = cross_val_predict(HierarchicalRiskParity(), XV, cv=WalkForward(train_size=252,
                                                                      test_size=63,
                                                                      expand_train=True))
put_mpp("wf_hrp", mpp)

mpp = cross_val_predict(HierarchicalRiskParity(), XV, cv=KFold(n_splits=5))
put_mpp("kf_hrp", mpp)

mpp = cross_val_predict(InverseVolatility(), XV, cv=KFold(n_splits=4),
                        column_indices=np.arange(3, 15),
                        portfolio_params=dict(annualization_factor=52, risk_free_rate=1e-4))
put_mpp("kf_iv_cols", mpp)
r.put("kf_iv_cols_child_asharpe", [p.annualized_sharpe_ratio for p in mpp.portfolios])

# sequential path: weight drift and transaction costs need the previous weights
mpp = cross_val_predict(InverseVolatility(), XV, cv=wf,
                        portfolio_params=dict(weight_drift=True))
put_mpp("wf_iv_seq", mpp)
r.put("wf_iv_seq_turnover", [p.turnover for p in mpp.portfolios])
r.put("wf_iv_seq_ending", mpp.portfolios[2].ending_weights)

cv = CombinatorialPurgedCV(n_folds=6, n_test_folds=2, purged_size=5, embargo_size=3)
pop = cross_val_predict(EqualWeighted(), XV, cv=cv)
put_pop("cp_ew", pop)
pop = cross_val_predict(HierarchicalRiskParity(), XV, cv=cv)
put_pop("cp_hrp", pop)
r.put("cp_hrp_returns0", pop[0].returns)

pop = cross_val_predict([("ew", EqualWeighted()), ("iv", InverseVolatility())], XV, cv=wf)
put_pop("col_wf", pop)

mrcv = MultipleRandomizedCV(walk_forward=WalkForward(train_size=252, test_size=63),
                            n_subsamples=4, asset_subset_size=6, window_size=700,
                            random_state=3)
pop = cross_val_predict(InverseVolatility(), XV, cv=mrcv)
put_pop("mr_iv", pop)

# ---------------------------------------------------------------- online validation
hrp_ew = HierarchicalRiskParity(prior_estimator=EmpiricalPrior(
    mu_estimator=EWMu(half_life=30), covariance_estimator=EWCovariance(half_life=30)))
mpp = online_predict(hrp_ew, XV, warmup_size=252, test_size=21)
put_mpp("on_hrp", mpp)
r.put("on_hrp_score", online_score(hrp_ew, XV, warmup_size=252, test_size=21))
r.put("on_hrp_score_cvar", online_score(hrp_ew, XV, warmup_size=252, test_size=21,
                                        scoring=RiskMeasure.CVAR))
mpp = online_predict(hrp_ew, XV, warmup_size=300, test_size=50, purged_size=2,
                     reduce_test=True)
put_mpp("on_hrp_red", mpp)

r.put("on_cov_score", online_score(EWCovariance(half_life=30), XV, warmup_size=252,
                                   test_size=5))
r.put("on_cov_steps", online_score(EWCovariance(half_life=30), XV, warmup_size=252,
                                   test_size=5, per_step=True))

# ---------------------------------------------------------------- covariance evaluation


def put_eval(prefix, ev, levels=(0.95, 0.99)):
    r.put(prefix + "_d2", ev.squared_mahalanobis_distance)
    r.put(prefix + "_mr", ev.mahalanobis_calibration_ratio)
    r.put(prefix + "_dr", ev.diagonal_calibration_ratio)
    r.put(prefix + "_psr", ev.portfolio_standardized_return)
    r.put(prefix + "_ql", ev.portfolio_variance_qlike_loss)
    r.put(prefix + "_nv", ev.n_valid_assets)
    r.put(prefix + "_bias", ev.bias_statistic)
    s = ev.summary()
    r.put(prefix + "_summary", s[["mean", "median", "std", "p5", "p95",
                                  "mad_from_target"]].values.astype(float))
    r.put(prefix + "_bss", ev.bias_statistic_summary().values.astype(float))
    r.put(prefix + "_exc", ev.exceedance_summary(levels).values)


ev = online_covariance_forecast_evaluation(EWCovariance(half_life=60), XV, warmup_size=252,
                                           test_size=5)
put_eval("ocfe", ev)
rng = np.random.default_rng(0)
W = rng.uniform(size=(3, XV.shape[1]))
r.put("weights3", W)
ev = online_covariance_forecast_evaluation(EWCovariance(half_life=30), XV, warmup_size=252,
                                           test_size=10, portfolio_weights=W,
                                           purged_size=1)
put_eval("ocfe3", ev)
ev = covariance_forecast_evaluation(EmpiricalCovariance(), XV, train_size=252, test_size=21)
put_eval("cfe_emp", ev)
ev = covariance_forecast_evaluation(EWCovariance(half_life=40), XV, train_size=252,
                                    test_size=21, expand_train=True,
                                    portfolio_weights=np.ones(XV.shape[1]))
put_eval("cfe_ew", ev)

# ---------------------------------------------------------------- online search
half_lives = [10, 30, 60, 120]
gs = OnlineGridSearch(EWCovariance(), param_grid={"half_life": half_lives},
                      warmup_size=252, test_size=5)
gs.fit(XV)
r.put("ogs_cov_score", gs.cv_results_["mean_score"])
r.put("ogs_cov_rank", gs.cv_results_["rank"])
r.put("ogs_cov_best", gs.best_index_)
r.put("ogs_cov_best_cov", gs.best_estimator_.covariance_)

hl2 = [20, 60, 120]
gs = OnlineGridSearch(hrp_ew, param_grid={
    "prior_estimator__covariance_estimator__half_life": hl2},
    scoring={"sharpe": RatioMeasure.SHARPE_RATIO, "cvar": RiskMeasure.CVAR},
    refit="cvar", warmup_size=252, test_size=21, return_predictions=True)
gs.fit(XV)
r.put("ogs_hrp_sharpe", gs.cv_results_["mean_score_sharpe"])
r.put("ogs_hrp_cvar", gs.cv_results_["mean_score_cvar"])
r.put("ogs_hrp_rank_sharpe", gs.cv_results_["rank_sharpe"])
r.put("ogs_hrp_rank_cvar", gs.cv_results_["rank_cvar"])
r.put("ogs_hrp_best", gs.best_index_)
r.put("ogs_hrp_best_score", gs.best_score_)
r.put("ogs_hrp_best_w", gs.best_estimator_.weights_)
r.put("ogs_hrp_pred1", gs.cv_results_["predictions"][1].returns)

# ---------------------------------------------------------------- GridSearchCV
rms = [RiskMeasure.VARIANCE, RiskMeasure.CVAR, RiskMeasure.CDAR,
       RiskMeasure.MEAN_ABSOLUTE_DEVIATION]
gs = GridSearchCV(HierarchicalRiskParity(), param_grid={"risk_measure": rms}, cv=wf)
gs.fit(XV)
r.put("gs_mean", gs.cv_results_["mean_test_score"])
r.put("gs_std", gs.cv_results_["std_test_score"])
r.put("gs_rank", gs.cv_results_["rank_test_score"])
r.put("gs_split0", gs.cv_results_["split0_test_score"])
r.put("gs_split5", gs.cv_results_["split5_test_score"])
r.put("gs_best", gs.best_index_)
r.put("gs_best_w", gs.best_estimator_.weights_)
gs = GridSearchCV(HierarchicalRiskParity(), param_grid={"risk_measure": rms},
                  cv=KFold(n_splits=4),
                  scoring=make_scorer(RatioMeasure.SORTINO_RATIO))
gs.fit(XV)
r.put("gs_kf_mean", gs.cv_results_["mean_test_score"])
r.put("gs_kf_std", gs.cv_results_["std_test_score"])
r.put("gs_kf_rank", gs.cv_results_["rank_test_score"])
r.put("gs_kf_best", gs.best_index_)
r.save()

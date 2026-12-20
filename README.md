# fskfolio

**Portfolio optimization and risk management in modern Fortran.** fskfolio is a translation of
the Python library [skfolio](https://github.com/skfolio/skfolio) (BSD 3-Clause, Copyright (c)
2023-2026 The skfolio developers), packaged for the
[Fortran Package Manager](https://fpm.fortran-lang.org). It is not affiliated with or endorsed
by the skfolio developers.

fskfolio is self-contained: it needs only a Fortran 2018 compiler (developed with gfortran 16)
and no external libraries. The convex optimization models that skfolio solves through cvxpy and
Clarabel use a native Fortran translation of the Clarabel interior-point conic solver.

## Building

```
fpm build
fpm test
fpm run --example xportfolio
```

Run the tests and examples from the package root so that the bundled datasets in `data/` are
found (or set the environment variable `FSKFOLIO_DATA` to the data folder).

## Status

| Area | skfolio | fskfolio modules |
|---|---|---|
| Datasets, prices to returns | `datasets`, `preprocessing._returns` | `skf_datasets`, `skf_preprocessing`, `skf_io` |
| Measures | `measures` | `skf_measures` |
| Portfolios | `portfolio`, `population` | `skf_portfolio`, `skf_population` |
| Moments | `moments` | `skf_moments_base`, `skf_expected_returns`, `skf_covariance*`, `skf_variance` |
| Statistics utilities | `utils.stats`, `utils.equations`, `utils.bootstrap` | `skf_stats`, `skf_equations`, `skf_bootstrap` |
| Priors | `prior` | `skf_empirical_prior`, `skf_black_litterman`, `skf_entropy_pooling`, `skf_opinion_pooling`, `skf_factor_model`, `skf_time_series_factor_model`, `skf_characteristics_factor_model`, `skf_synthetic_data` |
| Conic solver | Clarabel (via cvxpy) | `skf_clarabel*`, `skf_qdldl`, `skf_amd`, `skf_sparse` |
| Convex optimization | `optimization.convex`, `uncertainty_set` | `skf_mean_risk`, `skf_risk_budgeting`, `skf_maximum_diversification`, `skf_distributionally_robust`, `skf_benchmark_tracker`, `skf_uncertainty_set` |
| Hierarchical, naive, ensemble optimization | `optimization.hierarchical`, `naive`, `ensemble` | `skf_hrp`, `skf_herc`, `skf_schur`, `skf_nco`, `skf_naive`, `skf_stacking` |
| Distance, clustering, seriation | `distance`, `cluster`, `seriation` | `skf_distance`, `skf_cluster`, `skf_seriation` |
| Distributions | `distribution` | `skf_univariate`, `skf_copula`, `skf_vine_copula`, `skf_random` |
| Pre-selection | `pre_selection` | `skf_pre_selection` |
| Model selection | `model_selection` | `skf_walk_forward`, `skf_combinatorial`, `skf_randomized_cv`, `skf_validation`, `skf_online_validation`, `skf_online_search`, `skf_covariance_forecast_evaluation`, `skf_grid_search` |
| Metrics | `metrics` | `skf_metrics` |
| Containers | `containers` | `skf_asset_panel`, `skf_graph` |
| Attribution | `attribution` | `skf_attribution` |
| Cross-sectional transformers and regression | `preprocessing._transformer`, `linear_model` | `skf_cs_transformers`, `skf_cs_linear_model` |
| Descriptors, factor exposures, alpha | `descriptor`, `factor_exposure`, `alpha` | `skf_descriptors`, `skf_factor_exposure`, `skf_alpha`, `skf_alpha_evaluation` |

Not translated: plotting; mixed-integer constraints (cardinality, thresholds), which Clarabel
cannot solve; custom cvxpy objectives and constraints (`add_objective`, `add_constraints`).

## Differences from skfolio

- Data are plain arrays: returns are `x(n_observations, n_assets)`; the `frame` type of
  `skf_io` carries row labels (ISO dates) and column labels (asset names) where needed.
- Estimators are derived types with skfolio's parameters (same defaults) as components and a
  type-bound `fit`; fitted attributes drop skfolio's trailing underscore (`weights_` is
  `weights`). Measures are integer constants (`risk_cvar`, `ratio_sharpe_ratio`, ...).
- Plotting (plotly) is left out; results can be written as CSV files.
- Random numbers come from fskfolio's own generator, so randomized results differ from numpy's.

## Tests

Each test program in `test/` compares fskfolio with skfolio's results, written to
`test/reference_*.txt` by the scripts in `tools/` (run them with a Python that has skfolio
installed, from the package root).

## License

MIT for the Fortran code (see `LICENSE`); the parts derived from skfolio keep skfolio's BSD
3-Clause notice (`LICENSES/skfolio-BSD-3-Clause.txt`). See `THIRD_PARTY_NOTICES.md`.

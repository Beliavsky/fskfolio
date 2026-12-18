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
| Pre-selection | `pre_selection` | `skf_pre_selection` |
| Cross-sectional transformers | `preprocessing._transformer` | `skf_cs_transformers` |
| Cross-sectional regression | `linear_model` | `skf_cs_linear_model` |
| Metrics | `metrics` | `skf_metrics` |
| Priors, optimization (base types) | `prior._base`, `optimization._base` | `skf_prior_base`, `skf_optimization_base` |

Further areas (moments, distributions, conic solver, convex/hierarchical/naive optimization,
priors, model selection, factor models, descriptors, alpha, attribution) are being added.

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

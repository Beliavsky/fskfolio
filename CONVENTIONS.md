# fskfolio coding conventions

fskfolio translates skfolio (Python, `c:\python3\code\public_domain\github\skfolio\src\skfolio`)
into modern Fortran (2018) as an fpm package. Build with gfortran 16.2 (on the PATH) and
`c:\downloads\fpm.exe` (fpm 0.14). Python with skfolio, cvxpy and clarabel installed:
`.venv/Scripts/python` in the package root (create it in a worktree with
`python -m venv --system-site-packages .venv` and
`.venv/Scripts/python -m pip install -e c:/python3/code/public_domain/github/skfolio`,
or use `c:/fortran/fskfolio/.venv/Scripts/python` directly).

## Layout

- `src/skf_<area>.f90`: one module per skfolio area or class family; module name = file name.
  Large areas may be split (`skf_covariance_ew.f90`, ...).
- `test/test_<area>.f90`: one test program per area, using `skf_test_utils`
  (`load_reference`, `check`, `check_true`, `finish_tests`).
- `tools/ref_<area>.py`: writes `test/reference_<area>.txt` with skfolio's values
  (uses `tools/ref_common.py`; run from the package root).
- `example/x<name>.f90`: example programs (mirroring skfolio's examples gallery when useful).
- Do not edit files owned by other areas; the umbrella module `src/fskfolio.f90`,
  README.md and fpm.toml are maintained by the integrator.

## Style

- `implicit none`, `private` by default with explicit `public` lists, `real(kind=dp)` from
  `skf_kinds`, 3-space indentation, lines under 100 characters, free form, lower case.
- Doxygen-style `!>` comments on modules and public procedures. Module header names the
  skfolio file(s) translated, e.g. `!> Translation of skfolio/moments/covariance/_ledoit_wolf.py`.
- Data: returns are `x(n_observations, n_assets)` (rows are observations, as in skfolio).
  `skf_io` has `frame` (index, columns, values) when labels are needed.
- Errors: `call raise_error(skf_value_error, 'message', stat)` from `skf_kinds` (stops when
  `stat` is absent). Warnings: `skf_warn`. NaN: `nan()`, `is_nan`.
- Estimators: a derived type holding the parameters (with skfolio's defaults as default
  initialization) and the fitted attributes (skfolio's trailing-underscore attributes, e.g.
  `covariance_`, become components without the underscore, e.g. `covariance`), with a
  type-bound `fit` subroutine. Estimator families share an abstract base type with a deferred
  `fit`, so estimators can be composed through `class(...), allocatable` components
  (as `EmpiricalPrior(covariance_estimator=LedoitWolf())` does in skfolio).
- Enums (RiskMeasure, ObjectiveFunction, ...): integer parameters in `skf_enums` or the
  module of the area.
- Self-contained: no LAPACK/BLAS or other external libraries. Dense linear algebra is in
  `skf_linalg` (Cholesky, LU, Jacobi `eigh`, `pinv`, `lstsq`); add what you need there only if
  you are its owner, otherwise in your own module (e.g. `skf_linalg_extra`) to avoid conflicts.
- Code may be reused from the author's MIT projects: fPortfolioOpt, fprecise,
  fQuantInvestStrats, ffactorlasso (`c:\fortran\<name>`), scifort
  (`c:\fortran\public_domain\github\scifort`), fscikit-learn
  (`c:\fortran\public_domain\github\fscikit-learn`). Copy and adapt the needed routines into
  fskfolio modules (rename to the `skf_` prefix) and note the origin in the module header;
  do not add them as fpm dependencies.
- Random numbers: skfolio uses numpy's generators, which cannot be reproduced exactly; tests of
  randomized methods check properties (sums, bounds, moments) rather than exact values, unless the
  random input is passed in explicitly.

## Tests

- Compare with skfolio at about `rtol=1e-8` for closed-form results and `atol~1e-5` for results
  of optimizations (solver tolerances differ).
- Use the bundled datasets (`skf_datasets`, run from the package root) or small fixed matrices
  written by the reference script.
- `fpm test <name>` must pass before committing.

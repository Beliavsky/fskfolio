# Third-party notices

## skfolio (BSD 3-Clause)

fskfolio translates skfolio, Copyright (c) 2023-2026 The skfolio developers.
License text: `LICENSES/skfolio-BSD-3-Clause.txt`. fskfolio is not affiliated with or
endorsed by the skfolio developers. The files in `data/` are skfolio's bundled datasets,
provided for testing and example purposes only.

## Clarabel (Apache License 2.0)

`src/skf_clarabel*.f90` translate the interior-point algorithm of Clarabel.rs,
Copyright (c) Paul Goulart, Yuwen Chen and contributors, Apache License 2.0
(`LICENSES/Clarabel-Apache-2.0.txt`). The sparse LDL^T factorization follows
QDLDL (Apache License 2.0). `src/skf_sparse.f90`, `src/skf_qdldl.f90` and
`src/skf_clarabel_dense.f90` also translate parts of Clarabel.rs (src/algebra, src/qdldl).

## AMD (BSD 3-Clause)

`src/skf_amd.f90` translates the Rust crate amd 0.2.2, Copyright (c) 2011-2022 Richard W.
Lincoln, a port of SuiteSparse AMD, Copyright (c) 1996-2015 Timothy A. Davis, Patrick R.
Amestoy and Iain S. Duff. License text: `LICENSES/AMD-BSD-3-Clause.txt`.

## Code reused from the author's MIT-licensed Fortran projects

- fPortfolioOpt (github.com/Beliavsky/fPortfolioOpt): kinds, dense linear algebra.
- fQuantInvestStrats (github.com/Beliavsky/fQuantInvestStrats): DEFLATE/gzip decoder.
- fprecise, scifort, fscikit-learn: routines noted in the module headers.

## QUADPACK and SciPy algorithms

`src/skf_quadpack.f90` follows Jacob Williams' modern Fortran QUADPACK (BSD 3-Clause,
`LICENSES/`). Special functions and optimizers in `src/skf_special*.f90` and
`src/skf_optimize.f90` follow SciPy (BSD 3-Clause; Cephes `ndtri`), partly through the
author's MIT-licensed scifort translation; license texts are in `LICENSES/`.

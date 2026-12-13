# Development checks retained from PR #9

Run these checks against an installed build of the PR, selected through
`R_LIBS`. From the root of the research checkout, run

```sh
Rscript --vanilla -e 'library(testthat); test_file("validation/pr9/test-development.R", env = new.env(parent = asNamespace("gofmetric")))'
```

The tests come from `2c6ca724d8260c2ec64240dc09c7cdd5892f62c1`. The two
HvMF/vMF checks retain the Hessian reference and the concentration and
dimension stress cases. The other checks retain the full cardioid score
sweep and the isotropic Gaussian scale comparison.

The existing research suite already holds the Gaussian heat and rotation
identities, the HvMF geometric and radial comparisons, the weighted
cardioid, Small Circle and uniform–beta fits, the circular vMF sweep, the
Gauss–Jacobi moment sweep, and the spherical-time quadrature and cap
references.

# ffactorlasso

Fortran translation of [factorlasso](https://github.com/ArturSepp/factorlasso) (by Artur Sepp):
sparse factor models estimated by sign- and bound-constrained LASSO, group LASSO, cooperative
LASSO and ridge, with observation weighting and missing responses, together with the package's
priors, response clustering, factor covariance, inference, model selection and diagnostics.
Claude Opus 5.5 wrote the code.

**Status:** the translation covers every module of the Python package. It is checked against
the Python with 647 checks in 15 test programs, all passing at `-O2` and under `-fcheck=all`.
It has no dependencies: the cvxpy problems are solved by an exact proximal solver, and the few
scipy functions needed are implemented in `fl_special` and validated against scipy.

## Modules

| Fortran module | Python | contents |
|---|---|---|
| `fl_kinds`, `fl_linalg` | | kinds, NaN helpers, errors / warnings; Jacobi eigen and SVD, Cholesky, QR, least squares |
| `fl_special` | scipy | normal, half-normal, log-normal, chi, chi-square and beta distributions; `brentq`, bounded `minimize_scalar`, adaptive Gauss-Kronrod and Fourier quadrature, `leggauss`, `logsumexp` |
| `fl_prox_solver`, `fl_solver_common`, `fl_solvers` | `linear_model/_solvers` | the cvxpy replacement and the LASSO, group LASSO (and path), cooperative, ridge and UniLasso solvers |
| `fl_ewm` | `utils/_ewm`, `utils/_panel` | EWMA recursions, demeaning and validity masks |
| `fl_wls` | `inference/_wls`, `_sandwich` | WLS with Bartlett HAC errors |
| `fl_priors` | `priors/_signs`, `_ols`, `_budget_modes`, `_bounds` | automatic signs, adaptive weights, OLS priors and named sets, budgets, expert bounds |
| `fl_estimator` | `linear_model/_estimator` and its helpers | `LassoModel`: all eight modes, the restriction precedence, cluster discovery, fit / path / predict / score |
| `fl_bootstrap` | `linear_model/_nowcast`, `_bootstrap` | nowcasts and the dependent wild bootstrap of loadings |
| `fl_linear_extras`, `fl_test_inversion` | `linear_model/_inspection`, `_pooled_shrinkage`, `_test_inversion` | the summary, pooled loading shrinkage, conditional test-inversion intervals and their calibration |
| `fl_inference` | `inference/_validation` ... `_ar1` | HAC geometries, Gaussian pivot critical values, linear / quadratic / scalar intervals, joint WLS regions, delta-method HAC, AR(1)-robust intervals |
| `fl_sign_gates` | `inference/_pooled_signs`, `_ragged_signs`, `_conditional_signs`, `utils/_pooled_inputs` | conditional (multi-factor) sign gates and their Gaussian risk |
| `fl_pooling` | `inference/_pooling`, `_resampling` | hierarchical Gaussian pooling of means; wild bootstrap of weighted means |
| `fl_cluster` | `cluster/_dependence`, `_hierarchical`, `_response` | Pearson / Spearman / Gerber dependence, PC1 removal, scipy-compatible linkage and flat clusters |
| `fl_cluster_rolling` | `cluster/_smoothing`, `_stability`, `_standardization` | rolling smoothed partitions, co-association, stability statistics, stability-pooled scores |
| `fl_covariance` | `covariance/*` | common-period residual correlation, factor covariance snapshots, alpha uncertainty |
| `fl_diagnostics`, `fl_lineage` | `diagnostics/*` | residual diagonality and sparsity; risk-cluster lineage |
| `fl_model_selection` | `model_selection/*` | expanding-window CV by R² and by residual diagonality |
| `fl_prior_tools` | `priors/_risk`, `_inference`, `_expert_map` | two-factor risk bounds, prior inference wrappers, the expert factor map |

```fortran
use fl_estimator
type(lasso_model_t) :: model
model = lasso_model_t(model_type=HIERARCHICAL_CLUSTER_GROUP_LASSO, reg_lambda=2.0e-6_dp, &
   auto_sign_constraints=.true., has_span=.true., span=120.0_dp)
call fit(model, x, y)                    ! x (T x M factors), y (T x N responses), NaN = missing
y_hat = predict(model, x)                ! model%coef, model%clusters, model%derived_signs, ...
```

`example/example_factor_model.f90` runs a model end to end: cluster discovery, automatic signs,
the summary, residual diagonality and the factor covariance
(`fpm run --example example_factor_model`).

## Conventions

- **Panels and labels:** panels are arrays with NaN for missing values. Labels (groups, clusters)
  are integer arrays aligned with the response columns, with 0 for none. Factor sets are index
  arrays, and Python's 0-based coefficient positions are 1-based.
- **Optional values:** Python's `None` is an absent optional argument or a `has_*` flag.
- **Dates:** dates are row positions or day numbers. Pandas calendars are not reproduced, so
  schedules (`recluster_freq` anchors, common residual periods) are passed as flags or period
  indices built by the caller.
- **Errors:** errors stop the program (`error stop`). Python warnings print only when
  `verbose_warnings` is set.

## The solvers, and the replacement of cvxpy

Every estimation problem of the package has the same form. In terms of the shifted loadings
u = β − β₀, it is

```
minimize   Σ_n s_n ‖W_n ⊙ (X u_n − ỹ_n)‖²  +  Σ l1_nj |u_nj|  +  Σ_b w_b ‖u_b‖₂ (or cooperative)
subject to lo_nj ≤ u_nj ≤ hi_nj
```

`fl_prox_solver` splits the problem into independent components (a response row, or the rows of
a cluster when cluster × factor blocks couple them). It then runs FISTA with adaptive restart on
each component, with exact proximal steps:

- **L1 + box:** soft-threshold, then clip.
- **Group L2:** a zero test, or else a monotone scalar root found by bisection.
- **Cooperative:** the positive and negative parts are shrunk separately.

Unlike CLARABEL's interior-point solution, the result has exact zeros, and its objective is never
above CLARABEL's.

## Build and test

```
fpm build --flag "-O2"
fpm test --flag "-O2"
```

Run the tests from the repository root, since they read `data/`. After changing a derived type
or a procedure interface, rebuild from scratch (`rm -rf build`), because fpm's incremental build
can keep stale objects.

## Validation

`python/ref_*.py` run factorlasso (and scipy) on synthetic problems and write the reference
values in `data/`. Each `test/test_*.f90` compares the translation with them.

| test | checks | what is compared |
|---|---:|---|
| `test_solvers` | 56 | all solver geometries and constraints, λ paths, infeasible cases |
| `test_estimator` | 289 | 23 `LassoModel` fits and 2 λ paths: every mode, restrictions, automatic (single- and multi-factor) signs, OLS priors, expert bounds and budgets, discovered clusters |
| `test_priors` | 32 | signs, adaptive weights, OLS priors, named sets, budgets, WLS-HAC, expert bounds |
| `test_bootstrap` | 19 | nowcasts and the bootstrap of loadings |
| `test_special` | 12 | the scipy replacements |
| `test_inference` | 35 | every inference module |
| `test_sign_gates` | 21 | pooled and ragged conditional gates, Gaussian geometry and risk |
| `test_pooling` | 21 | hierarchical pooling and wild bootstrap, draws replayed exactly |
| `test_cluster` | 17 | dependence matrices, PC1 removal, 21 linkages and 273 flat cuts |
| `test_rolling` | 36 | five smoothing / scheduling configurations, co-association, stability, pooled scores |
| `test_covariance` | 28 | residual correlation, all residual types, alpha uncertainty and calibrations |
| `test_model_selection` | 19 | residual diagnostics, CV and diagonality CV |
| `test_lineage` | 33 | assignment, mcf / greedy / blended lineage, classification and labels |
| `test_prior_tools` | 11 | risk bounds, prior inference, the expert map |
| `test_linear_extras` | 18 | summary, pooled shrinkage, test inversion and its calibration |

Tolerances follow the accuracy of the reference:

- **Closed forms** agree to about 1e-12.
- **Values from scipy's quadratures and root finders** agree at the tolerance scipy is asked
  for.
- **Solver outputs** agree in objective value, and the Fortran objective is never above
  CLARABEL's. Loadings are compared at 1e-5 to 1e-6, because on nearly flat objectives (daily
  returns, objectives of order 1e-5) CLARABEL stops a few 1e-6 short. Tightening its settings
  moves it towards the Fortran solution.

**Where the Python cannot be reproduced bit for bit:**

- **Random draws:** `numpy.random.default_rng` is not reimplemented. Routines that draw take
  numpy's uniform and normal streams as optional arguments, and the tests replay them; otherwise
  the intrinsic generator is used.
- **Eigenvector signs:** where draws depend on the signs of numpy's `eigh` eigenvectors, a
  LAPACK convention, the covariance root can also be supplied.
- **Exact ties:** ties in linkage or assignment problems may be broken differently.
- **Fold failures:** cross-validation folds whose fit fails stop the run instead of being
  skipped.
- **Not translated:** plotting (`plot_signs`, `to_figures`) and Excel save/load.

## License

MIT, as the original (`LICENSE`).

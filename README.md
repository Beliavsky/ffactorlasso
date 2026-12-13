# ffactorlasso

Fortran translation, in progress, of [factorlasso](https://github.com/ArturSepp/factorlasso) (by
Artur Sepp): sparse factor models estimated by sign- and bound-constrained LASSO, group LASSO,
cooperative LASSO and ridge, with observation weighting and missing responses.

**Status:** the solver layer is complete and tested. The estimator (`LassoModel`), factor
covariance, inference, model selection and clustering are still to come (see the roadmap below).

## The solvers, and the replacement of cvxpy

The Python package formulates each estimation problem in CVXPY and solves it with CLARABEL, an
interior-point method. Every one of these problems has the same form. In terms of the shifted
loadings u = β − β₀ (N responses × M factors), it is

```
minimize   Σ_n s_n ‖W_n ⊙ (X u_n − ỹ_n)‖²                    weighted least-squares fit
         + Σ_{n,j} l1_nj |u_nj|                                 weighted L1
         + Σ_b w_b ‖u_b‖₂   (or w_b (‖u_b⁺‖ + ‖u_b⁻‖), cooperative)   group penalty
subject to lo_nj ≤ u_nj ≤ hi_nj                                 signs, nonneg, bounds
```

`fl_prox_solver` solves this exactly, without a modeling layer. The steps are:

1. Precompute the weighted Gram matrices.
2. Split the problem into independent components: a response row, or the rows of a cluster when
   cluster × factor blocks couple them.
3. Run FISTA with adaptive restart on each component.

The proximal steps are exact:

- **L1 + box:** soft-threshold, then clip.
- **L1 + group L2 + box:** zero when the projected soft-thresholded vector lies in the dual ball;
  otherwise u = clip(S(v)/(1 + τw/r)) with r = ‖u‖, a monotone scalar root found by bisection.
- **Cooperative:** soft-threshold, then shrink the positive and negative parts separately.

Unlike an interior-point solve, the result has exact zeros.

The solvers, in `fl_solvers`, keep the Python options and conventions:

| Fortran | Python | problem |
|---|---|---|
| `solve_lasso_problem` | `lasso.solve_lasso_cvx_problem` | weighted L1 around a prior; signs, `nonneg`, loading bounds |
| `solve_group_lasso_problem` | `group_lasso.solve_group_lasso_cvx_problem` | sparse group LASSO, `row` or `cluster_factor` blocks, `normalized` or `yuan_lin` group weights, row / column weights |
| `solve_group_lasso_path` | `group_lasso.solve_group_lasso_path` | the same over a λ grid, warm-started |
| `solve_cooperative_group_lasso` | `cooperative.solve_cooperative_group_lasso_cvx_problem` | cooperative LASSO (soft sign coherence) |
| `solve_ridge_problem` | `ridge.solve_ridge_cvx_problem` | closed form; minimum-norm least squares at λ = 0 |
| `solve_unilasso_problem` | `unilasso.solve_unilasso_cvx_problem` | two-stage univariate-guided LASSO |

All of them support EWM observation weights (`span`), NaN-masked responses, and the `sample` and
`weight_sum` loss normalizations. They return `lasso_result_t`, which holds the loadings, the
in-sample diagnostics (α, SS_total, SS_res, R²) and the optimal objective value. Infeasible
constraints give a NaN result, as in the Python.

## Build and test

```
fpm build --flag "-O2"
fpm test --flag "-O2"
```

Run the tests from the repository root, since they read `data/`.

## Validation

`python/ref_solvers.py` runs factorlasso's own solvers on a synthetic problem. The problem has
correlated factors, a late-starting response, scattered missing values, and a response with only
20 observations. The script tightens CLARABEL's tolerances to 1e-12, so the references are as
accurate as an interior-point solve allows. `test_solvers` covers 16 cases with 56 checks. Every
group geometry and constraint combination is included, along with the λ path, the cooperative,
ridge and UniLasso variants, and the infeasible case. All checks pass at `-O2` and under
`-fcheck=all`.

- **Optimal objective values** agree to within 2e-13, and the Fortran objective is never above
  CLARABEL's. This is the decisive check, because it does not depend on the accuracy of the
  reference solver.
- **Loadings and diagnostics** agree to within 1e-6. On flat directions of the objective, an
  interior-point method stops short. For example, in the 20-observation response the loadings
  differ by 5e-7, and the Fortran objective is the lower of the two.

## Roadmap

1. ~~Solver layer: the cvxpy replacement and the five solvers~~ (done)
2. Estimator core (`LassoModel`): data preparation and centring, sign and bound priors, adaptive
   penalty weights, nowcasting, the bootstrap
3. Factor covariance and alpha uncertainty; the inference modules; cross-validation and
   diagonality model selection
4. Clustering (hierarchical, stability, smoothing) and diagnostics (residuals, lineage)
5. Examples

The later phases use [scifort](https://github.com/Beliavsky/scifort) for the scipy pieces:
distributions, `brentq`, `minimize_scalar`, quadrature, hierarchical linkage,
`linear_sum_assignment` and bipartite matching.

## License

MIT, as the original (`LICENSE`).

"""Reference solutions of the factorlasso solvers for the Fortran tests.

Runs the Python solvers (CVXPY with CLARABEL, tolerances tightened to 1e-12 so that the
references are as accurate as an interior-point solve allows) on one synthetic problem with
missing responses, and writes the inputs and the outputs to data/solvers/: each file holds
'nrows ncols' and then the rows (NaN spelled 'nan').

Run from the repository root:  python python/ref_solvers.py
"""
import os
import sys
import warnings

import numpy as np

sys.path.insert(0, r'c:\python3\code\public_domain\github\factorlasso\src')
warnings.filterwarnings('ignore')

import cvxpy as cvx  # noqa: E402
import factorlasso.linear_model._solvers.common as common  # noqa: E402
from factorlasso.linear_model._solvers import lasso, group_lasso, cooperative, ridge, unilasso  # noqa

CLARABEL_TIGHT = dict(tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12, tol_ktratio=1e-10,
                      max_iter=500)


VALUES = []


def solve_tight(problem, solver, solver_fallbacks=None, verbose=False, warm_start=False):
    problem.solve(solver='CLARABEL', verbose=False, **CLARABEL_TIGHT)
    VALUES.append(problem.value)


# every solver module imported the helper by name
for mod in (common, lasso, group_lasso, cooperative, ridge, unilasso):
    if hasattr(mod, '_solve_with_fallback'):
        mod._solve_with_fallback = solve_tight

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'data', 'solvers')
os.makedirs(out, exist_ok=True)


def w(name, a):
    a = np.atleast_2d(np.asarray(a, dtype=float))
    with open(os.path.join(out, f'{name}.txt'), 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        for row in a:
            f.write(' '.join('nan' if np.isnan(v) else repr(float(v)) for v in row) + '\n')


def result(name, r):
    # the objective of the single convex programme solved by this call (NaN when there was none,
    # as for ridge at lambda 0 or infinity, or several, as for unilasso)
    w(f'{name}_beta', r.estimated_beta)
    w(f'{name}_diag', np.column_stack([r.alpha, r.ss_total, r.ss_res, r.r2]))
    w(f'{name}_objective', VALUES[-1] if len(VALUES) == 1 else np.nan)
    VALUES.clear()


rng = np.random.default_rng(2026)
t, m, n = 120, 5, 8
x = rng.standard_normal((t, m))
x[:, 1] += 0.6 * x[:, 0]                      # correlated factors
x -= x.mean(axis=0)
beta_true = rng.standard_normal((n, m)) * (rng.uniform(size=(n, m)) < 0.6)
y = x @ beta_true.T + 0.5 * rng.standard_normal((t, n))
y[:15, 2] = np.nan                            # late start
y[rng.choice(t, 10, replace=False), 5] = np.nan
y[:, 7] = np.nan                              # an empty response
y[100:, 7] = rng.standard_normal(20)          # ... with only 20 observations
signs = np.full((n, m), np.nan)
signs[0, :] = [1, -1, 0, np.nan, 1]
signs[3, 1] = 1
signs[4, 4] = -1
prior = np.zeros((n, m))
prior[1, :] = [0.5, 0.0, np.nan, -0.3, 0.2]
pw = rng.uniform(0.5, 2.0, (n, m))
lower = np.full((n, m), np.nan)
upper = np.full((n, m), np.nan)
lower[2, :] = -0.2
upper[2, 0] = 0.1
upper[6, :] = 0.4
groups = np.zeros((n, 3))
groups[[0, 1, 2], 0] = 1
groups[[3, 4], 1] = 1
groups[[5, 6, 7], 2] = 1
row_weights = rng.uniform(0.5, 1.5, n)
col_weights = rng.uniform(0.5, 1.5, (3, m))
for name, a in [('x', x), ('y', y), ('signs', signs), ('prior', prior), ('pw', pw),
                ('lower', lower), ('upper', upper), ('groups', groups),
                ('row_weights', row_weights), ('col_weights', col_weights)]:
    w(name, a)

# lasso
result('lasso_plain', lasso.solve_lasso_cvx_problem(x, y, reg_lambda=0.05))
result('lasso_full', lasso.solve_lasso_cvx_problem(
    x, y, reg_lambda=0.02, span=24, factors_beta_loading_signs=signs, factors_beta_prior=prior,
    penalty_weights=pw, loss_normalization='weight_sum'))
result('lasso_bounds', lasso.solve_lasso_cvx_problem(
    x, y, reg_lambda=0.01, nonneg=True, beta_lower_bounds=lower, beta_upper_bounds=upper))
result('lasso_tiny', lasso.solve_lasso_cvx_problem(x, y, reg_lambda=1e-8, span=60))
# group lasso
result('group_row', group_lasso.solve_group_lasso_cvx_problem(x, y, groups, reg_lambda=0.1))
result('group_sparse', group_lasso.solve_group_lasso_cvx_problem(
    x, y, groups, reg_lambda=0.08, group_penalty='yuan_lin', l1_weight=0.3, row_weights=row_weights,
    factors_beta_loading_signs=signs, factors_beta_prior=prior, penalty_weights=pw, span=36))
result('group_cluster', group_lasso.solve_group_lasso_cvx_problem(
    x, y, groups, reg_lambda=0.15, block_mode='cluster_factor', col_weights=col_weights,
    beta_lower_bounds=lower, beta_upper_bounds=upper, loss_normalization='weight_sum'))
lams = [0.3, 0.1, 0.03, 0.01]
path = group_lasso.solve_group_lasso_path(x, y, groups, lams, block_mode='cluster_factor',
                                          l1_weight=0.2, nonneg=True)
w('path_objective', VALUES)
VALUES.clear()
w('path_lambdas', lams)
w('path_beta', np.vstack([r.estimated_beta for r in path]))
# cooperative
result('coop', cooperative.solve_cooperative_group_lasso_cvx_problem(x, y, groups, reg_lambda=0.12))
result('coop_l1', cooperative.solve_cooperative_group_lasso_cvx_problem(
    x, y, groups, reg_lambda=0.1, l1_weight=0.4, factors_beta_prior=prior, col_weights=col_weights,
    span=48, group_penalty='yuan_lin'))
# ridge
result('ridge', ridge.solve_ridge_cvx_problem(x, y, reg_lambda=0.1))
result('ridge_ws', ridge.solve_ridge_cvx_problem(x, y, reg_lambda=0.05, span=30,
                                                 loss_normalization='weight_sum'))
result('ridge_zero', ridge.solve_ridge_cvx_problem(x, y, reg_lambda=0.0, span=30))
result('ridge_inf', ridge.solve_ridge_cvx_problem(x, y, reg_lambda=np.inf))
# unilasso
result('uni', unilasso.solve_unilasso_cvx_problem(x, y, reg_lambda=0.01))
result('uni_in', unilasso.solve_unilasso_cvx_problem(x, y, reg_lambda=0.02, loo=False,
                                                     non_negative=False, span=40))
print('wrote', os.path.abspath(out))

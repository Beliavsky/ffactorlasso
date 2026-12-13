"""Reference fits of factorlasso.LassoModel for the Fortran estimator tests.

CVXPY / CLARABEL is run at very tight tolerances: the panels are daily returns, so objectives are
of order 1e-5 and an absolute duality-gap tolerance of 1e-12 would leave coefficient errors of
order 1e-5. Writes data/estimator/:
the panel (x, y with NaNs, a missing factor row, a short-history response), group labels and
cluster labels, restriction inputs, and per case the fitted coef_, intercept_, alpha_const_,
diagnostics, loss masses, predictions and score.

Run from the repository root:  python python/ref_estimator.py
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd

sys.path.insert(0, r'c:\python3\code\public_domain\github\factorlasso\src')
warnings.filterwarnings('ignore')

import factorlasso.linear_model._solvers.common as common  # noqa: E402
from factorlasso.linear_model._solvers import lasso, group_lasso, cooperative, ridge, unilasso  # noqa
from factorlasso import LassoModel, LassoModelType  # noqa: E402

# CLARABEL settings tried for every solve; the solution with the lowest objective is kept (on the
# nearly flat objectives of these daily-return panels no single setting is the most accurate)
SETTINGS = [
    dict(tol_gap_abs=1e-18, tol_gap_rel=1e-14, tol_feas=1e-14, tol_ktratio=1e-12, max_iter=2000),
    dict(tol_gap_abs=1e-22, tol_gap_rel=1e-16, tol_feas=1e-16, tol_ktratio=1e-14, max_iter=10000,
         static_regularization_constant=1e-12),
]
VALUES = []


def solve_tight(problem, solver, solver_fallbacks=None, verbose=False, warm_start=False):
    best = None
    for opts in SETTINGS:
        problem.solve(solver='CLARABEL', verbose=False, **opts)
        if problem.value is not None and np.isfinite(problem.value) and (
                best is None or problem.value < best[0]):
            best = (problem.value, [v.value.copy() for v in problem.variables()])
    for v, value in zip(problem.variables(), best[1]):
        v.value = value
    VALUES.append(best[0])


for mod in (common, lasso, group_lasso, cooperative, ridge, unilasso):
    if hasattr(mod, '_solve_with_fallback'):
        mod._solve_with_fallback = solve_tight

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'data', 'estimator')
os.makedirs(out, exist_ok=True)


def w(name, a):
    a = np.atleast_2d(np.asarray(a, dtype=float))
    with open(os.path.join(out, f'{name}.txt'), 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        for row in a:
            f.write(' '.join('nan' if np.isnan(v) else repr(float(v)) for v in row) + '\n')


rng = np.random.default_rng(77)
t, m, n = 150, 4, 7
dates = pd.bdate_range('2020-01-01', periods=t)
factors = [f'f{j}' for j in range(m)]
assets = [f'a{i}' for i in range(n)]
xv = rng.standard_normal((t, m)) * 0.01 + 0.0004
xv[:, 2] += 0.5 * xv[:, 0]
true = rng.standard_normal((n, m)) * (rng.uniform(size=(n, m)) < 0.65)
yv = 0.0002 + xv @ true.T + 0.004 * rng.standard_normal((t, n))
xv[40, :] = np.nan                      # a holiday: the whole factor row is missing
yv[:30, 1] = np.nan                     # late start
yv[rng.choice(t, 12, replace=False), 4] = np.nan
yv[:, 6] = np.nan
yv[-8:, 6] = rng.standard_normal(8) * 0.01   # fewer than warmup_period = 12 observations
x = pd.DataFrame(xv, index=dates, columns=factors)
y = pd.DataFrame(yv, index=dates, columns=assets)
group_data = pd.Series([2, 2, 5, 5, 5, 1, 1], index=assets)      # first-appearance order 2, 5, 1
clusters = pd.Series([3, 1, 3, 1, 2, 2, 1], index=assets)
signs = pd.DataFrame(np.nan, index=assets, columns=factors)
signs.loc['a0', 'f0'] = 1.0
signs.loc['a2', 'f1'] = -1.0
signs.loc['a3', 'f3'] = 0.0
prior = pd.DataFrame(np.nan, index=assets, columns=factors)
prior.loc['a1', ['f0', 'f2']] = [0.4, -0.2]
excluded = {'a4': ['f1'], 'a5': ['f2', 'f3']}
exc_mask = np.zeros((n, m))
for k, v in excluded.items():
    for f in v:
        exc_mask[assets.index(k), factors.index(f)] = 1.0
for name, a in [('x', xv), ('y', yv), ('group_data', group_data.to_numpy()),
                ('clusters', clusters.to_numpy()), ('signs', signs.to_numpy()),
                ('prior', prior.to_numpy()), ('excluded', exc_mask)]:
    w(name, a)


def dump(name, model):
    w(f'{name}_coef', model.coef_.to_numpy())
    w(f'{name}_intercept', model.intercept_.to_numpy())
    w(f'{name}_alpha_const', model.alpha_const_.to_numpy())
    r = model.estimation_result_
    w(f'{name}_diag', np.column_stack([r.alpha, r.ss_total, r.ss_res, r.r2]))
    w(f'{name}_loss', np.column_stack([model.loss_weight_mass_.to_numpy(),
                                       model.loss_denominator_.to_numpy()]))
    w(f'{name}_predict', model.predict(x).to_numpy())
    w(f'{name}_score', model.score(x, y))
    # objective of the single convex programme of the fit (NaN if none or several)
    w(f'{name}_objective', VALUES[-1] if len(VALUES) == 1 else np.nan)


cases = {
    'lasso': dict(model_type=LassoModelType.LASSO, reg_lambda=1e-6),
    'lasso_restr': dict(model_type=LassoModelType.LASSO, reg_lambda=2e-6, span=24,
                        factors_beta_loading_signs=signs, factors_beta_prior=prior,
                        excluded_factors=excluded),
    'lasso_nodemean': dict(model_type=LassoModelType.LASSO, reg_lambda=1e-6, demean=False,
                           loss_normalization='weight_sum', warmup_period=None, nonneg=True),
    'group': dict(model_type=LassoModelType.GROUP_LASSO, reg_lambda=3e-6, group_data=group_data,
                  l1_weight=0.25, group_penalty='yuan_lin', span=36),
    'coop': dict(model_type=LassoModelType.COOPERATIVE_GROUP_LASSO, reg_lambda=3e-6,
                 group_data=group_data, factors_beta_prior=prior),
    'ridge': dict(model_type=LassoModelType.RIDGE, reg_lambda=1e-5, span=30),
    'uni': dict(model_type=LassoModelType.UNILASSO, reg_lambda=1e-6),
}
for name, kw in cases.items():
    VALUES.clear()
    model = LassoModel(**kw).fit(x, y)
    dump(name, model)
# discovered-cluster modes with an external partition
VALUES.clear()
dump('hcgl', LassoModel(model_type=LassoModelType.HIERARCHICAL_CLUSTER_GROUP_LASSO,
                        reg_lambda=4e-6).fit(x, y, external_clusters=clusters))
VALUES.clear()
dump('fcgl', LassoModel(model_type=LassoModelType.FACTOR_CLUSTER_GROUP_LASSO, reg_lambda=4e-6,
                        factors_beta_loading_signs=signs, span=48).fit(
    x, y, external_clusters=clusters))
# single response under a group penalty reduces to LASSO
one = LassoModel(model_type=LassoModelType.GROUP_LASSO, reg_lambda=1e-6,
                 group_data=group_data[['a0']]).fit(x[factors], y[['a0']])
w('single_coef', one.coef_.to_numpy())
# lambda paths
lams = [1e-5, 3e-6, 1e-6]
w('path_lambdas', lams)
path = LassoModel(model_type=LassoModelType.GROUP_LASSO, group_data=group_data).fit_reg_lambda_path(
    x, y, lams)
w('path_group_coef', np.vstack([p.coef_.to_numpy() for p in path]))
path = LassoModel(model_type=LassoModelType.LASSO, span=40).fit_reg_lambda_path(x, y, lams)
w('path_lasso_coef', np.vstack([p.coef_.to_numpy() for p in path]))
print('wrote', os.path.abspath(out))

# ---------------------------------------------------------------- prior machinery


def dump_priors(name, model):
    """coef_, objective and the preparation diagnostics of a fit with automatic signs, OLS priors
    or expert bounds"""
    dump(name, model)
    for attr in ('detected_signs_', 'sign_slopes_', 'sign_t_stats_', 'sign_effective_n_',
                 'sign_valid_counts_', 'sign_penalty_weights_', 'derived_signs_', 'ols_betas_', 'ols_r2_',
                 'ols_beta_prior_', 'effective_beta_prior_', 'prior_lower_bounds_', 'prior_upper_bounds_',
                 'resolved_budgets_'):
        value = getattr(model, attr, None)
        if value is not None:
            w(f'{name}_{attr.rstrip("_")}', value.to_numpy(dtype=float))
    if model.sign_block_weights_ is not None:
        w(f'{name}_sign_block_weights', model.sign_block_weights_)
    if getattr(model, 'linkage_', None) is not None:
        w(f'{name}_clusters', model.clusters_.reindex(y.columns).fillna(0).to_numpy(dtype=float))
        w(f'{name}_linkage', model.linkage_)
        w(f'{name}_cutoff', model.cutoff_)


def fit_case(name, kw, external=None):
    VALUES.clear()
    model = LassoModel(**kw)
    model = model.fit(x, y, external_clusters=external) if external is not None else model.fit(x, y)
    dump_priors(name, model)
    return model


fit_case('auto_lasso', dict(model_type=LassoModelType.LASSO, reg_lambda=2e-6, span=24,
                            auto_sign_constraints=True, auto_sign_use_fit_span=True,
                            auto_sign_adaptive_weights=True))
fit_case('auto_group', dict(model_type=LassoModelType.GROUP_LASSO, reg_lambda=3e-6, group_data=group_data,
                            l1_weight=0.3, auto_sign_constraints=True, auto_sign_threshold_t=1.0,
                            auto_sign_adaptive_weights=True, auto_sign_adaptive_gamma=0.5,
                            auto_sign_excluded_factors=['f3'], auto_sign_ewma_span=50))
fit_case('auto_fcgl', dict(model_type=LassoModelType.FACTOR_CLUSTER_GROUP_LASSO, reg_lambda=4e-6,
                           auto_sign_constraints=True, auto_sign_variance='date',
                           auto_sign_adaptive_weights=True, factors_beta_loading_signs=signs),
         external=clusters)
fit_case('ols_prior', dict(model_type=LassoModelType.LASSO, reg_lambda=2e-6, apply_ols_prior=True,
                           factor_for_prior={'a0': 'f0', 'a1': ['f0', 'f2'], 'a3': ['f1', 'f3']},
                           factors_beta_prior=prior, auto_sign_constraints=True, span=36))
fit_case('bounds_nstd', dict(model_type=LassoModelType.LASSO, reg_lambda=2e-6, apply_ols_prior=True,
                             expert_prior_bound_n_std=1.0, expert_prior_hac_lags=2,
                             expert_prior_bound_centre='floor'))
budget = pd.DataFrame(np.nan, index=assets, columns=factors)
budget.loc['a1', ['f1', 'f3']] = [0.3, 0.1]
budget.loc['a2', 'f0'] = 0.2
w('budget', budget.to_numpy())
fit_case('bounds_budget', dict(model_type=LassoModelType.GROUP_LASSO, reg_lambda=3e-6, group_data=group_data,
                               apply_ols_prior=True, expert_prior_exposure_budget=budget,
                               factor_for_prior={'a1': 'f0', 'a2': 'f2'}, expert_prior_bound_scope='named'))
fit_case('bounds_cluster_mean', dict(model_type=LassoModelType.GROUP_LASSO, reg_lambda=3e-6,
                                     group_data=group_data, apply_ols_prior=True,
                                     expert_prior_budget_rule='cluster_mean'))
fit_case('cond_lasso', dict(model_type=LassoModelType.LASSO, reg_lambda=2e-6, span=30, auto_sign_constraints=True,
                            auto_sign_method='multi_factor_sign_guided', auto_sign_threshold_t=1.5,
                            auto_sign_use_fit_span=True, auto_sign_adaptive_weights=True))
fit_case('cond_fcgl', dict(model_type=LassoModelType.FACTOR_CLUSTER_GROUP_LASSO, reg_lambda=4e-6,
                           auto_sign_constraints=True, auto_sign_method='conditional',
                           auto_sign_on_unidentified='release'),
         external=clusters)
fit_case('disc_hcgl', dict(model_type=LassoModelType.HIERARCHICAL_CLUSTER_GROUP_LASSO, reg_lambda=4e-6,
                           auto_sign_constraints=True))
fit_case('disc_fcgl', dict(model_type=LassoModelType.FACTOR_CLUSTER_GROUP_LASSO, reg_lambda=4e-6, span=30,
                           dependence_measure='spearman', cluster_correlation_span=40, n_clusters=3,
                           linkage_method='average'))
fit_case('disc_coop', dict(model_type=LassoModelType.COOPERATIVE_CLUSTER_GROUP_LASSO, reg_lambda=3e-6,
                           dependence_measure='gerber', cluster_correlation_transform='remove_pc1',
                           distance_transform='chord', cutoff_fraction=0.6))
fit_case('disc_budget', dict(model_type=LassoModelType.HIERARCHICAL_CLUSTER_GROUP_LASSO, reg_lambda=3e-6,
                             apply_ols_prior=True, expert_prior_budget_rule='cluster_mean'))
print('wrote the prior cases')

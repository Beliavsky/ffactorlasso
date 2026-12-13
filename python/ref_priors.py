"""Reference values of the prior-layer functions (signs, adaptive weights, OLS priors, named sets,
budgets, WLS-HAC statistics, competitor geometry, expert bounds) for the Fortran tests.

Writes data/priors/. Run from the repository root:  python python/ref_priors.py
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd

sys.path.insert(0, r'c:\python3\code\public_domain\github\factorlasso\src')
warnings.filterwarnings('ignore')

from factorlasso.priors import _signs as sg  # noqa: E402
from factorlasso.priors import _ols as ols  # noqa: E402
from factorlasso.priors import _budget_modes as bm  # noqa: E402
from factorlasso.priors import _bounds as bd  # noqa: E402
from factorlasso.inference._wls import compute_wls_hac_statistics  # noqa: E402

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'data', 'priors')
os.makedirs(out, exist_ok=True)


def w(name, a):
    a = np.atleast_2d(np.asarray(a, dtype=float))
    with open(os.path.join(out, f'{name}.txt'), 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        for row in a:
            f.write(' '.join('nan' if np.isnan(v) else ('inf' if v > 0 else '-inf') if np.isinf(v)
                             else repr(float(v)) for v in row) + '\n')


rng = np.random.default_rng(5)
t, m, n = 90, 4, 5
x = rng.standard_normal((t, m))
x[:, 3] = 0.8 * x[:, 0] + 0.6 * rng.standard_normal(t)
beta = np.array([[1.0, 0, 0.3, 0], [0.5, -0.4, 0, 0], [0, 0, 0, 0.2], [0.8, 0.1, -0.6, 0.0],
                 [0.0, 0.9, 0, -0.5]])
y = 0.1 + x @ beta.T + rng.standard_normal((t, n))
x[[5, 17], 1] = np.nan
y[:12, 2] = np.nan
y[rng.choice(t, 7, replace=False), 4] = np.nan
w('x', x)
w('y', y)


def stats_row(d):
    return np.vstack([d['slopes'], d['t_stats'], d['standard_errors'], d['effective_n'], d['n_obs'],
                      d['weight_mass']])


for ve in ('independent', 'date'):
    for span in (None, 30.0):
        tag = f"{ve}_{'none' if span is None else int(span)}"
        w(f'pooled_{tag}', stats_row(sg._pooled_sign_statistics(x, y[:, :3], span, ve)))
        s, sl, d = sg._compute_sign_matrix_per_response(x, y, 0.75, ewma_span=span, variance_estimator=ve,
                                                          return_diagnostics=True)
        w(f'matrix_{tag}', np.vstack([s, sl, d['t_stats'], d['effective_n'], d['n_obs']]))
s, sl, d = sg._compute_sign_vector(x, y[:, [0, 3]], clusters=np.array([2, 1, 2, 3]),
                                   master_constraints={1: -1, 3: np.nan}, auto_sign_threshold_t=1.0,
                                   return_diagnostics=True)
w('vector_clusters', np.vstack([s, sl, d['t_stats']]))
s, sl = sg._compute_sign_matrix_per_response(x, y, 0.75, return_slopes=True)
pw = sg._adaptive_penalty_weights(sl, s, gamma=1.5, floor=0.05)
groups = np.zeros((n, 2))
groups[[0, 1, 3], 0] = 1
groups[[2, 4], 1] = 1
w('adaptive_cells', pw)
w('adaptive_rows', sg._aggregate_to_row_weights(pw, s))
w('adaptive_blocks', sg._aggregate_to_block_weights(pw, s, groups))
w('adaptive_signs', s)
w('groups', groups)
# OLS priors
excl = np.zeros((n, m), dtype=bool)
excl[1, 0] = True
for span, tag in ((None, 'none'), (25.0, '25'), (1.0, '1')):
    b, r2, p = ols._compute_ols_prior(x, y, span, min_periods=5, excluded_mask=excl)
    w(f'ols_{tag}', np.vstack([b, r2, p]))
w('joint', np.vstack([ols._compute_joint_ols_prior(x[:, [0, 2]], y[:, 3], None),
                      ols._compute_joint_ols_prior(x[:, [0, 2]], y[:, 3], 20.0)]))
signs = np.array([[1, np.nan, 0, -1], [np.nan] * 4, [-1, 1, np.nan, 0], [1] * 4, [0] * 4], dtype=float)
prior = rng.standard_normal((n, m))
w('incompat_in', np.vstack([signs, prior]))
w('incompat', np.vstack([ols._zero_incompatible_priors(prior, signs),
                         ols._zero_incompatible_priors(prior, None, nonneg=True)]))
# named sets and VIF
xd = pd.DataFrame(x, columns=list('abcd'))
yd = pd.DataFrame(y, columns=[f'r{i}' for i in range(n)])
w('vif', [bm.weighted_max_vif(x=xd[['a', 'd']], y=yd['r0'], span=None, min_periods=3),
          bm.weighted_max_vif(x=xd[['a', 'b']], y=yd['r2'], span=15.0, min_periods=3),
          bm.weighted_max_vif(x=xd[['a', 'c', 'd']], y=yd['r1'], span=None, min_periods=3)])
sel = {'r0': ('a', 'd'), 'r1': ('b',), 'r2': (), 'r3': ('c', 'b'), 'r4': ()}
eff, diag = bm.resolve_named_sets(selections=sel, x=xd, y=yd, span=None, min_periods=3, threshold=1.5)
codes = {'automatic': 1, 'named': 2, 'named_set_accepted': 3, 'named_set_demoted': 4,
         'conditioning_disabled': 5}
w('named', np.column_stack([[len(eff[r]) for r in yd.columns], diag['named_set_status'].map(codes),
                            diag['largest_vif']]))
# budgets
coef = pd.DataFrame(rng.standard_normal((n, m)), index=yd.columns, columns=list('abcd'))
clus = pd.Series([1, 1, 2, 1, 2], index=yd.columns)
loo, status = bm.leave_one_out_budgets(coefficients=coef, clusters=clus)
w('loo_in', coef.to_numpy())
w('loo', loo.to_numpy())
w('loo_ok', (status == 'cluster_mean').astype(float).to_numpy())
declared = pd.DataFrame(np.nan, index=yd.columns, columns=list('abcd'))
declared.loc['r1', ['a', 'c']] = [0.5, 0.0]
declared.loc['r3', 'b'] = 0.2
bud, src = bm.resolve_budgets(responses=yd.columns, factors=xd.columns, declared=declared, automatic=loo)
scodes = {'declared': 1, 'declared_zero': 2, 'cluster_mean': 3, 'undeclared_zero': 4, 'n_std': 5}
w('budgets_declared', declared.to_numpy())
w('budgets', np.vstack([bud.to_numpy(), src.replace(scodes).to_numpy(dtype=float)]))
# WLS-HAC statistics
wt = sg._sign_observation_weights(t, 40.0)
st = compute_wls_hac_statistics(x[:, :2], y[:, 0], wt, hac_lags=3, min_periods=3, return_covariance=True,
                                return_influence=True)
w('wls_coef', np.vstack([st.coefficients, st.standard_error]))
w('wls_cov', st.covariance)
w('wls_influence', st.influence)
w('wls_scalars', [st.observations, st.effective_n, st.calendar_gaps, st.condition_number])
st2 = compute_wls_hac_statistics(x[:, [1, 3]], y[:, 4], None, hac_lags=0, fit_intercept=False)
w('wls_nointercept', np.vstack([st2.coefficients, st2.standard_error]))
# competitor geometry and expert bounds
sl, co = bd._competitor_geometry(xd, yd['r1'], ['a', 'c'], 30.0, 3)
w('geometry', np.vstack([sl.to_numpy(), co.to_numpy()]))
b, r2, p = ols._compute_ols_prior(x, y, None, min_periods=3)
raw = pd.DataFrame(p, index=yd.columns, columns=xd.columns)
sels = {'r0': ('a',), 'r1': ('a', 'c'), 'r2': ('d',), 'r3': ('a',), 'r4': ('b',)}
raw.loc['r1', ['a', 'c']] = ols._compute_joint_ols_prior(x[:, [0, 2]], y[:, 1], None)
raw.loc['r2', 'd'] = b[2, 3]
eff_prior = raw.copy()
eff_prior.loc['r3', 'a'] = 0.0
signs_df = pd.DataFrame(np.nan, index=yd.columns, columns=xd.columns)
signs_df.loc['r1', 'b'] = 1.0
signs_df.loc['r1', 'd'] = 0.0
manual = pd.DataFrame(np.nan, index=yd.columns, columns=xd.columns)
manual.loc['r4', 'b'] = 0.3
budget = pd.DataFrame(np.nan, index=yd.columns, columns=xd.columns)
budget.loc['r1', ['b', 'd']] = [0.2, 0.4]
w('bounds_raw', raw.to_numpy())
w('bounds_eff', eff_prior.to_numpy())
w('bounds_signs', signs_df.to_numpy())
w('bounds_manual', manual.to_numpy())
w('bounds_budget', budget.to_numpy())
lo, up, rec = bd._compute_expert_prior_bounds(xd, yd, sels, raw, eff_prior, manual, None, 1.5, 2, 5,
                                              budget=budget, signs=signs_df)
w('bounds_lower', lo.to_numpy())
w('bounds_upper', up.to_numpy())
w('bounds_records', np.column_stack([rec['reference_beta'], rec['se_hac'], rec['floor'], rec['slack'],
                                     rec['implied_budget']]))
print('wrote', os.path.abspath(out), '\n', rec[['asset', 'factor', 'status']].to_string())

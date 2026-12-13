"""Reference values of the model summary, pooled loading shrinkage and the factor test inversion
(with its calibration) for the Fortran tests. Uses the tight CLARABEL patch of ref_estimator.py
(imported, so it also rewrites data/estimator).

Writes data/linear_extras/. Run from the repository root:  python python/ref_linear_extras.py
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings('ignore')

import ref_estimator as re  # noqa: E402
from factorlasso import LassoModel, LassoModelType  # noqa: E402
from factorlasso.linear_model._inspection import summary  # noqa: E402
from factorlasso.linear_model._pooled_shrinkage import fit_pooled_loading_shrinkage  # noqa: E402
from factorlasso.linear_model._test_inversion import (  # noqa: E402
    FactorTestInversion, calibrate_inversion_tests, _working_covariance, _design)
from scipy.stats import beta as beta_distribution  # noqa: E402

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'data', 'linear_extras')
os.makedirs(out, exist_ok=True)


def w(name, a):
    a = np.atleast_2d(np.asarray(a, dtype=float))
    with open(os.path.join(out, f'{name}.txt'), 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        for row in a:
            f.write(' '.join('nan' if np.isnan(v) else ('inf' if v > 0 else '-inf') if np.isinf(v)
                             else repr(float(v)) for v in row) + '\n')


def ws(name, text):
    with open(os.path.join(out, f'{name}_str.txt'), 'w', encoding='utf-8') as f:
        lines = text.split('\n')
        f.write(f'{len(lines)}\n')
        for line in lines:
            f.write(line + '\n')


# summary of a fitted model with clusters and signs
m = LassoModel(model_type=LassoModelType.HIERARCHICAL_CLUSTER_GROUP_LASSO, reg_lambda=4e-6,
               auto_sign_constraints=True).fit(re.x, re.y)
ws('summary', summary(m))

# pooled loading shrinkage
rng = np.random.default_rng(97)
t, k, n = 50, 2, 5
x = pd.DataFrame(rng.standard_normal((t, k)), columns=['f0', 'f1'])
beta = np.array([[1.0, 0.2], [0.8, 0.3], [0.9, 0.1], [-0.2, 1.0], [0.1, 0.8]])
y = pd.DataFrame(x.to_numpy() @ beta.T + 0.5 * rng.standard_normal((t, n)) + 0.3, columns=[f'a{j}' for j in range(n)])
groups = pd.Series([1, 1, 1, 2, 2], index=y.columns)
wts = pd.Series(rng.uniform(0.5, 2.0, t))
w('ps_x', x.to_numpy())
w('ps_y', y.to_numpy())
w('ps_w', wts.to_numpy())
rows = []
for lam, ww in ((0.0, None), (0.5, wts), (np.inf, wts), (0.05, None)):
    r = fit_pooled_loading_shrinkage(x, y, groups, lam, weights=ww)
    rows.append(np.concatenate([r.coefficients.to_numpy().ravel(), r.pooled_target.to_numpy().ravel(),
                                r.intercept.to_numpy(), r.target_intercept.to_numpy(),
                                [r.weighted_sse, r.penalty, np.nan if r.objective is None else r.objective,
                                 r.target_violation, r.design_rank]]))
w('ps_out', rows)

# factor test inversion on a small panel
t2, n2 = 40, 3
x2 = pd.DataFrame(rng.standard_normal((t2, 2)), columns=['f0', 'f1'])
y2v = x2.to_numpy() @ np.array([[0.8, 0.0], [0.5, 0.4], [0.0, 0.9]]).T + 0.6 * rng.standard_normal((t2, n2))
y2v[:4, 2] = np.nan
y2 = pd.DataFrame(y2v, columns=['a0', 'a1', 'a2'])
signs = pd.DataFrame([[1.0, np.nan], [np.nan, np.nan], [0.0, np.nan]], index=y2.columns, columns=x2.columns)
model = LassoModel(model_type=LassoModelType.LASSO, reg_lambda=1e-3, warmup_period=10, factors_beta_loading_signs=signs)
w('ti_x', x2.to_numpy())
w('ti_y', y2v)
w('ti_signs', signs.to_numpy())
d, cols, obs_rows, obs_assets = _design(x2, y2, model)
cov_w, meta = _working_covariance(x2, y2, d, cols, obs_rows, obs_assets, np.arange(t2))
w('ti_working', [meta['rho'], meta['correlation_shrinkage'], meta['reml_objective']] + list(meta['asset_scales']))
w('ti_corr', np.array(meta['correlation']))
nobs = len(obs_rows)
known = 0.5 ** np.abs(np.subtract.outer(obs_rows, obs_rows)) * (obs_assets[:, None] == obs_assets[None, :]) * 0.36
known = known + 1e-9 * np.eye(nobs)
draws, seed = 19, 4
w('ti_normals', np.random.default_rng(seed).normal(size=(draws, nobs)))
w('ti_known', known)
inv = FactorTestInversion(model, x2, y2, covariance=known, draws=draws, seed=seed)
contrast = pd.DataFrame(0.0, index=y2.columns, columns=x2.columns)
contrast.loc['a1', 'f0'] = 1.0
contrast2 = contrast * 0
contrast2.loc['a0', 'f0'] = 1.0
contrast2.loc['a1', 'f1'] = -1.0
w('ti_estimate', inv.estimate.to_numpy())
tests = []
for cand in (0.3, 0.5, 0.9, 1.6):
    r = inv.test(contrast, cand)
    tests.append([r['estimate'], r['pvalue'], r['pvalue_upper'], r['draws_completed']])
r = inv.test(contrast2, 2.0, accept_above=0.1)
tests.append([r['estimate'], r['pvalue'], r['pvalue_upper'], r['draws_completed']])
w('ti_tests', tests)
res = inv.intervals({'c1': contrast, 'c2': contrast2}, confidence=0.9, grid_size=5, refinements=2, max_expansions=3)
iv = res.intervals
w('ti_intervals', iv[['estimate', 'lower', 'upper', 'lower_resolution', 'upper_resolution', 'acceptance_regions',
                      'candidates']].to_numpy(float))
inv2 = FactorTestInversion(model, x2, y2, draws=draws, seed=seed)
w('ti_working_estimate', inv2.estimate.to_numpy())
r = inv2.test(contrast, 0.2)
w('ti_working_test', [r['estimate'], r['pvalue'], r['draws_completed'], inv2.df, inv2.rss])

# calibration of the rejection probability
cases = []
for case in (1, 2):
    for seed_ in range(60):
        cases.append((case, seed_, 19, rng.uniform()))
cal = pd.DataFrame(cases, columns=['case', 'seed', 'draws', 'pvalue'])
val = cal.copy()
val['seed'] += 1000
val['pvalue'] = rng.uniform(size=len(val)) ** 0.3
cb = calibrate_inversion_tests(cal, val, confidence=0.8, minimum_validation=50)
w('cal_in', np.column_stack([cal['case'], cal['seed'], cal['pvalue'], val['seed'], val['pvalue']]))
cv = cb.coverage
w('cal_out', np.concatenate([[cb.rejection_probability, cb.passed], cv['covered'], cv['experiments'],
                             cv['coverage'], cv['lower_bound']]))
w('beta_ppf', [beta_distribution.ppf(0.025, 40, 3), beta_distribution.ppf(0.5, 2.5, 7.0),
               beta_distribution.ppf(1e-4, 100, 1)])
print('wrote data/linear_extras')

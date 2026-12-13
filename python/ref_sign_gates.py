"""Reference values of the conditional sign gates (pooled, ragged) and of the conditional Gaussian
geometry and sign-gate risk, for the Fortran tests.

Writes data/sign_gates/. Run from the repository root:  python python/ref_sign_gates.py
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd

sys.path.insert(0, r'c:\python3\code\public_domain\github\factorlasso\src')
warnings.filterwarnings('ignore')

from factorlasso.inference._pooled_signs import compute_pooled_sign_gate  # noqa: E402
from factorlasso.inference._ragged_signs import compute_ragged_pooled_sign_gate  # noqa: E402
from factorlasso.inference import _conditional_signs as cs  # noqa: E402

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'data', 'sign_gates')
os.makedirs(out, exist_ok=True)


def w(name, a):
    a = np.atleast_2d(np.asarray(a, dtype=float))
    with open(os.path.join(out, f'{name}.txt'), 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        for row in a:
            f.write(' '.join('nan' if np.isnan(v) else ('inf' if v > 0 else '-inf') if np.isinf(v)
                             else repr(float(v)) for v in row) + '\n')


rng = np.random.default_rng(23)
t, m, n = 60, 3, 6
x = rng.standard_normal((t, m))
beta = np.array([[0.6, 0.0, -0.3], [0.5, 0.05, -0.4], [0.0, 0.8, 0.0], [0.1, 0.7, 0.0],
                 [-0.5, 0.0, 0.3], [-0.4, 0.1, 0.2]])
y = x @ beta.T + 0.8 * rng.standard_normal((t, n))
groups = np.array([7, 7, 3, 3, 9, 9])
wts = rng.uniform(0.5, 2.0, t)
idx = pd.RangeIndex(t)
xf = pd.DataFrame(x, index=idx, columns=['f0', 'f1', 'f2'])
yf = pd.DataFrame(y, index=idx, columns=[f'a{j}' for j in range(n)])
gs = pd.Series(groups, index=yf.columns)
ws = pd.Series(wts, index=idx)
w('x', x)
w('y', y)
w('groups', groups)
w('weights', wts)
for k, (action, thr) in enumerate([('exclude', 2.0), ('release', 1.5), ('zero_only', 3.0)]):
    r = compute_pooled_sign_gate(xf, yf, gs, weights=ws, threshold=thr, action=action)
    w(f'pooled{k}', np.vstack([r.slopes.to_numpy(), r.standard_errors.to_numpy(), r.t_stats.to_numpy(),
                               r.signs.to_numpy(), r.restrictions.to_numpy()]))
    if k == 0:
        w('pooled_misc', [r.effective_n, r.hc1_correction, r.residual_df] + list(r.date_weights.to_numpy()))
r = compute_pooled_sign_gate(xf, yf, gs)
w('pooled_unweighted', np.vstack([r.slopes.to_numpy(), r.standard_errors.to_numpy()]))

# ragged panel: missing response cells, one missing factor row; group 9 has too few observations
yr = y.copy()
yr[rng.uniform(size=(t, n)) < 0.2] = np.nan
yr[:, 4] = np.nan
yr[:57, 5] = np.nan
xr = x.copy()
xr[10, 1] = np.nan
yrf = pd.DataFrame(yr, index=idx, columns=yf.columns)
xrf = pd.DataFrame(xr, index=idx, columns=xf.columns)
rr = compute_ragged_pooled_sign_gate(xrf, yrf, gs, weights=ws, threshold=2.0, action='zero_only',
                                     on_unidentified='release')
w('ragged_x', xr)
w('ragged_y', yr)
w('ragged', np.vstack([rr.slopes.to_numpy(), rr.standard_errors.to_numpy(), rr.t_stats.to_numpy(),
                       rr.signs.to_numpy(), rr.restrictions.to_numpy()]))
d = rr.diagnostics
w('ragged_diag', np.column_stack([d['observations'], d['residual_df'], d['response_observations'],
                                  d['complete_dates'], d['effective_n'], d['hc1_correction'],
                                  (d['status'] == 'ok').astype(float)]))

# conditional Gaussian geometry
a = np.array([[0.5, 0.5, 0, 0, 0, 0], [0, 0, 0.3, 0.7, 0, 0], [0, 0, 0, 0, 0.5, 0.5]])
b = rng.standard_normal((n, n))
omega = b @ b.T / n + 0.2 * np.eye(n)
gamma = 0.4 ** np.abs(np.arange(t)[:, None] - np.arange(t)[None, :])
geo = cs.compute_conditional_gaussian_geometry(x, beta, omega, a, weights=wts, date_covariance=gamma)
w('geo_a', a)
w('geo_omega', omega)
w('geo_map', geo.coefficient_map)
w('geo_fcov', geo.factor_covariance)
w('geo_sd', np.vstack([geo.fit_sd, geo.gate_sd, geo.pooled_means]))
w('geo_corr', geo.fit_gate_correlation.ravel())
geo2 = cs.compute_conditional_gaussian_geometry(x, beta, omega, a, fit_intercept=False)
w('geo2_fcov', geo2.factor_covariance)

# sign-gate risk
rows = []
cases = [(0.3, 0.5, 0.2, 0.25, 0.6, 1.0, 'exclude'), (0.3, 0.5, 0.2, 0.25, 0.6, 1.0, 'release'),
         (-0.1, 0.05, 0.3, 0.1, -0.4, 2.0, 'exclude'), (0.0, 0.0, 0.2, 0.3, 0.9, 1.5, 'release'),
         (0.2, -0.4, 0.1, 0.0, 0.3, 1.0, 'exclude'), (0.2, 0.0, 0.1, 0.0, 0.3, 1.0, 'release'),
         (0.2, 0.4, 0.1, 0.2, 0.3, np.inf, 'exclude'), (0.5, 0.2, 0.3, 0.3, 1.0, 1.0, 'exclude'),
         (0.5, 0.2, 0.0, 0.3, 0.0, 0.5, 'release')]
for beta_, gm, fs, gsd, rho, thr, action in cases:
    r = cs.gaussian_sign_gate_risk(beta_, gm, fs, gsd, rho, threshold=thr, action=action)
    rows.append([beta_, gm, fs, gsd, rho, thr, 1.0 if action == 'exclude' else 0.0,
                 r.estimate_mean, r.estimate_second_moment, r.bias, r.variance, r.mse, r.baseline_mse,
                 r.positive_mse, r.negative_mse, r.weak_mse, r.probability_positive, r.probability_negative,
                 r.probability_weak, r.probability_wrong_sign, r.probability_false_exclusion,
                 r.probability_false_admission, r.probability_clipped])
w('risk', rows)
print('wrote data/sign_gates')

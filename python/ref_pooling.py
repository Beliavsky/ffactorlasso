"""Reference values of pool_gaussian_means and bootstrap_weighted_means for the Fortran tests,
with the numpy random streams those calls consume (so the Fortran replays the draws exactly) and
the covariance root of numpy's eigh.

Writes data/pooling/. Run from the repository root:  python python/ref_pooling.py
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd

sys.path.insert(0, r'c:\python3\code\public_domain\github\factorlasso\src')
warnings.filterwarnings('ignore')

from factorlasso.inference._pooling import pool_gaussian_means  # noqa: E402
from factorlasso.inference._resampling import bootstrap_weighted_means  # noqa: E402
from factorlasso.inference._validation import _psd_root  # noqa: E402

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'data', 'pooling')
os.makedirs(out, exist_ok=True)


def w(name, a):
    a = np.atleast_2d(np.asarray(a, dtype=float))
    with open(os.path.join(out, f'{name}.txt'), 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        for row in a:
            f.write(' '.join('nan' if np.isnan(v) else ('inf' if v > 0 else '-inf') if np.isinf(v)
                             else repr(float(v)) for v in row) + '\n')


rng = np.random.default_rng(31)
n = 6
assets = [f'a{j}' for j in range(n)]
a = rng.standard_normal((n, n))
cov = a @ a.T / 40 + 0.01 * np.eye(n)
mean = pd.Series(rng.normal(0.05, 0.1, n), index=assets)
covf = pd.DataFrame(cov, index=assets, columns=assets)
groups = pd.Series([4, 4, 1, 1, 1, 8], index=assets)
w('mean', mean.to_numpy())
w('cov', cov)
w('groups', groups.to_numpy())
w('root', _psd_root(cov, n)[0])
for k, (kw, seed, draws) in enumerate([(dict(adapt_quadrature=True, quadrature_order=10), 3, 4000),
                                       (dict(adapt_quadrature=False, quadrature_order=8,
                                             mean_prior_location=pd.Series([0.1, 0.0, -0.05],
                                                                           index=[4, 1, 8])), 5, 3000)]):
    r = pool_gaussian_means(mean, covf, groups, mean_prior_scale=0.2,
                            dispersion_prior_scale=pd.Series([0.1, 0.05, 0.2], index=[4, 1, 8]),
                            draws=draws, seed=seed, confidence=0.9, **kw)
    s = np.random.default_rng(seed)
    w(f'pool{k}_uniforms', s.random(draws))
    w(f'pool{k}_normals', s.standard_normal(draws * (3 + 2 * n)))
    e = r.estimates
    w(f'pool{k}_estimates', e[['raw_mean', 'raw_standard_error', 'posterior_mean', 'posterior_sd', 'lower',
                               'upper']].to_numpy())
    w(f'pool{k}_covariance', r.covariance.to_numpy())
    g = r.groups
    w(f'pool{k}_groups', g[['N', 'mean', 'mean_sd', 'mean_lower', 'mean_upper', 'dispersion_mean',
                            'dispersion_median', 'dispersion_lower', 'dispersion_upper']].to_numpy())
    w(f'pool{k}_grid', r.quadrature.to_numpy())
    d = r.diagnostics
    w(f'pool{k}_diag', [d['log_evidence'], d['effective_grid_nodes'], d['maximum_grid_weight'], d['nodes']])
    w(f'pool{k}_draws_head', r.draws.to_numpy()[:5])

# ---------------------------------------------------------------- wild bootstrap of weighted means
t, m = 40, 3
x = rng.standard_normal((t, m)) * 0.02
valid = rng.uniform(size=(t, m)) > 0.1
x[~valid] = np.nan
q = np.where(valid, rng.uniform(0.2, 1.0, (t, m)), 0.0)
calendar = np.cumsum(rng.integers(1, 3, t)).astype(float)
contrasts = np.array([[1.0, -1.0, 0.0], [0.5, 0.25, 0.25]])
draws, seed = 150, 9
r = bootstrap_weighted_means(x, q, calendar=calendar, bandwidth=5.0, scale=np.array([1.0, 2.0, 0.5]),
                             contrasts=contrasts, draws=draws, seed=seed, batch_size=32,
                             return_residuals=True, return_covariances=True)
w('boot_x', x)
w('boot_q', q)
w('boot_calendar', calendar)
w('boot_normals', np.random.default_rng(seed).standard_normal(draws * t))
w('boot_estimate', r['estimate'])
w('boot_covariance', r['covariance'])
w('boot_errors', r['errors'])
w('boot_se', r['standard_errors'])
w('boot_resid7', r['residual_draws'][7])
w('boot_cov11', r['covariance_draws'][11])
print('wrote data/pooling')

"""Reference values of the covariance package (common-period residual correlation, factor
covariance snapshots, alpha uncertainty) for the Fortran tests.

Writes data/covariance/. Run from the repository root:  python python/ref_covariance.py
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd

sys.path.insert(0, r'c:\python3\code\public_domain\github\factorlasso\src')
warnings.filterwarnings('ignore')

from factorlasso.covariance import (  # noqa: E402
    CurrentFactorCovarData, estimate_residual_correlation, estimate_alpha_uncertainty,
    calibrate_alpha_uncertainty, sample_gaussian_estimates, gaussian_quadratic_summary)

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'data', 'covariance')
os.makedirs(out, exist_ok=True)


def w(name, a):
    a = np.atleast_2d(np.asarray(a, dtype=float))
    with open(os.path.join(out, f'{name}.txt'), 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        for row in a:
            f.write(' '.join('nan' if np.isnan(v) else ('inf' if v > 0 else '-inf') if np.isinf(v)
                             else repr(float(v)) for v in row) + '\n')


rng = np.random.default_rng(61)
n, k = 6, 2
assets = [f'a{j}' for j in range(n)]
dates = pd.date_range('2015-01-31', periods=100, freq='ME')
common = rng.standard_normal((100, 2))
resid = 0.02 * (common @ np.array([[1, 1, 0.5, 0, 0, 0.7], [0, 0.2, 0.6, 1, 1, 0.1]]) +
                rng.standard_normal((100, n)))
resid[:9, 4] = np.nan                                     # a later starter
resid[40, 1] = np.nan                                     # an incomplete quarter
quarterly = dates.month % 3 == 0
resid[~quarterly, 5] = np.nan                             # a quarterly asset on the month-end grid
residuals = pd.DataFrame(resid, index=dates, columns=assets)
metadata = pd.DataFrame({'frequency': ['ME'] * 5 + ['QE'], 'beta_span': [36.0] * 5 + [20.0],
                         'annualisation_factor': [12.0] * 5 + [4.0],
                         'residual_scale': [1.0, 1.5, 1.0, 0.8, 1.0, 1.2]}, index=assets)
cutoff = dates[95]
rc = estimate_residual_correlation(residuals, metadata, cutoff)
rcz = estimate_residual_correlation(residuals, metadata, cutoff, span=10.0, missing_policy='zero_innovation')
w('residuals', resid)
w('expected', np.column_stack([np.ones((100, 5)), quarterly]).astype(float))
ends = pd.date_range(dates[0], cutoff, freq='QE')
period = np.zeros(100)
for p, end in enumerate(ends):
    period[(dates > end - pd.offsets.QuarterEnd()) & (dates <= end)] = p + 1
w('periods', period)
w('n_periods', [len(ends)])
w('rc_common', rc.residual_returns.to_numpy())
w('rc_corr', rc.correlation.to_numpy())
w('rc_span', [rc.span])
w('rcz_corr', rcz.correlation.to_numpy())

# factor covariance snapshot
x_covar = pd.DataFrame([[0.04, 0.01], [0.01, 0.09]], index=['f0', 'f1'], columns=['f0', 'f1'])
betas = pd.DataFrame(rng.normal(0.5, 0.4, (n, k)), index=assets, columns=['f0', 'f1'])
rv = rng.uniform(0.0005, 0.002, n)
y_var = pd.DataFrame({'residual_var': rv, 'ewma_var': rv * 2, 'insample_alpha': rng.normal(0, 0.01, n),
                      'r2': rng.uniform(0.2, 0.8, n)}, index=assets)
clusters = pd.Series([1, 1, 2, 2, 2, 3], index=assets)
data = CurrentFactorCovarData(x_covar=x_covar, y_betas=betas, y_variances=y_var, residuals=residuals.iloc[:96],
                              clusters=clusters, residual_correlation=rc, estimation_date=cutoff)
w('x_covar', x_covar.to_numpy())
w('betas', betas.to_numpy())
w('y_var', y_var.to_numpy())
rows = []
for kind, wt, cw in [('orthogonal', 1.0, 1.0), ('orthogonal', 0.5, 1.0), ('empirical', 1.0, 1.0),
                     ('empirical', 0.8, 0.5), ('exposure_cluster', 1.0, 1.0), ('residual_cluster', 1.0, 0.7),
                     ('empirical', 0.0, 1.0)]:
    rows.append(data.get_y_covar(wt, residual_type=kind, residual_corr_weight=cw).to_numpy().ravel())
w('y_covars', rows)
w('resid_covar_subset', data.get_residual_covar(1.0, ['a4', 'a1', 'a2'], residual_type='empirical').to_numpy())
w('model_vols', data.get_model_vols().to_numpy())
w('alpha60', data.estimate_alpha(60).to_numpy())
w('alpha_freq', data.estimate_alpha({'ME': 24, 'QE': 8},
                                    asset_frequencies=metadata['frequency']).to_numpy())
w('snapshot', data.get_snapshot(alpha_span=36).to_numpy(dtype=float))
sub = data.filter_on_tickers(['a3', 'a0', 'a2', 'a5'])
w('filtered_exposure', sub.get_residual_covar(1.0, residual_type='exposure_cluster').to_numpy())
w('filtered_residual', sub.get_residual_covar(1.0, residual_type='residual_cluster').to_numpy())

# alpha uncertainty
t = 60
ra = rng.standard_normal((t, 4)) * 0.01 + 0.002
ra[:5, 1] = np.nan
ra[30, 2] = np.nan
calendar = np.arange(t, dtype=float)
rf = pd.DataFrame(ra, columns=['b0', 'b1', 'b2', 'b3'])
spans = pd.Series([12.0, 24.0, 12.0, 36.0], index=rf.columns)
scale = pd.Series([1.0, 12.0, 1.0, 2.0], index=rf.columns)
au = estimate_alpha_uncertainty(rf, spans, calendar=calendar, bandwidth=4.0, scale=scale, confidence=0.9)
w('au_residuals', ra)
w('au_estimates', au.estimates.to_numpy())
w('au_covariance', au.covariance.to_numpy())
w('au_weights', au.weights.to_numpy())
dg = au.diagnostics
w('au_diag', np.column_stack([dg['observations'], dg['weight_mass'], dg['effective_n'],
                              dg['missing_rows_inside_history'], dg['standard_error'], dg['lower'], dg['upper']]))
cal_n = calibrate_alpha_uncertainty(au, rf, method='normal', confidence=0.9)
shapes = {a: 0.3 ** np.abs(np.subtract.outer(np.arange(int(c)), np.arange(int(c))))
          for a, c in zip(rf.columns, dg['observations'])}
cal_k = calibrate_alpha_uncertainty(au, rf, method='known_shape', confidence=0.9, covariance_shapes=shapes)
cal_a = calibrate_alpha_uncertainty(au, rf, method='ar1', confidence=0.9, cells=21)
for name, cal in (('normal', cal_n), ('known', cal_k), ('ar1', cal_a)):
    w(f'au_cal_{name}', np.column_stack([cal['critical_value'], cal['lower'], cal['upper']]))
w('au_cal_ar1_status', (cal_a['status'] == 'unsupported_irregular_calendar').to_numpy(dtype=float))

mean = np.array([0.01, -0.02, 0.005])
cov = np.array([[4.0, 1.0, 0.5], [1.0, 3.0, 0.2], [0.5, 0.2, 2.0]]) * 1e-4
w('sample', sample_gaussian_estimates(mean, cov, draws=5, seed=3))
w('sample_normals', np.random.default_rng(3).normal(size=(5, 3)))
from factorlasso.inference._validation import _psd_root  # noqa: E402
w('sample_root', _psd_root(cov, 3)[0])
g1 = gaussian_quadratic_summary(mean, cov, np.eye(3))
g2 = gaussian_quadratic_summary(mean, cov, np.eye(3), method='weighted_chi2', confidence=0.8)
w('quad_summary', [[g[key] for key in ('observed', 'noise', 'noise_adjusted', 'lower', 'upper')] for g in (g1, g2)])
print('wrote data/covariance')

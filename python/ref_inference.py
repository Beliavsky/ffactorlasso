"""Reference values of the inference package (HAC geometries, Gaussian pivot critical values,
linear and quadratic intervals, weighted means, the joint WLS region, delta-method HAC intervals,
covariance moment calibration, scalar capacities, AR(1) intervals) for the Fortran tests.

Writes data/inference/ (inputs and outputs). Run from the repository root:
    python python/ref_inference.py
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd

sys.path.insert(0, r'c:\python3\code\public_domain\github\factorlasso\src')
warnings.filterwarnings('ignore')

from factorlasso.inference import _geometry as geo  # noqa: E402
from factorlasso.inference import _gaussian as gau  # noqa: E402
from factorlasso.inference import _intervals as itv  # noqa: E402
from factorlasso.inference import _quadratic as quadm  # noqa: E402
from factorlasso.inference import _mean as mean_m  # noqa: E402
from factorlasso.inference import _joint_regression as jr  # noqa: E402
from factorlasso.inference import _joint_hac as jh  # noqa: E402
from factorlasso.inference import _covariance_moments as cm  # noqa: E402
from factorlasso.inference import _scalar_capacity as sc  # noqa: E402
from factorlasso.inference import _ar1 as ar1  # noqa: E402

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'data', 'inference')
os.makedirs(out, exist_ok=True)


def w(name, a):
    a = np.atleast_2d(np.asarray(a, dtype=float))
    with open(os.path.join(out, f'{name}.txt'), 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        for row in a:
            f.write(' '.join('nan' if np.isnan(v) else ('inf' if v > 0 else '-inf') if np.isinf(v)
                             else repr(float(v)) for v in row) + '\n')


def ar_shape(n, phi):
    return phi ** np.abs(np.arange(n)[:, None] - np.arange(n)[None, :])


rng = np.random.default_rng(11)

# ---------------------------------------------------------------- WLS HAC geometry and statistics
t = 40
design = np.column_stack([np.ones(t), rng.standard_normal((t, 2))])
weights = rng.uniform(0.2, 1.0, t)
weights[[3, 17]] = 0.0
responses = rng.standard_normal((3, t)) + design @ np.array([0.1, 0.5, -0.3])
g1 = geo.compute_wls_hac_geometry(design, weights, 3, coefficient=1)
contrast = np.array([0.0, 1.0, -1.0])
g2 = geo.compute_wls_hac_geometry(design, weights, 2, contrast=contrast)
w('design', design)
w('weights', weights)
w('responses', responses)
w('geo1_linear', g1.linear)
w('geo1_quadratic', g1.quadratic)
w('geo1_residual', g1.residual_map)
w('geo1_stats', np.vstack(g1.statistics(responses)))
w('geo2_linear', g2.linear)
w('geo2_quadratic', g2.quadratic)
w('geo2_stats', np.vstack(g2.statistics(responses)))

# ---------------------------------------------------------------- Gaussian pivot critical values
ts = 25
small = np.column_stack([np.ones(ts), np.sin(np.arange(ts) / 3.0)])
gs = geo.compute_wls_hac_geometry(small, None, 2, coefficient=1)
w('small_design', small)
w('critical', [gau.gaussian_critical_value(gs, ar_shape(ts, 0.0), 0.05),
               gau.gaussian_critical_value(gs, ar_shape(ts, 0.4), 0.05),
               gau.gaussian_critical_value(gs, ar_shape(ts, -0.3), 0.10)])

# ---------------------------------------------------------------- linear intervals
mean = np.array([0.3, -0.2, 1.1])
a = rng.standard_normal((3, 3))
cov = a @ a.T / 10
errors = rng.standard_normal((200, 3)) @ np.linalg.cholesky(cov).T
rep_se = np.sqrt(np.diag(cov)) * rng.uniform(0.7, 1.3, (200, 3))
rep_se[5, 1] = 0.0
errors[6, 2] = 0.0
rep_se[6, 2] = 0.0
w('lin_mean', mean)
w('lin_cov', cov)
w('lin_errors', errors)
w('lin_rep_se', rep_se)
rows = []
for kw in [dict(), dict(simultaneous=True, confidence=0.9), dict(method='bootstrap_t'),
           dict(method='bootstrap_t', simultaneous=True)]:
    r = itv.linear_confidence_intervals(mean, cov, errors=errors, replicate_standard_errors=rep_se, **kw)
    rows.append(np.concatenate([r['standard_error'], r['lower'], r['upper'], r['critical_value']]))
w('lin_out', rows)

# ---------------------------------------------------------------- weighted chi-square quantiles and summaries
eig = np.array([3.0, 1.0, 0.5, 0.2])
w('quad_quantiles', [quadm.gaussian_quadratic_quantile(eig, p) for p in (0.01, 0.05, 0.5, 0.95, 0.999)] +
  [quadm.gaussian_quadratic_quantile(np.array([2.0, 2.0, 0.0]), 0.9),
   quadm.gaussian_quadratic_quantile(np.array([1.0, 1e-3]), 0.95)])
metric = np.diag([1.0, 2.0, 0.5]) + 0.1
rows = []
for method in ('weighted_chi2', 'spectral', 'bootstrap_error_norm'):
    r = quadm.quadratic_confidence_summary(mean, cov, metric, method=method, errors=errors)
    rows.append([r['observed'], r['noise'], r['noise_adjusted'], r['lower'], r['upper'], r['error_norm_radius'],
                 r['uncertainty_rank']])
w('quad_metric', metric)
w('quad_summary', rows)

# ---------------------------------------------------------------- weighted means
tm = 30
q = rng.uniform(0.0, 1.0, (tm, 3))
observed = rng.uniform(size=(tm, 3)) > 0.15
q[~observed] = 0.0
calendar = np.cumsum(rng.integers(1, 3, tm)).astype(float)
gm = mean_m.compute_weighted_mean_hac_geometry(q[:, 0], calendar=calendar, bandwidth=5.0, scale=2.0)
shape_m = np.exp(-np.abs(calendar[:, None] - calendar[None, :]) / 3.0)
ex = mean_m.weighted_mean_hac_expectation(q, observed=observed, calendar=calendar, covariance_shape=shape_m,
                                          bandwidth=5.0, scale=np.array([1.0, 2.0, 0.5]))
w('mean_q', q)
w('mean_observed', observed.astype(float))
w('mean_calendar', calendar)
w('mean_linear', gm.linear)
w('mean_quadratic', gm.quadratic)
w('mean_true', ex['true_covariance'])
w('mean_expected', ex['expected_hac_covariance'])

# ---------------------------------------------------------------- joint WLS region
tj, nj = 30, 3
xj = rng.standard_normal((tj, 2))
yj = np.stack([xj @ rng.standard_normal((2, nj)) + rng.standard_normal((tj, nj)) for _ in range(2)])
mask = rng.uniform(size=(tj, nj)) > 0.1
yj[:, ~mask] = np.nan
wj = np.where(mask, rng.uniform(0.3, 1.0, (tj, nj)), 0.0)
cs = ar_shape(tj, 0.3)
scale = rng.uniform(0.5, 2.0, (nj, 3))
r = jr.joint_wls_gaussian_region(xj, yj, wj, covariance_shape=cs, confidence=0.9, coefficient_scale=scale)
w('joint_x', xj)
w('joint_y', yj.reshape(2, -1))
w('joint_w', wj)
w('joint_scale', scale)
w('joint_coef', np.concatenate([r['coefficient_estimate'].ravel(), r['coefficient_lower'].ravel(),
                                r['coefficient_upper'].ravel()]))
w('joint_var', np.concatenate([r['variance_estimate'].ravel(), r['variance_lower'].ravel(),
                               r['variance_upper'].ravel(), r['effective_n'], [r['coefficient_critical']]]))

# ---------------------------------------------------------------- joint HAC
infl = rng.standard_normal((50, 3))
jac = rng.standard_normal((2, 3))
est = np.array([0.4, -1.0])
d = jh.delta_method_hac_intervals(est, infl, jac, hac_lags=4, confidence_levels=(0.9, 0.99))
w('hac_influence', infl)
w('hac_jacobian', jac)
w('hac_cov', jh.compute_hac_covariance(infl, 4))
w('hac_delta', np.concatenate([d['covariance'].ravel(), d['intervals'][0.9]['lower'], d['intervals'][0.99]['upper']]))
dates = pd.date_range('2020-02-15', periods=50, freq='9D')
agg = jh.aggregate_influence_calendar(pd.DataFrame(infl, index=dates), frequency='Q', end='2021-12-31')
w('hac_periods', (dates.year * 4 + dates.quarter - 1).to_numpy())
w('hac_aggregate', agg.to_numpy())

# ---------------------------------------------------------------- covariance moments
b = rng.standard_normal((3, 3))
mexp = b @ b.T + np.eye(3)
vt = cov + 0.05 * np.eye(3)
batch = np.stack([cov, mexp])
c = cm.calibrate_covariance_moments(batch, expected_covariance=mexp, target_covariance=vt)
w('cm_m', mexp)
w('cm_v', vt)
w('cm_out', np.concatenate([c['covariance'].ravel(), c['transform'].ravel(),
                            [c['relative_moment_error'], c['expected_condition_number']]]))

# ---------------------------------------------------------------- scalar capacities
means = np.vstack([mean, -mean, [0.0, 0.0, 0.0], [2.0, 0.1, -0.5]])
r1 = sc.quadratic_scalar_confidence_summary(means, cov, metric, confidence=0.9)
pw = np.array([1.0, 0.5, 2.0])
r2 = sc.positive_part_confidence_summary(means, cov, pw, confidence=0.9)
w('scalar_means', means)
w('scalar_quadratic', np.vstack([r1['observed'], r1['lower'], r1['upper']]))
w('scalar_positive', np.vstack([r2['observed'], r2['lower'], r2['upper']]))
w('scalar_misc', [r1['noise'], r1['error_covariance_squared_trace'], r1['largest_error_eigenvalue'],
                  r1['uncertainty_rank'], r2['error_covariance_trace']])

# ---------------------------------------------------------------- AR(1) intervals
ta = 30
da = np.column_stack([np.ones(ta), np.cos(np.arange(ta) / 4.0)])
ga = geo.compute_wls_hac_geometry(da, None, 2, coefficient=1)
phi = 0.5
ya = np.zeros((3, ta))
e = rng.standard_normal((3, ta))
ya[:, 0] = e[:, 0]
for k in range(1, ta):
    ya[:, k] = phi * ya[:, k - 1] + e[:, k]
ya[2] = rng.standard_normal(ta)
w('ar_design', da)
w('ar_y', ya)
rows = []
for adaptive in (False, True):
    r = ar1.compute_ar1_interval(ga, ya, phi_max=0.7, cells=41, alpha=0.05, adaptive=adaptive, delta=0.01)
    rows.append(np.concatenate([r.estimate, r.standard_error, r.lower, r.upper, r.critical_value,
                                [r.calibration_alpha]]))
    if adaptive:
        w('ar_retained', r.retained_cells.astype(float))
        w('ar_cells', r.cell_critical_values)
w('ar_out', rows)
w('ar_density', ar1._angular_log_density(da, ya, np.array([-0.6, 0.0, 0.3, 0.65])))
print('wrote data/inference')

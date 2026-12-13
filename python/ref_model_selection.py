"""Reference values of the residual diagnostics and the cross-validated penalty selection for the
Fortran tests. Uses the panel and the tight CLARABEL patch of ref_estimator.py (imported, so it
also rewrites data/estimator).

Writes data/model_selection/. Run from the repository root:  python python/ref_model_selection.py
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
from factorlasso.model_selection import LassoModelCV, LassoModelDiagonalityCV  # noqa: E402
from factorlasso.diagnostics import _residuals as rd  # noqa: E402

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'data', 'model_selection')
os.makedirs(out, exist_ok=True)


def w(name, a):
    a = np.atleast_2d(np.asarray(a, dtype=float))
    with open(os.path.join(out, f'{name}.txt'), 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        for row in a:
            f.write(' '.join('nan' if np.isnan(v) else ('inf' if v > 0 else '-inf') if np.isinf(v)
                             else repr(float(v)) for v in row) + '\n')


# ---------------------------------------------------------------- residual diagnostics
rng = np.random.default_rng(71)
t, n = 120, 8
f = rng.standard_normal((t, 1))
resid = 0.5 * f @ np.array([[1, 1, 1, 0, 0, 0, 0, 0.5]]) + rng.standard_normal((t, n))
resid[:50, 3] = np.nan
resid[rng.uniform(size=(t, n)) < 0.05] = np.nan
frame = pd.DataFrame(resid)
d = rd.diagnose_residuals(frame, n_fitted_per_asset=2.5, significance=0.1, min_periods=40)
w('resid', resid)
w('diag', [d.sphericity, d.threshold, d.top_eigenvalue, d.mp_edge, d.n_above_edge, d.mean_abs_offdiag,
           d.max_abs_offdiag, d.raw_offdiag_ss, d.nu, d.n_obs, d.n_series, d.n_pairs, d.passes])
w('diag_corr', d.correlation.to_numpy())
w('raw_mass', [rd.raw_offdiagonal_mass(frame, min_periods=40)])
mf = rd.missing_factor_components(frame, min_periods=40, loading_floor=0.2)
w('missing', np.column_stack([mf['component'], mf['eigenvalue'], mf['series'], mf['loading']]))
mf2 = rd.missing_factor_components(frame, n_components=2, min_periods=40)
w('missing2', np.column_stack([mf2['component'], mf2['eigenvalue'], mf2['series'], mf2['loading']]))
betas = np.array([[0.5, 1e-7, 0.0, -0.3], [2e-6, 0.0, 0.0, 0.8], [np.nan, 0.1, 0.0, 3e-8]])
sp = rd.effective_sparsity(betas)
sp2 = rd.effective_sparsity(betas, tol=1e-3, rtol=0.0)
w('betas', betas)
w('sparsity', [[s.n_nonzero, s.n_total, s.density, s.per_asset, s.max_per_asset, len(s.empty_factors),
                len(s.empty_assets), s.n_nonfinite, s.tol_used] for s in (sp, sp2)])
st = rd.suggest_tolerance(betas)
w('suggest', [st['gap_lo'], st['gap_hi'], st['gap_orders'], st['suggested_tol'], st['suggested_rtol']])
ret = rng.standard_normal((5, n))
ret[1, 2] = np.nan
labels = pd.DataFrame(np.tile([1, 1, 2, 2, 2, 3, 3, 3], (5, 1)), columns=range(n)).astype(float)
labels.iloc[2, 0] = np.nan
labels.iloc[3, :] = 1.0
pv = rd.partition_variance_share(pd.DataFrame(ret), labels)
w('ret', ret)
w('labels', labels.fillna(0).to_numpy())
w('partition_share', pv.to_numpy(dtype=float))

# ---------------------------------------------------------------- penalty selection
lams = [1e-6, 4e-6, 1.5e-5, 6e-5]
w('lambdas', lams)
cv = LassoModelCV(lambdas=lams, n_splits=3, base_model=LassoModel(model_type=LassoModelType.LASSO)).fit(re.x, re.y)
w('cv_scores', cv.cv_scores_.to_numpy())
w('cv_best', [cv.best_lambda_, cv.best_score_])
w('cv_coef', cv.best_model_.coef_.to_numpy())
cvg = LassoModelCV(lambdas=lams, n_splits=3, use_lambda_path=True,
                   base_model=LassoModel(model_type=LassoModelType.GROUP_LASSO, group_data=re.group_data)).fit(re.x, re.y)
w('cvg_scores', cvg.cv_scores_.to_numpy())
w('cvg_best', [cvg.best_lambda_, cvg.best_score_])
y6 = re.y.iloc[:, :6]
dcv = LassoModelDiagonalityCV(lambdas=lams, n_splits=2, min_periods=20,
                              base_model=LassoModel(model_type=LassoModelType.LASSO)).fit(re.x, y6)
w('dcv_scores', dcv.fold_scores_.to_numpy())
w('dcv_diag', dcv.diagnostics_[['fold_sphericity_mean', 'threshold', 'top_eigenvalue', 'mp_edge', 'n_above_edge',
                                'mean_abs_offdiag', 'raw_offdiag_ss', 'n_nonzero', 'n_empty_factors',
                                'passes']].to_numpy(dtype=float))
w('dcv_best', [dcv.best_lambda_, dcv.best_score_, dcv.threshold_, dcv.passed_])
mfd = dcv.missing_factors_
w('dcv_missing', np.column_stack([mfd['component'], mfd['eigenvalue'], mfd['series'], mfd['loading']])
  if len(mfd) else np.zeros((1, 4)))
print('wrote data/model_selection')

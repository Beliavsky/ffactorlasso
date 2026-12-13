"""Reference nowcasts and bootstrap draws of factorlasso.LassoModel for the Fortran tests.

Uses the panel of ref_estimator.py without its missing factor row and its short-history response;
the bootstrap multipliers are generated here and written, so the Fortran refits see the same draws.
Writes data/bootstrap/. Run from the repository root after ref_estimator.py.
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd

sys.path.insert(0, r'c:\python3\code\public_domain\github\factorlasso\src')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings('ignore')

import ref_estimator as re  # noqa: E402  (the tight CLARABEL patch and the panel)
from factorlasso import LassoModel, LassoModelType  # noqa: E402
from factorlasso.linear_model._bootstrap import bootstrap_factor_betas  # noqa: E402

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'bootstrap')
os.makedirs(out, exist_ok=True)


def w(name, a):
    a = np.atleast_2d(np.asarray(a, dtype=float))
    with open(os.path.join(out, f'{name}.txt'), 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        for row in a:
            f.write(' '.join('nan' if np.isnan(v) else repr(float(v)) for v in row) + '\n')


keep = re.x.notna().all(axis=1)
x = re.x.loc[keep]
y = re.y.loc[keep].drop(columns=['a6'])
w('x', x.to_numpy())
w('y', y.to_numpy())
target = pd.DataFrame(np.random.default_rng(3).standard_normal((3, x.shape[1])) * 0.01,
                      index=pd.bdate_range(x.index[-1] + pd.Timedelta(days=1), periods=3), columns=x.columns)
w('target', target.to_numpy())
for name, kw, alpha_span in [('nowcast_uniform', dict(model_type=LassoModelType.LASSO, reg_lambda=1e-6), None),
                             ('nowcast_ewma', dict(model_type=LassoModelType.LASSO, reg_lambda=1e-6, span=30), None),
                             ('nowcast_alpha', dict(model_type=LassoModelType.LASSO, reg_lambda=1e-6), 20.0)]:
    model = LassoModel(**kw).fit(x, y)
    r = model.nowcast(target, alpha_span=alpha_span)
    w(f'{name}_prediction', r.prediction.to_numpy())
    w(f'{name}_stat_alpha', r.stat_alpha.to_numpy())
    w(f'{name}_effective_n', r.diagnostics['effective_n_obs'].to_numpy())
draws = 25
mult = np.random.default_rng(11).standard_normal((draws, len(x))) * 0.8
w('multipliers', mult)
model = LassoModel(model_type=LassoModelType.GROUP_LASSO, reg_lambda=3e-6, group_data=re.group_data.drop('a6'),
                   auto_sign_constraints=True)
res = bootstrap_factor_betas(model, x, y, draws=draws, bandwidth=4.0,
                             multipliers=pd.DataFrame(mult, columns=x.index))
w('estimate', res.estimate.to_numpy())
w('draws', res.draws.to_numpy())
w('support', res.response_support.to_numpy())
w('audit', res.fit_diagnostics[['clusters', 'sign_cells_changed']].to_numpy(dtype=float))
w('intervals', res.intervals(confidence=0.9).iloc[:, :6].to_numpy(dtype=float))
w('intervals_basic', res.intervals(method='basic').iloc[:, :6].to_numpy(dtype=float))
pw = pd.Series(np.linspace(0.1, 0.3, y.shape[1]), index=y.columns)
w('portfolio', res.portfolio_intervals(pw).iloc[:, :6].to_numpy(dtype=float))
print('wrote', os.path.abspath(out))

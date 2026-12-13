"""Reference values of the prior risk bounds, prior inference wrappers and the expert factor map
for the Fortran tests.

Writes data/prior_tools/. Run from the repository root:  python python/ref_prior_tools.py
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd

sys.path.insert(0, r'c:\python3\code\public_domain\github\factorlasso\src')
warnings.filterwarnings('ignore')

from factorlasso.priors import _risk as rk  # noqa: E402
from factorlasso.priors import _inference as pi  # noqa: E402
from factorlasso.priors._expert_map import map_expert_factor_priors  # noqa: E402

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'data', 'prior_tools')
os.makedirs(out, exist_ok=True)


def w(name, a):
    a = np.atleast_2d(np.asarray(a, dtype=float))
    with open(os.path.join(out, f'{name}.txt'), 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        for row in a:
            f.write(' '.join('nan' if np.isnan(v) else ('inf' if v > 0 else '-inf') if np.isinf(v)
                             else repr(float(v)) for v in row) + '\n')


def ws(name, values):
    with open(os.path.join(out, f'{name}_str.txt'), 'w', encoding='utf-8') as f:
        f.write(f'{len(values)}\n')
        for v in values:
            f.write(f'{"" if v is None else v}\n')


rows = []
for d in (0.0, 0.1, 0.3):
    for tau in (0.0, 0.2, 0.5):
        for lam in (0.0, 0.4, 1.0):
            r = rk.two_factor_minimax_radius(d, tau, lam)
            rows.append([d, tau, lam, r, rk.two_factor_limit_risk(r, d, tau, lam),
                         rk.two_factor_limit_risk(0.3, d, tau, lam, score_variance=2.0, cross_moment=0.2)])
w('risk', rows)
rng = np.random.default_rng(91)
t = 30
f = rng.standard_normal((t, 2))
f[:, 1] += 0.4 * f[:, 0]
cov = 0.3 ** np.abs(np.subtract.outer(np.arange(t), np.arange(t)))
g = rk.gaussian_dominance_information(f, cov)
w('factors', f)
w('dominance', [g.information[0, 0], g.information[0, 1], g.information[1, 1], g.sole_variance, g.coupling,
                g.secondary_variance, g.risk_rate(0.1), g.risk_rate(10.0)])
design = np.column_stack([np.ones(t), f])
geo = pi.compute_prior_hac_geometry(design, rng.uniform(0.5, 1.0, t), 2, 1)
y = rng.standard_normal((2, t))
w('weights', geo.linear * 0 + 1)            # placeholder row so the file set is complete
wts = rng.uniform(0.5, 1.0, t)
geo = pi.compute_prior_hac_geometry(design, wts, 2, 1)
w('wts', wts)
w('y', y)
w('geo_linear', geo.linear)
w('geo_stats', np.vstack(geo.statistics(y)))
ar = pi.compute_ar1_prior_interval(geo, y, cells=31)
w('crit', [pi.gaussian_prior_critical_value(geo, cov, 0.1)] + list(ar.critical_value) + list(ar.lower))

names = ['EQ USA', 'eq Europe ex Japan', 'MSCI World Net Total Return USD Index', 'MSCI Emerging Markets Net Return',
         'MSCI Korea Net Return', 'FTSE EPRA Listed REITs', 'MSCI World Real Estate Net Return',
         'US Treasury 7-10y', 'Global Aggregate', 'Euro Corporates', 'US High Yield', 'EM Bonds (EMBI)',
         'EM Local Currency Bonds', 'US TIPS', 'Global Convertibles', 'CoCo Bonds', 'Floating Rate Notes',
         'Municipal Bonds', 'Gold Spot', 'Oil Futures', 'Gold Miners', 'Hybrid IG Credit', 'Government and Corporate',
         'Private Equity', 'Preferred Arbitrage', 'Cash']
classes = ['Equity', 'Equity', 'Equity', 'Equity', 'Equity', 'Equity', 'Equity', 'Bonds', 'Bonds', 'Bonds', 'Bonds',
           'Bonds', 'Bonds', 'Bonds', 'Hybrid', 'Hybrid', 'Bonds', 'Bonds', 'Commodity', 'Commodity', 'Commodity',
           'Hybrid', 'Bonds', 'Alternatives', 'Hybrid', 'Bonds']
tickers = [f't{k}' for k in range(len(names))]
factors = ['Equity', 'Rates', 'Credit IG', 'Credit HY', 'Credit EM', 'Inflation', 'Gold']   # no Oil
res = map_expert_factor_priors(pd.Series(names, index=tickers), factors, asset_class=pd.Series(classes, index=tickers),
                               ticker_overrides={'T25': ['Rates', 'Credit IG']}, policy_version='v1')
ws('names', names)
ws('classes', classes)
ws('selection', res.audit['selection'].tolist())
ws('source', res.audit['source'].tolist())
ws('rule', res.audit['rule'].tolist())
res2 = map_expert_factor_priors(pd.Series(names, index=tickers), factors + ['Oil'])
ws('selection_noclass', res2.audit['selection'].tolist())
ws('rule_noclass', res2.audit['rule'].tolist())
print('wrote data/prior_tools')

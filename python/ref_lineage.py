"""Reference values of the risk-cluster lineage (matching, tracks, classification, labels) for the
Fortran tests.

Writes data/lineage/. Run from the repository root:  python python/ref_lineage.py
String outputs are written one per line in *_str.txt files.
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd

sys.path.insert(0, r'c:\python3\code\public_domain\github\factorlasso\src')
warnings.filterwarnings('ignore')

from factorlasso.covariance import CurrentFactorCovarData, RollingFactorCovarData  # noqa: E402
from factorlasso.diagnostics import analyze_cluster_lineage  # noqa: E402
from factorlasso.diagnostics._lineage import linear_sum_assignment, solve_max_weight_matching  # noqa: E402

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'data', 'lineage')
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
            f.write(f'{v}\n')


rng = np.random.default_rng(83)
n, nd = 10, 9
factors = ['Equity', 'Rates', 'Credit']
assets = [f'x{j}' for j in range(n)]
base = np.array([[1.0, 0.0, 0.1], [0.9, 0.1, 0.0], [1.1, -0.1, 0.2], [0.2, 0.0, 0.0], [0.3, 0.1, 0.0],
                 [0.0, 1.0, 0.1], [0.1, 0.9, 0.0], [0.0, 0.2, 0.8], [0.1, 0.3, 0.9], [0.0, 0.1, 1.0]])
labels_by_date = [
    [1, 1, 1, 2, 2, 3, 3, 4, 4, 4],
    [1, 1, 1, 2, 2, 3, 3, 4, 4, 4],
    [1, 1, 1, 1, 1, 3, 3, 4, 4, 4],          # merge 1 + 2
    [1, 1, 1, 2, 2, 3, 3, 4, 4, 4],          # split again
    [2, 2, 2, 5, 5, 3, 3, 4, 4, 4],          # relabelled raw ids
    [2, 2, 2, 5, 5, 3, 3, 0, 0, 0],          # cluster 4 disappears (unclustered assets)
    [2, 2, 2, 5, 5, 3, 3, 7, 7, 7],          # and comes back
    [2, 2, 2, 5, 5, 3, 3, 3, 7, 7],
    [10, 10, 2, 5, 5, 3, 3, 7, 7, 7],
]
dates = pd.date_range('2021-01-31', periods=nd, freq='ME')
roll = RollingFactorCovarData()
for i, d in enumerate(dates):
    a = rng.standard_normal((3, 3)) * 0.02
    x_covar = pd.DataFrame(np.diag([0.03, 0.006, 0.01]) + a @ a.T, index=factors, columns=factors)
    betas = pd.DataFrame(base + 0.03 * rng.standard_normal((n, 3)) + 0.01 * i, index=assets, columns=factors)
    rv = rng.uniform(0.0005, 0.003, n)
    y_var = pd.DataFrame({'residual_var': rv, 'ewma_var': rv, 'insample_alpha': 0.0, 'r2': 0.5}, index=assets)
    lab = pd.Series(labels_by_date[i], index=assets, dtype=float).replace(0, np.nan)
    roll.add(d, CurrentFactorCovarData(x_covar=x_covar, y_betas=betas, y_variances=y_var, clusters=lab))
    w(f'x_covar{i}', x_covar.to_numpy())
    w(f'betas{i}', betas.to_numpy())
    w(f'rv{i}', rv)
w('labels', np.array(labels_by_date))
w('days', ((dates - pd.Timestamp('1970-01-01')) / pd.Timedelta(days=1)).to_numpy())

meta = pd.DataFrame({'Sub Asset Class': ['US Eq', 'US Eq', 'EU Eq', 'Def Eq', 'Def Eq', 'Govt', 'Govt', 'IG', 'IG', 'HY'],
                     'Asset Class': ['Equity'] * 5 + ['Bonds'] * 5}, index=assets)
ws('sub_class', meta['Sub Asset Class'].tolist())
ws('asset_class', meta['Asset Class'].tolist())


def did(s):
    return 0 if s is None or (isinstance(s, float) and np.isnan(s)) else int(str(s)[1:])


cases = [('mcf', dict()), ('greedy', dict(method='greedy')),
         ('blend', dict(combine='blend', weighting='inv_vol', overlap_metric='jaccard', bridge_window=2))]
for name, kw in cases:
    rep = analyze_cluster_lineage(roll, **kw)
    rl = rep.relabel.copy()
    rl['d'] = rl['date'].map({d: i + 1 for i, d in enumerate(dates)})
    rl = rl.sort_values(['d', 'raw_label'])
    w(f'{name}_relabel', np.column_stack([rl['d'], rl['raw_label'].astype(float), rl['derived_id'].map(did)]))
    lg = rep.lineage
    w(f'{name}_lineage', np.column_stack([lg['parent_id'].map(did), lg['child_id'].map(did),
                                          lg['date'].map({d: i + 1 for i, d in enumerate(dates)})]))
    ws(f'{name}_events', lg['event'].tolist())
    cl = rep.classification.copy()
    cl = cl.loc[sorted(cl.index, key=did)]
    w(f'{name}_class', cl[['beta_stability', 'coverage', 'lifetime', 'mean_factor_vol', 'vol_trend']].to_numpy(float))
    ws(f'{name}_class', [f'{a}|{b}|{c}|{e}|{f}' for a, b, c, e, f in
                         zip(cl['track_type'], cl['stability_label'], cl['persistence'], cl['vol_regime'], cl['modal_dom'])])
    tr = rep.transitions
    w(f'{name}_transitions', np.column_stack([tr['derived_id'].map(did), tr['date'].map(
        {d: i + 1 for i, d in enumerate(dates)}), tr['detail'].str.slice(11).astype(float)])
      if len(tr) else np.zeros((1, 3)))
    w(f'{name}_factor_covar', rep.factor_covar.to_numpy())
    fl = rep.factor_labels()
    ws(f'{name}_factor_labels', [fl[k] for k in sorted(fl.index, key=did)])
    lt = rep.label_tracks(meta)
    ws(f'{name}_meta_labels', [lt[k] for k in sorted(lt.index, key=did)])
    mp = rep.to_membership_panel().reindex(columns=assets)
    w(f'{name}_membership', mp.apply(lambda col: col.map(did)).to_numpy(dtype=float))
    tracks = [rep.tracks[k] for k in sorted(rep.tracks, key=did)]
    w(f'{name}_track_vols', np.concatenate([np.column_stack([t.factor_vol, t.idio_vol, t.total_vol, t.r2])
                                            for t in tracks]))

# the assignment primitives
cost = np.array([[4.0, 1.0, 3.0, 2.5], [2.0, 0.5, 5.0, 1.0], [3.0, 2.0, 2.0, 0.1]])
r, c = linear_sum_assignment(cost)
r2, c2 = linear_sum_assignment(cost.T)
w('lsa', np.concatenate([c, [np.nan], r2, c2]))
edges = [(0, 1, 3.0), (0, 2, 2.0), (1, 1, 2.5), (2, 0, 1.0), (2, 2, 4.0), (3, 2, 1.0)]
m = solve_max_weight_matching(4, 3, edges)
w('matching', [m.get(k, -1) for k in range(4)])
print('wrote data/lineage')

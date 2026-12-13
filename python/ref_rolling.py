"""Reference values of the rolling partitions (smoothers, recluster schedules), co-association
panels, stability statistics and stability-pooled scores for the Fortran tests.

Writes data/rolling/. Run from the repository root:  python python/ref_rolling.py
Dates are passed to Fortran as day numbers (days since 1970-01-01) and row positions.
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd

sys.path.insert(0, r'c:\python3\code\public_domain\github\factorlasso\src')
warnings.filterwarnings('ignore')

from factorlasso import LassoModel, LassoModelType  # noqa: E402
from factorlasso.cluster import _smoothing as sm  # noqa: E402
from factorlasso.cluster._stability import compute_cluster_stability_statistics  # noqa: E402
from factorlasso.cluster._standardization import score_with_stability_pooled_clusters  # noqa: E402

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'data', 'rolling')
os.makedirs(out, exist_ok=True)


def w(name, a):
    a = np.atleast_2d(np.asarray(a, dtype=float))
    with open(os.path.join(out, f'{name}.txt'), 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        for row in a:
            f.write(' '.join('nan' if np.isnan(v) else ('inf' if v > 0 else '-inf') if np.isinf(v)
                             else repr(float(v)) for v in row) + '\n')


def days(index):
    return ((pd.DatetimeIndex(index) - pd.Timestamp('1970-01-01')) / pd.Timedelta(days=1)).to_numpy()


rng = np.random.default_rng(53)
t, n = 300, 9
dates = pd.bdate_range('2020-01-01', periods=t)
assets = [f'a{j}' for j in range(n)]
common = rng.standard_normal((t, 3))
load = np.zeros((n, 3))
load[:3, 0] = 1.0
load[3:6, 1] = 1.0
load[6:, 2] = 1.0
load[2] = [0.6, 0.6, 0.0]                       # a boundary asset
yv = 0.01 * (common @ load.T + 0.9 * rng.standard_normal((t, n)))
yv[:70, 8] = np.nan                             # a late entrant
yv[rng.uniform(size=(t, n)) < 0.03] = np.nan
y = pd.DataFrame(yv, index=dates, columns=assets)
est = list(y.index.to_series().groupby(y.index.to_period('M')).last())
rows = [y.index.get_loc(d) + 1 for d in est]
w('y', yv)
w('date_rows', rows)
w('est_days', days(est))
anchors = pd.date_range(est[0], est[-1], freq='QE')
w('anchors', days(anchors))
w('recluster', [sm._is_recluster_date(d, est, 'QE') for d in est])
eligibility = pd.DataFrame(True, index=est, columns=assets)
eligibility.iloc[4:7, 1] = False


def run(name, model, elig=None):
    data = sm.compute_rolling_smoothed_clusters(y, est, model, eligibility=elig)
    panel = pd.DataFrame({d: data.clusters[d].reindex(assets) for d in est}).T.fillna(0)
    w(f'{name}_clusters', panel.to_numpy())
    w(f'{name}_cutoffs', [data.cutoffs[d] for d in est])
    w(f'{name}_linkage_last', data.linkages[est[-1]])
    w(f'{name}_co', data.co_association.reindex(columns=assets).to_numpy())
    return data


base = run('none', LassoModel(model_type=LassoModelType.HIERARCHICAL_CLUSTER_GROUP_LASSO))
run('hold', LassoModel(model_type=LassoModelType.HIERARCHICAL_CLUSTER_GROUP_LASSO, span=20,
                       cluster_smoother_type=sm.ClusterSmootherType.HOLD, recluster_freq='QE'))
run('bonus', LassoModel(model_type=LassoModelType.HIERARCHICAL_CLUSTER_GROUP_LASSO, dependence_measure='spearman',
                        cluster_smoother_type=sm.ClusterSmootherType.PARTITION_BONUS, smoother_delta=0.1,
                        linkage_method='average', cutoff_fraction=0.6))
run('ewma', LassoModel(model_type=LassoModelType.HIERARCHICAL_CLUSTER_GROUP_LASSO, cluster_correlation_span=40,
                       cluster_smoother_type=sm.ClusterSmootherType.SIMILARITY_EWMA, smoother_lambda=0.6,
                       cluster_correlation_transform='remove_pc1', n_clusters=3), elig=eligibility)
run('bonus_sched', LassoModel(model_type=LassoModelType.HIERARCHICAL_CLUSTER_GROUP_LASSO, warmup_period=15,
                              cluster_smoother_type=sm.ClusterSmootherType.PARTITION_BONUS, smoother_delta=0.2,
                              recluster_freq='QE'), elig=eligibility)

# co-association panels of the base partitions
parts = base.clusters
w('co_window3', sm.compute_co_association_panel(parts, window=3, min_history=2).reindex(columns=assets).to_numpy())
w('co_ewma', sm.compute_co_association_panel(parts, span=3, adjust=True).reindex(columns=assets).to_numpy())
w('co_ewma_noadj', sm.compute_co_association_panel(parts, span=3, adjust=False).reindex(columns=assets).to_numpy())

# stability statistics on the month-end partitions
stats = compute_cluster_stability_statistics(parts, {'ME': 4, 'QE': 2}, min_history=3)
w('months', [d.year * 12 + d.month for d in est])
w('stab_wi', stats.w_i.reindex(columns=assets).to_numpy())
w('stab_cluster_ids', stats.w_g.columns.to_numpy(dtype=float))
w('stab_wg', stats.w_g.to_numpy())
w('stab_coverage', stats.coverage.to_numpy(dtype=float))
membership = pd.DataFrame({d: parts[d].reindex(assets) for d in est}).T.astype(float)
b = stats.boundary_statistics(membership).iloc[0]
w('stab_boundary', [b['mean_w_reassigned'], b['mean_w_stable'], b['reassignment_rate_bottom_w_quartile'],
                    b['reassignment_rate_top_w_quartile'], b['bottom_w_cut'], b['top_w_cut']])
sz = stats.size_vs_w_correlation()
w('stab_size', np.column_stack([sz['clusters'], sz['size_w_correlation'], sz['abs_correlation_gt_0_5']]))
disp = stats.within_cluster_asset_w_dispersion()
w('stab_disp', np.column_stack([[est.index(d) + 1 for d in disp['date']], disp['cluster_id'], disp['cluster_size'],
                                disp['w_asset_std']]))

# stability-pooled scoring of a daily signal
signal = pd.DataFrame(rng.standard_normal((60, n)), index=dates[-60:], columns=assets)
signal.iloc[3, 2] = np.nan
w('signal', signal.to_numpy())
w('signal_days', days(signal.index))
for k, pooling in enumerate(('none', 'cluster_variance', 'asset_variance')):
    scored = score_with_stability_pooled_clusters(signal, parts, stability_weights=stats.w_i, min_cluster_size=2,
                                                  pooling_type=pooling)
    w(f'score_{pooling}', scored.reindex(columns=assets).to_numpy())
scored = score_with_stability_pooled_clusters(signal, {})
w('score_global', scored.to_numpy())
print('wrote data/rolling')

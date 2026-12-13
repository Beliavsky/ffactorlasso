"""Reference values of the response-clustering functions (dependence matrices, PC1 removal,
linkages and flat clusters) for the Fortran tests.

Writes data/cluster/. Run from the repository root:  python python/ref_cluster.py
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd
from scipy.cluster import hierarchy as spc
from scipy.spatial.distance import squareform

sys.path.insert(0, r'c:\python3\code\public_domain\github\factorlasso\src')
warnings.filterwarnings('ignore')

from factorlasso.cluster import _dependence as dep  # noqa: E402
from factorlasso.cluster import _hierarchical as hier  # noqa: E402

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'data', 'cluster')
os.makedirs(out, exist_ok=True)


def w(name, a):
    a = np.atleast_2d(np.asarray(a, dtype=float))
    with open(os.path.join(out, f'{name}.txt'), 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        for row in a:
            f.write(' '.join('nan' if np.isnan(v) else ('inf' if v > 0 else '-inf') if np.isinf(v)
                             else repr(float(v)) for v in row) + '\n')


rng = np.random.default_rng(41)
t, n = 80, 10
common = rng.standard_normal((t, 3))
load = np.zeros((n, 3))
load[:4, 0] = 1.0
load[4:7, 1] = 1.0
load[7:, 2] = 1.0
a = common @ load.T + 0.8 * rng.standard_normal((t, n)) + 0.5 * rng.standard_normal((t, 1))
a[:7, 2] = np.nan
a[rng.uniform(size=(t, n)) < 0.05] = np.nan
a[:, 9] = np.round(a[:, 9], 0)      # ties for the ranks
w('a', a)
w('pearson', dep.compute_dependence_matrix(a))
w('spearman', dep.compute_dependence_matrix(a, 'spearman'))
w('ewm', dep.compute_dependence_matrix(a, span=20.0))
w('spearman_ewm', dep.compute_dependence_matrix(a, 'spearman', span=30.0))
w('gerber', dep.compute_dependence_matrix(a, 'gerber', gerber_threshold=0.4))
w('gerber_span', dep.compute_dependence_matrix(a, 'gerber', span=25.0))
w('ranks', pd.DataFrame(a).rank().to_numpy())

corr = dep.compute_dependence_matrix(a)
r = hier.remove_first_principal_component(pd.DataFrame(corr))
w('pc1', r.correlation.to_numpy())
w('pc1_misc', [r.removed_eigenvalue, r.removed_variance_share, r.minimum_residual_variance, r.eigengap,
               r.missing_offdiagonal_pairs])

methods = ('single', 'complete', 'average', 'weighted', 'centroid', 'median', 'ward')
rows_z, rows_l = [], []
for transform in ('one_minus_rho', 'chord', 'arccos'):
    dist = hier._corr_to_distance(corr, transform)
    if transform == 'one_minus_rho':
        w('dist', dist)
    for m in methods:
        z = spc.linkage(squareform(dist, checks=False), method=m)
        rows_z.append(z.ravel())
        labels = [spc.fcluster(z, frac * dist.max(), criterion='distance') for frac in (0.3, 0.5, 0.8)]
        labels += [spc.fcluster(z, k, criterion='maxclust') for k in range(1, n + 1)]
        rows_l.append(np.concatenate(labels))
w('linkages', rows_z)
w('labels', rows_l)
rows = []
for kw in [dict(), dict(linkage_method='average', cutoff_fraction=0.7), dict(n_clusters=3),
           dict(linkage_method='complete', distance_transform='chord', n_clusters=4)]:
    labels, z, cutoff = hier.compute_clusters_from_corr_matrix(pd.DataFrame(corr), **kw)
    rows.append(np.concatenate([labels.to_numpy(), [cutoff]]))
labels, z, cutoff = hier.compute_clusters_from_corr_matrix(r.correlation)
rows.append(np.concatenate([labels.to_numpy(), [cutoff]]))
w('clusters', rows)
print('wrote data/cluster')

#!/usr/bin/env python3
"""SMACOF MDS of a published distance matrix into 3 dimensions (an experiment).

Classical MDS (as on the site) keeps the 3 largest directions of the 5-D or 3-D solution.
SMACOF starts from the classical 3-D result and then moves the points to minimise the stress
(the mismatch between distances on screen and in the matrix) directly in 3-D.
Writes the raw coordinates as JSON; scripts/layout-map.mjs makes the map from them.

Needs scikit-learn (pip install scikit-learn; not in requirements.txt).
Usage: .venv/bin/python smacof_map.py <dists folder> <points> <out.json>
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr
from sklearn.manifold import MDS
from sklearn.neighbors import NearestNeighbors

from dist_blocks import load_matrix

folder, size, out = sys.argv[1], int(sys.argv[2]), Path(sys.argv[3])
d = load_matrix(folder, size).astype(np.float64)


def classical(distances, dimensions=3):
    n = len(distances)
    centring = np.eye(n) - 1.0 / n
    values, vectors = np.linalg.eigh(-0.5 * centring @ (distances ** 2) @ centring)
    top = np.argsort(values)[::-1][:dimensions]
    return vectors[:, top] * np.sqrt(values[top])


# The yardsticks: true neighbours kept on screen, rank correlation and stress-1 over random pairs.
rng = np.random.default_rng(0)
a = rng.integers(0, size, 400000)
b = rng.integers(0, size, 400000)
keep = a != b
a, b = a[keep], b[keep]
k = min(10, size - 1)
masked = d.copy()
np.fill_diagonal(masked, np.inf)
true_nn = np.argsort(masked, axis=1)[:, :k]


def report(name, x):
    nn = NearestNeighbors(n_neighbors=k + 1).fit(x).kneighbors(x, return_distance=False)[:, 1:]
    kept = np.mean([len(set(nn[i]) & set(true_nn[i])) / k for i in range(size)])
    screen = np.linalg.norm(x[a] - x[b], axis=1)
    rho = spearmanr(screen, d[a, b]).statistic
    scale = (screen * d[a, b]).sum() / (screen ** 2).sum()
    stress = np.sqrt(((scale * screen - d[a, b]) ** 2).sum() / (d[a, b] ** 2).sum())
    print(f'{name:12s} true neighbours kept {kept:.3f} | rank correlation {rho:.3f} | stress-1 {stress:.3f}', flush=True)


start = classical(d)
report('classical', start)
x = MDS(n_components=3, metric_mds=True, dissimilarity='precomputed', n_init=1, max_iter=300, eps=1e-6,
        random_state=0).fit_transform(d, init=start)
report('SMACOF', x)
out.write_text(json.dumps({'coords': x.tolist()}))

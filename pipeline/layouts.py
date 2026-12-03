#!/usr/bin/env python3
"""Other ways to place the points of a published distance matrix in 3 dimensions (experiments).

Methods: umap, pacmap, sammon, hyperbolic. (t-SNE and SMACOF have their own scripts.)
Writes the raw coordinates as JSON, in the row order of the matrix; scripts/layout-map.mjs makes the map.
Needs scikit-learn, umap-learn and pacmap (not in requirements.txt).

  umap        UMAP on the precomputed distances (15 neighbours, min_dist 0.1).
  pacmap      PaCMAP: it needs coordinates, so it gets the 100 largest classical MDS directions of the
              matrix, which reproduce its distances closely.
  sammon      Sammon mapping: stress with every distance weighted by 1 / true distance, so that small
              distances count more. L-BFGS from the classical 3-D result.
  hyperbolic  Points on the hyperboloid model of 3-D hyperbolic space, so that the distance between two
              points is arccosh(...), which grows exponentially and suits tree-like data. The matrix is
              multiplied by a scale c (the curvature), chosen from a few values on a subset. The Poincare
              ball is unreadable at the best scales (every point hugs the surface), so the map shows the
              radial view instead: the distance from the centre is the true hyperbolic distance and the
              direction is kept; distances between other points are not preserved in that flat view. The
              JSON also holds `v`, the hyperboloid coordinates, for scoring. L-BFGS from the classical 3-D result.

Usage: .venv/bin/python layouts.py <method> <dists folder> <points> <out.json>
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from dist_blocks import load_matrix


def classical(d, dimensions):
    """Coordinates from classical MDS: the largest `dimensions` directions, positive ones only."""
    n = len(d)
    squared = d ** 2
    means = squared.mean(axis=0)
    centred = -0.5 * (squared - means[None, :] - means[:, None] + means.mean())
    if n > 5000:  # only the largest directions are needed: much faster than all of them
        from scipy.sparse.linalg import eigsh
        values, vectors = eigsh(centred, k=dimensions, which='LA')
    else:
        values, vectors = np.linalg.eigh(centred)
    top = np.argsort(values)[::-1][:dimensions]
    return vectors[:, top] * np.sqrt(np.maximum(values[top], 0))


# ---- Sammon -------------------------------------------------------------------------------------------

def sammon_loss(flat, d, weights, total):
    y = flat.reshape(-1, 3)
    sq = (y * y).sum(1)
    dist = np.sqrt(np.maximum(sq[:, None] + sq[None, :] - 2 * y @ y.T, 1e-12))
    diff = dist - d
    loss = float((weights * diff * diff).sum() / (2 * total))  # every pair is counted twice
    c = 2 * weights * diff / dist / total
    np.fill_diagonal(c, 0)
    grad = c.sum(1)[:, None] * y - c @ y
    return loss, grad.ravel()


def sammon(d, start, iterations=400):
    weights = np.where(d > 1e-6, 1.0 / np.maximum(d, 1e-6), 0)
    np.fill_diagonal(weights, 0)
    total = float(np.triu(d, 1).sum())
    result = minimize(sammon_loss, start.ravel(), args=(d, weights, total), jac=True, method='L-BFGS-B',
                      options={'maxiter': iterations, 'maxfun': iterations * 2, 'ftol': 1e-12, 'gtol': 1e-9})
    print('sammon loss', result.fun, 'iterations', result.nit, result.message, flush=True)
    return result.x.reshape(-1, 3)


# ---- Hyperbolic ---------------------------------------------------------------------------------------

def hyperbolic_loss(flat, target, total):
    v = flat.reshape(-1, 3)
    x0 = np.sqrt(1 + (v * v).sum(1))
    g = np.maximum(x0[:, None] * x0[None, :] - v @ v.T, 1 + 1e-7)
    diff = np.arccosh(g) - target
    loss = float((diff * diff).sum() / total)
    c = 2 * diff / np.sqrt(g * g - 1) / total
    np.fill_diagonal(c, 0)
    grad = 2 * ((c @ x0)[:, None] * (v / x0[:, None]) - c @ v)
    return loss, grad.ravel()


def hyperbolic_fit(d, scale, start, iterations):
    target = scale * d
    total = float((target * target).sum())
    result = minimize(hyperbolic_loss, (scale * start).ravel(), args=(target, total), jac=True, method='L-BFGS-B',
                      options={'maxiter': iterations, 'maxfun': iterations * 2, 'ftol': 1e-12, 'gtol': 1e-9})
    return result.x.reshape(-1, 3), result.fun, result


def hyperbolic(d):
    rng = np.random.default_rng(0)
    subset = np.sort(rng.choice(len(d), size=min(len(d), 700), replace=False))
    small = d[np.ix_(subset, subset)]
    small_start = classical(small, 3)
    best = None
    for scale in (1.0, 2.0, 4.0, 8.0, 16.0):
        _, loss, _ = hyperbolic_fit(small, scale, small_start, 200)
        print(f'  scale {scale}: relative squared error on {len(subset)} points {loss:.4f}', flush=True)
        if best is None or loss < best[1]:
            best = (scale, loss)
    scale = best[0]
    v, loss, result = hyperbolic_fit(d, scale, classical(d, 3), 300)
    print('hyperbolic scale', scale, 'relative squared error', loss, 'iterations', result.nit, result.message, flush=True)
    norm = np.linalg.norm(v, axis=1)
    radial = v / np.maximum(norm, 1e-12)[:, None] * np.arcsinh(norm)[:, None]  # |v| = sinh(r)
    return radial, v, scale


# ---- UMAP, PaCMAP -------------------------------------------------------------------------------------

def umap_layout(d):
    import umap
    return umap.UMAP(n_components=3, metric='precomputed', n_neighbors=15, min_dist=0.1, random_state=0).fit_transform(d)


def pacmap_layout(d):
    import pacmap
    x = classical(d, min(100, len(d) - 1))
    return pacmap.PaCMAP(n_components=3, n_neighbors=None, MN_ratio=0.5, FP_ratio=2.0, random_state=0).fit_transform(x, init='pca')


if __name__ == '__main__':
    method, folder, size, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), Path(sys.argv[4])
    d = load_matrix(folder, size).astype(np.float64)
    started = time.time()
    extra = {}
    if method == 'umap':
        coords = umap_layout(d)
    elif method == 'pacmap':
        coords = pacmap_layout(d)
    elif method == 'sammon':
        coords = sammon(d, classical(d, 3))
    elif method == 'hyperbolic':
        coords, v, scale = hyperbolic(d)
        extra = {'v': v.tolist(), 'scale': scale}
    else:
        raise SystemExit(f'unknown method {method}')
    print(f'{method} on {size} points: {time.time() - started:.0f} s')
    out.write_text(json.dumps({'coords': np.asarray(coords).tolist(), **extra}))

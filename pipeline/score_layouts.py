#!/usr/bin/env python3
"""Scores 3-D layouts of a distance matrix with the same three yardsticks (an experiment).

For each layout, with its own screen distances (plain 3-D distance; for the hyperbolic layout the true
hyperbolic distance from its hyperboloid coordinates):
  kept     of each point's 10 truly nearest points (by the matrix), the share that is among its 10 nearest on screen
  rank     Spearman rank correlation of screen distance with matrix distance over 400,000 random pairs
  stress   Kruskal stress-1 over the same pairs, after the best single scale factor (0 is perfect)

Layouts are raw JSON files named <tag>-<method>.json (rows in matrix order) in the folder given; `default` is
classical MDS in 3-D, as on the site. Prints a table and writes the numbers as JSON.

Usage: .venv/bin/python score_layouts.py <raw folder> <out>   (out ending in .js is written as the module
src/core/layoutScores.js, which the homepage table reads; otherwise plain JSON)
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from dist_blocks import load_matrix
from layouts import classical

MAPS = [('vert', 'vertebrata', 4322, 'Vertebrata'), ('ima', 'ins_mam_amphi', 2171, 'Insects, mammals and amphibians'),
        ('mam', 'mammals', 872, 'Mammalia'), ('pri', 'primates', 148, 'Primates')]
METHODS = ['default', 'tsne', 'smacof', 'umap', 'pacmap', 'sammon', 'hyperbolic']


def euclidean(x):
    sq = (x * x).sum(1)
    return np.sqrt(np.maximum(sq[:, None] + sq[None, :] - 2 * x @ x.T, 0))


def hyperbolic(v):
    x0 = np.sqrt(1 + (v * v).sum(1))
    return np.arccosh(np.maximum(x0[:, None] * x0[None, :] - v @ v.T, 1.0))


def score(d, screen, a, b, true_nn):
    n = len(d)
    k = true_nn.shape[1]
    masked = screen.copy()
    np.fill_diagonal(masked, np.inf)
    near = np.argpartition(masked, k, axis=1)[:, :k]
    kept = float(np.mean([len(set(near[i]) & set(true_nn[i])) / k for i in range(n)]))
    s, t = screen[a, b], d[a, b]
    rank = float(spearmanr(s, t).statistic)
    scale = (s * t).sum() / (s ** 2).sum()
    stress = float(np.sqrt(((scale * s - t) ** 2).sum() / (t ** 2).sum()))
    return {'kept': round(kept, 3), 'rank': round(rank, 3), 'stress': round(stress, 3)}


if __name__ == '__main__':
    raw, out = Path(sys.argv[1]), Path(sys.argv[2])
    results = {}
    for tag, folder, size, title in MAPS:
        d = load_matrix(f'../dists/{folder}', size).astype(np.float64)
        rng = np.random.default_rng(0)
        a, b = rng.integers(0, size, 400000), rng.integers(0, size, 400000)
        keep = a != b
        a, b = a[keep], b[keep]
        masked = d.copy()
        np.fill_diagonal(masked, np.inf)
        true_nn = np.argsort(masked, axis=1)[:, :10]
        for method in METHODS:
            if method == 'default':
                screen = euclidean(classical(d, 3))
            else:
                data = json.loads((raw / f'{tag}-{method}.json').read_text())
                screen = hyperbolic(np.array(data['v'])) if method == 'hyperbolic' else euclidean(np.array(data['coords']))
            results.setdefault(method, {})[tag] = score(d, screen, a, b, true_nn)
            print(title, method, results[method][tag], flush=True)
    labels = {'default': 'Default (classical MDS)', 'tsne': 't-SNE', 'smacof': 'SMACOF', 'umap': 'UMAP',
              'pacmap': 'PaCMAP', 'sammon': 'Sammon', 'hyperbolic': 'Hyperbolic'}
    table = {'maps': [{'tag': t, 'title': title, 'points': size} for t, _, size, title in MAPS],
             'methods': [{'key': m, 'label': labels[m]} for m in METHODS], 'scores': results}
    if out.suffix == '.js':
        out.write_text('// Written by pipeline/score_layouts.py: how well each layout follows the distance matrix.\n'
                       f'export const LAYOUT_SCORES = {json.dumps(table, indent=4)};\n')
    else:
        out.write_text(json.dumps(table, indent=1))

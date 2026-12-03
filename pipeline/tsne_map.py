#!/usr/bin/env python3
"""t-SNE of a published distance matrix into 3 dimensions (an experiment; no MDS).

Reads the text blocks of dists/<folder> (the same files the viewer reads), runs
t-SNE on the whole matrix, and writes the raw coordinates as JSON. The map
itself is made from them by scripts/layout-map.mjs.

Needs scikit-learn (pip install scikit-learn; not in requirements.txt).
t-SNE keeps each point's nearest neighbours close. It does not keep distances,
cluster sizes or the gaps between clusters, and the picture depends on the
random start and the perplexity.

Usage: .venv/bin/python tsne_map.py <dists folder> <points> <out.json> [perplexity] [seed]
"""
import json
import sys
from pathlib import Path

import numpy as np
from sklearn.manifold import TSNE

from dist_blocks import load_matrix

folder, size, out = sys.argv[1], int(sys.argv[2]), Path(sys.argv[3])
perplexity = float(sys.argv[4]) if len(sys.argv) > 4 else 30.0
seed = int(sys.argv[5]) if len(sys.argv) > 5 else 0

matrix = load_matrix(folder, size)
print('matrix', matrix.shape, 'range', float(matrix.min()), float(matrix.max()), 'symmetric', bool(np.allclose(matrix, matrix.T)))

tsne = TSNE(n_components=3, metric='precomputed', init='random', perplexity=perplexity, random_state=seed)
coords = tsne.fit_transform(matrix)
print('KL divergence', tsne.kl_divergence_, 'iterations', tsne.n_iter_)
for axis in range(3):
    print(f'axis {axis + 1}: min {coords[:, axis].min():.2f}  max {coords[:, axis].max():.2f}')
out.write_text(json.dumps({'perplexity': perplexity, 'seed': seed, 'coords': coords.tolist()}))

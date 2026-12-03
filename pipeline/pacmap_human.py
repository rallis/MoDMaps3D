#!/usr/bin/env python3
"""PaCMAP layout of a human map from its full distance matrix (an experiment).

The human maps have no published matrix (their distances are computed from k-mer differences), so the matrix
of the map's points is computed here, every pair, with the same code as step 5, from the k-mer signatures of the
master human run (work/human-all). Needs that run's signatures.bin (4 GB) and about 3 bytes x N x N of memory
for N points: fine for 8,000, not for 63,000 (16 GB).

Writes the raw coordinates in the order of the map's points ("order": "points"); scripts/layout-map.mjs makes the map.
Also prints how well PaCMAP and the map's own MDS (first 3 dimensions) follow the matrix.

Usage: .venv/bin/python pacmap_human.py <map json> <out.json> [work folder of the human run]
"""
import json
import sys
from pathlib import Path

import numpy as np

from layouts import classical, pacmap_layout
from score_layouts import euclidean, score
from step4_signatures import load
from step5_distances import Distances

map_path, out = Path(sys.argv[1]), Path(sys.argv[2])
work = Path(sys.argv[3]) if len(sys.argv) > 3 else Path('../../MoDMaps3D-data/work/human-all')

points = json.loads(map_path.read_text())['points']
accessions = [p[1][1] for p in points]
data, indptr, k, known = load(work)
row_of = {accession: i for i, accession in enumerate(known)}
missing = [a for a in accessions if a not in row_of]
if missing:
    raise SystemExit(f'{len(missing)} accessions are not in {work}, e.g. {missing[0]}')
rows = [row_of[a] for a in accessions]
pieces = [np.asarray(data[indptr[r]:indptr[r + 1]]) for r in rows]
sub_indptr = np.concatenate([[0], np.cumsum([len(piece) for piece in pieces])])
engine = Distances(np.concatenate(pieces), sub_indptr, k)
n = engine.n
print('sequences', n, flush=True)

d = np.zeros((n, n), dtype=np.float32)
for start in range(0, n, 250):
    which = np.arange(start, min(start + 250, n))
    d[which] = engine.rows(which)
d = np.minimum(d, d.T)  # the two halves agree; this only removes rounding
np.fill_diagonal(d, 0)
d = d.astype(np.float64)
print('matrix ready', flush=True)

coords = pacmap_layout(d)

rng = np.random.default_rng(0)
a, b = rng.integers(0, n, 400000), rng.integers(0, n, 400000)
keep = a != b
a, b = a[keep], b[keep]
masked = d.copy()
np.fill_diagonal(masked, np.inf)
true_nn = np.argpartition(masked, 10, axis=1)[:, :10]
own = np.array([p[0][:3] for p in points])
print('map MDS (first 3 dims)', score(d, euclidean(own), a, b, true_nn))
print('PaCMAP                ', score(d, euclidean(coords), a, b, true_nn))
out.write_text(json.dumps({'order': 'points', 'coords': coords.tolist()}))

#!/usr/bin/env python3
"""Distance blocks for a published map that never had them (the haplogroup maps).

    .venv/bin/python matrix_for_published.py haplogroups

Writes dists/local/<name>/, which git ignores. Rows follow the map's Index label,
so the existing map can measure and "build a map from these". The matrix is
checked by redoing MDS and comparing with the published coordinates.
"""
import argparse

import numpy as np

from common import REPO, base_accession, read_json
from step2_fetch import cached
from step4_signatures import signature
from step5_distances import Distances
from step6_mds import full_mds
from step7_export import write_blocks

K = 9


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("name", help="a name in maps/json")
    args = p.parse_args()
    data = read_json(REPO / "maps" / "json" / f"{args.name}.json")
    acc, index = data["labels"].index("Acc"), data["labels"].index("Index")
    base = min(int(labels[index]) for _, labels in data["points"])
    by_row = {int(labels[index]) - base: (base_accession(labels[acc]), coords) for coords, labels in data["points"]}
    if sorted(by_row) != list(range(len(data["points"]))):
        raise SystemExit("the Index labels are not matrix rows")
    accessions = [by_row[row][0] for row in range(len(by_row))]

    have = cached()
    todo = [a for a in accessions if a not in have]
    if todo:
        raise SystemExit(f"{len(todo):,} sequences are not downloaded yet: run step1_accessions.py and step2_fetch.py first")

    signatures = [signature(have[a]["sequence"], K) for a in accessions]
    engine = Distances(np.concatenate(signatures), np.cumsum([0] + [len(s) for s in signatures]), K)
    n = len(accessions)
    distances = np.zeros((n, n), dtype=np.float32)
    for start in range(0, n, 500):
        distances[start:start + 500] = engine.rows(np.arange(start, min(n, start + 500)))
        print(f"  distances {min(n, start + 500):,} of {n:,} ({100 * min(n, start + 500) / n:.0f}%)", flush=True)

    points, _ = full_mds(distances)
    published = np.array([by_row[row][1] for row in range(n)])
    matches = [abs(np.corrcoef(points[:, axis], published[:, axis])[0, 1]) for axis in range(5)]
    print("correlation with the published coordinates:", " ".join(f"{r:.5f}" for r in matches))
    if min(matches) < 0.999:
        raise SystemExit("the matrix does not reproduce the published map: not written")

    folder = REPO / "dists" / "local" / args.name
    write_blocks(distances, folder)
    print(f"{len(list(folder.glob('*.txt'))):,} files -> {folder}")


if __name__ == "__main__":
    main()

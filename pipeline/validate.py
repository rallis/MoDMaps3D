#!/usr/bin/env python3
"""Check a run.

1. A random sample of distances against the plain set formula.
2. --published NAME: against a published map (coordinates, matched by accession;
   an axis may be mirrored) and, if it has them, its published distances.
"""
import numpy as np

from common import REPO, parser, read_json, run_dir

DISTS = {"primates": "primates", "mammals": "mammals", "amphibians": "amphibians", "fungi": "fungi",
         "plants": "plants", "insects": "insects", "vertebrata": "vertebrata"}


def check_sample(directory, samples=300):
    stored = np.load(directory / "signatures.npz")
    data, indptr = stored["data"], stored["indptr"]
    distances = np.load(directory / "distances.npy", mmap_mode="r")
    landmarks = np.load(directory / "landmarks.npy")
    rng = np.random.default_rng(0)
    worst = 0.0
    for _ in range(samples):
        row = int(rng.integers(distances.shape[0]))
        j = int(rng.integers(distances.shape[1]))
        i = int(landmarks[row]) if len(landmarks) else row
        a, b = set(data[indptr[i]:indptr[i + 1]].tolist()), set(data[indptr[j]:indptr[j + 1]].tolist())
        expected = 1 - len(a & b) / len(a | b)
        worst = max(worst, abs(expected - float(distances[row, j])))
    print(f"{samples} random distances against the set formula: largest difference {worst:.1e}")
    return worst


def published_map(name):
    data = read_json(REPO / "maps" / "json" / f"{name}.json")
    acc, index = data["labels"].index("Acc"), data["labels"].index("Index")
    return {labels[acc].split(".")[0]: (coords, int(labels[index])) for coords, labels in data["points"]}


def published_distance(folder, row_a, row_b, size):
    low, high = sorted((row_a, row_b))
    r0, c0 = (low - 1) // 100 * 100 + 1, (high - 1) // 100 * 100 + 1
    width = min(100, size - c0 + 1)
    path = REPO / "dists" / folder / f"dSubMat_{r0}_{r0 + 99}_{c0}_{c0 + 99}.txt"
    return float(path.read_text().split()[width * (low - r0) + high - c0].replace("*^", "e"))


def compare(directory, name):
    published = published_map(name)
    stored = np.load(directory / "signatures.npz")
    accessions = [str(a) for a in stored["accessions"]]
    shared = [i for i, a in enumerate(accessions) if a in published]
    print(f"{len(shared):,} of {len(accessions):,} sequences are in the published map ({len(published):,} points)")
    points = np.load(directory / "points.npy")
    ours = points[shared]
    theirs = np.array([published[accessions[i]][0] for i in shared])
    for axis in range(5):
        r = np.corrcoef(ours[:, axis], theirs[:, axis])[0, 1]
        print(f"  axis {axis + 1}: correlation {abs(r):.5f}{' (mirrored)' if r < 0 else ''}")

    folder = DISTS.get(name)
    if folder and not len(np.load(directory / "landmarks.npy")) and (REPO / "dists" / folder).is_dir():
        distances = np.load(directory / "distances.npy", mmap_mode="r")
        base = min(row for _, row in published.values())
        rng = np.random.default_rng(1)
        differences = []
        for _ in range(500):
            i, j = rng.choice(shared, 2, replace=False)
            rows = [published[accessions[x]][1] - base + 1 for x in (i, j)]
            differences.append(abs(published_distance(folder, *rows, len(published)) - float(distances[i, j])))
        differences = np.array(differences)
        print(f"  500 distances against dists/{folder}: median difference {np.median(differences):.1e}, "
              f"largest {differences.max():.1e}, identical to 6 decimals: {np.mean(differences < 1e-6):.0%}")


def main():
    p = parser(__doc__)
    p.add_argument("--published", help="a name in maps/json, e.g. haplogroups-african or primates")
    args = p.parse_args()
    directory = run_dir(args.run)
    check_sample(directory)
    if args.published:
        compare(directory, args.published)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Step 6: classical MDS into 5 dimensions, each scaled to -1..1.

The same mathematics as the web app and the 2020 code. With landmarks
(de Silva and Tenenbaum), MDS runs on the landmarks and the other points are
placed from their distances to them: an approximation.
"""
import time

import numpy as np
import scipy.linalg
import scipy.sparse.linalg

from common import parser, run_dir

DIMENSIONS = 5
# Above this many points the matrix stays on disk and is read in blocks.
IN_MEMORY = 30000
BLOCK = 2000


def centred(squared):
    """-1/2 J D^2 J"""
    means = squared.mean(axis=0)
    return -0.5 * (squared - means[None, :] - means[:, None] + means.mean())


def largest(squared):
    """The 5 largest eigenpairs of the centred matrix, largest first."""
    n = len(squared)
    if n <= 6000:
        values, vectors = scipy.linalg.eigh(centred(squared.astype(np.float64)), subset_by_index=[n - DIMENSIONS, n - 1])
    else:
        # Without building the centred matrix: only products with it are needed.
        def product(v):
            v = np.ravel(v)
            w = squared @ (v - v.mean()).astype(squared.dtype)
            w = w.astype(np.float64)
            return -0.5 * (w - w.mean())

        operator = scipy.sparse.linalg.LinearOperator((n, n), matvec=product, dtype=np.float64)
        values, vectors = scipy.sparse.linalg.eigsh(operator, k=DIMENSIONS, which="LA", tol=1e-8)
    order = np.argsort(values)[::-1]
    return values[order], vectors[:, order]


def largest_on_disk(distances):
    """largest(distances ** 2) for a matrix that does not fit in memory."""
    n = len(distances)
    rounds = [0]

    def product(v):
        v = np.ravel(v)
        v = (v - v.mean()).astype(np.float32)
        w = np.empty(n, dtype=np.float64)
        for start in range(0, n, BLOCK):
            block = np.array(distances[start:start + BLOCK], dtype=np.float32)
            block *= block
            w[start:start + len(block)] = block @ v
        rounds[0] += 1
        print(f"  pass {rounds[0]} over the matrix", flush=True)
        return -0.5 * (w - w.mean())

    operator = scipy.sparse.linalg.LinearOperator((n, n), matvec=product, dtype=np.float64)
    values, vectors = scipy.sparse.linalg.eigsh(operator, k=DIMENSIONS, which="LA", tol=1e-8)
    order = np.argsort(values)[::-1]
    return values[order], vectors[:, order]


def scale(points):
    low, high = points.min(axis=0), points.max(axis=0)
    return (2 * points - low - high) / np.where(high > low, high - low, 1)


def full_mds(distances):
    if len(distances) > IN_MEMORY:
        values, vectors = largest_on_disk(distances)
    else:
        values, vectors = largest(np.square(np.asarray(distances)))
    if values[-1] <= 0:
        raise ValueError("fewer than 5 positive eigenvalues")
    return scale(vectors * np.sqrt(values)), values


def landmark_mds(rows, landmarks):
    """rows: distances from each landmark to every point, shape (L, n)."""
    among = np.square(rows[:, landmarks].astype(np.float64))
    values, vectors = largest(among)
    means = among.mean(axis=1)
    weights = vectors / np.sqrt(values)
    # A few thousand points at a time: all at once needs several gigabytes.
    points = np.zeros((rows.shape[1], len(values)))
    for start in range(0, rows.shape[1], 5000):
        part = np.square(rows[:, start:start + 5000].astype(np.float64))
        points[start:start + 5000] = -0.5 * (part - means[:, None]).T @ weights
    return scale(points), values


def main():
    args = parser(__doc__).parse_args()
    directory = run_dir(args.run)
    distances = np.load(directory / "distances.npy", mmap_mode="r")
    landmarks = np.load(directory / "landmarks.npy")
    started = time.time()
    points, values = landmark_mds(distances, landmarks) if len(landmarks) else full_mds(distances)
    np.save(directory / "points.npy", points)
    print("eigenvalues:", " ".join(f"{v:.4g}" for v in values))
    print(f"{len(points):,} points in {time.time() - started:.0f} s -> {directory / 'points.npy'}")


if __name__ == "__main__":
    main()

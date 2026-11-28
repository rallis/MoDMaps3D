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


def scale(points):
    low, high = points.min(axis=0), points.max(axis=0)
    return (2 * points - low - high) / np.where(high > low, high - low, 1)


def full_mds(distances):
    values, vectors = largest(np.square(distances))
    if values[-1] <= 0:
        raise ValueError("fewer than 5 positive eigenvalues")
    return scale(vectors * np.sqrt(values)), values


def landmark_mds(rows, landmarks):
    """rows: distances from each landmark to every point, shape (L, n)."""
    squared = np.square(rows.astype(np.float64))
    among = squared[:, landmarks]
    values, vectors = largest(among)
    means = among.mean(axis=1)
    points = -0.5 * (squared - means[:, None]).T @ (vectors / np.sqrt(values))
    return scale(points), values


def main():
    args = parser(__doc__).parse_args()
    directory = run_dir(args.run)
    distances = np.load(directory / "distances.npy")
    landmarks = np.load(directory / "landmarks.npy")
    started = time.time()
    points, values = landmark_mds(distances, landmarks) if len(landmarks) else full_mds(distances)
    np.save(directory / "points.npy", points)
    print("eigenvalues:", " ".join(f"{v:.4g}" for v in values))
    print(f"{len(points):,} points in {time.time() - started:.0f} s -> {directory / 'points.npy'}")


if __name__ == "__main__":
    main()

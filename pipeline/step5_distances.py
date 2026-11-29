#!/usr/bin/env python3
"""Step 5: AID distances, 1 - shared k-mers / all k-mers.

Sequences of one species share almost every k-mer, so each one is stored as its
difference from the majority. That gives the same numbers far faster:
    union = (|A| + |B| + |A xor B|) / 2,   distance = |A xor B| / union

Full N x N matrix by default. With --landmarks L only L x N is computed, for
maps too large for the full one (step 6 then approximates).
"""
import time

import numpy as np
import scipy.sparse as sparse

from common import parser, run_dir
from step4_signatures import load

# The full matrix needs 4 bytes per pair, in memory during step 6.
FULL_LIMIT = 40000


class Distances:
    """Rows of the distance matrix, from signatures given as CSR-like arrays."""

    def __init__(self, data, indptr, k):
        n = len(indptr) - 1
        counts = np.zeros(4 ** k, dtype=np.int64)
        for start in range(0, len(data), 20_000_000):  # in pieces, to spare memory
            counts += np.bincount(data[start:start + 20_000_000], minlength=4 ** k)
        reference = np.flatnonzero(counts > n / 2)
        rows = [np.setxor1d(data[indptr[i]:indptr[i + 1]], reference, assume_unique=True) for i in range(n)]
        lengths = np.array([len(r) for r in rows])
        self.difference = sparse.csr_matrix(
            (np.ones(lengths.sum(), dtype=np.int32), np.concatenate(rows), np.concatenate([[0], np.cumsum(lengths)])),
            shape=(n, 4 ** k))
        self.transposed = self.difference.T.tocsr()
        self.from_reference = lengths.astype(np.int64)
        self.sizes = np.diff(indptr).astype(np.int64)
        self.n = n

    def rows(self, which):
        """float32 array of shape (len(which), n)."""
        shared = (self.difference[which] @ self.transposed).toarray()
        xor = self.from_reference[which, None] + self.from_reference[None, :] - 2 * shared
        union = (self.sizes[which, None] + self.sizes[None, :] + xor) // 2
        return (xor / np.maximum(union, 1)).astype(np.float32)


def choose_landmarks(n, count, seed=1):
    return np.sort(np.random.default_rng(seed).choice(n, size=min(count, n), replace=False))


def main():
    p = parser(__doc__)
    p.add_argument("--landmarks", type=int, help="approximate with this many reference sequences, e.g. 5000")
    p.add_argument("--block", type=int, default=250)
    args = p.parse_args()
    directory = run_dir(args.run)
    data, indptr, k, _ = load(directory)
    engine = Distances(data, indptr, k)
    n = engine.n
    if not args.landmarks and n > FULL_LIMIT:
        raise SystemExit(f"{n:,} sequences is too many for a full matrix: use --landmarks 5000")
    which = choose_landmarks(n, args.landmarks) if args.landmarks else np.arange(n)
    print(f"{len(which):,} x {n:,} distances, {len(which) * n * 4 / 1e9:.1f} GB")
    out = np.lib.format.open_memmap(directory / "distances.npy", mode="w+", dtype=np.float32, shape=(len(which), n))
    started = time.time()
    for start in range(0, len(which), args.block):
        part = which[start:start + args.block]
        out[start:start + len(part)] = engine.rows(part)
        done = start + len(part)
        print(f"  {done:,} / {len(which):,}  (about {(len(which) - done) * (time.time() - started) / done / 60:.0f} min left)", flush=True)
    out.flush()
    np.save(directory / "landmarks.npy", which if args.landmarks else np.empty(0, dtype=int))
    print(f"-> {directory / 'distances.npy'}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Step 8: distances as k-mer differences, for sequences of one species.

    .venv/bin/python step8_differences.py human-all human-mtdna-2026

Writes dists/<name>/. Instead of a matrix, which grows with the square of the
number of sequences, it keeps what each sequence's k-mers have that a typical
sequence lacks, and the reverse. The website computes any distance from that, and
gets the same value as from the full signatures. Needs step 4's signatures.

Files (each .bin is gzip data):
  index.json      k, how many sequences, sequences per part
  accessions.bin  one accession per line; the line number is the sequence's row
  reference.bin   the k-mers most sequences have
  part-NNNNN.bin  for each sequence: how many k-mers are removed and added, then both lists
Lists are sorted k-mer numbers, stored as the steps between them in 7-bit groups.
"""
import gzip
import json

import numpy as np

from common import REPO, parser, run_dir
from step4_signatures import load

BLOCK = 500
# Above this many differences, as a share of the reference, there is nothing to gain.
TOO_VARIED = 0.5


def varints(numbers):
    """Unsigned numbers in 7-bit groups, lowest first; the high bit means more follow."""
    out = bytearray()
    for number in numbers:
        number = int(number)
        while number >= 128:
            out.append(number & 127 | 128)
            number >>= 7
        out.append(number)
    return bytes(out)


def steps(codes):
    """A sorted list as its first number and the steps from each to the next."""
    return np.diff(codes, prepend=0)


def reference_of(data, indptr, k):
    """The k-mers that more than half of the sequences have."""
    counts = np.zeros(4 ** k, dtype=np.int64)
    for start in range(0, len(data), 20_000_000):
        counts += np.bincount(data[start:start + 20_000_000], minlength=4 ** k)
    return np.flatnonzero(counts > (len(indptr) - 1) / 2).astype(np.int32)


def difference(own, reference):
    """(removed, added): the reference's k-mers it lacks, and those it has beyond them."""
    return (np.setdiff1d(reference, own, assume_unique=True),
            np.setdiff1d(own, reference, assume_unique=True))


def encode(removed, added):
    return varints([len(removed), len(added)]) + varints(steps(removed)) + varints(steps(added))


def write(path, content):
    path.write_bytes(gzip.compress(content, 9, mtime=0))  # the same input gives the same file


def main():
    p = parser(__doc__)
    p.add_argument("name", help="folder to write under dists/")
    args = p.parse_args()
    data, indptr, k, accessions = load(run_dir(args.run))
    count = len(accessions)
    reference = reference_of(data, indptr, k)
    print(f"{count:,} sequences, {len(reference):,} k-mers in the typical one")

    folder = REPO / "dists" / args.name
    parts, total = [], 0
    for start in range(0, count, BLOCK):
        content = bytearray()
        for i in range(start, min(count, start + BLOCK)):
            removed, added = difference(np.asarray(data[indptr[i]:indptr[i + 1]]), reference)
            total += len(removed) + len(added)
            content += encode(removed, added)
        parts.append(bytes(content))
        done = min(count, start + BLOCK)
        if done % 5000 == 0 or done == count:
            print(f"  {done:,} / {count:,} ({100 * done / count:.0f}%)", flush=True)
        share = total / done / max(1, len(reference))
        if share > TOO_VARIED:
            raise SystemExit(f"the sequences differ too much ({share:.0%} of the typical one, on average): "
                             "differences would not be smaller than a matrix. Keep a matrix for this set.")

    folder.mkdir(parents=True, exist_ok=True)
    for number, content in enumerate(parts):
        write(folder / f"part-{number:05}.bin", content)
    write(folder / "reference.bin", varints(steps(reference)))
    write(folder / "accessions.bin", ("\n".join(accessions) + "\n").encode())
    (folder / "index.json").write_text(json.dumps(
        {"format": "kmer-differences", "version": 1, "k": k, "count": count, "block": BLOCK,
         "reference": len(reference)}) + "\n")
    size = sum(f.stat().st_size for f in folder.iterdir())
    print(f"{len(parts):,} parts, {size / 1e6:.1f} MB, {total / count:,.0f} differences per sequence -> {folder}")


if __name__ == "__main__":
    main()

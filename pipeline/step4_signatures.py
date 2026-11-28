#!/usr/bin/env python3
"""Step 4: which k-mers occur in each sequence (the same rule as the web app).

--images also writes a CGR image per sequence (needs Pillow; not needed for the map).
"""
import numpy as np

from common import parser, read_json, run_dir
from step2_fetch import cached

CODE = np.full(256, -1, dtype=np.int8)
for value, base in enumerate("ACGT"):
    CODE[ord(base)] = value


def kmers(sequence, k):
    """Every k-mer of the sequence as a number, after removing unknown bases."""
    codes = CODE[np.frombuffer(sequence.upper().encode(), dtype=np.uint8)]
    codes = codes[codes >= 0].astype(np.int32)
    if len(codes) < k:
        return np.empty(0, dtype=np.int32)
    out = np.zeros(len(codes) - k + 1, dtype=np.int32)
    for offset in range(k):
        out = out * 4 + codes[offset:offset + len(out)]
    return out


def signature(sequence, k):
    """Sorted, distinct k-mer numbers."""
    return np.unique(kmers(sequence, k))


def cgr_image(sequence, k, path):
    """Chaos game representation: darker means the k-mer is more frequent."""
    from PIL import Image

    counts = np.bincount(kmers(sequence, k), minlength=4 ** k)
    index = np.flatnonzero(counts)
    x = np.zeros(len(index), dtype=np.int64)
    y = np.zeros(len(index), dtype=np.int64)
    # Corners: A bottom left, C top left, G top right, T bottom right.
    corner_x = np.array([0, 0, 1, 1])
    corner_y = np.array([1, 0, 0, 1])
    for position in range(k):
        base = (index >> (2 * (k - 1 - position))) & 3
        x += corner_x[base] << position
        y += corner_y[base] << position
    image = np.full((2 ** k, 2 ** k), 255, dtype=np.uint8)
    image[y, x] = (255 - 255 * np.minimum(1.0, counts[index] / np.percentile(counts[index], 99))).astype(np.uint8)
    Image.fromarray(image).save(path)


def main():
    p = parser(__doc__)
    p.add_argument("-k", type=int, default=9)
    p.add_argument("--images", action="store_true")
    args = p.parse_args()
    directory = run_dir(args.run)
    have = cached()
    accessions = [a for g in read_json(directory / "selected.json")["groups"] for a in g["accessions"]]
    signatures = []
    if args.images:
        (directory / "fcgrs").mkdir(exist_ok=True)
    for i, accession in enumerate(accessions):
        sequence = have[accession]["sequence"]
        signatures.append(signature(sequence, args.k))
        if args.images:
            cgr_image(sequence, args.k, directory / "fcgrs" / f"{accession}.png")
        if (i + 1) % 5000 == 0:
            print(f"  {i + 1:,} / {len(accessions):,}", flush=True)
    np.savez(directory / "signatures.npz", k=args.k, accessions=np.array(accessions),
             data=np.concatenate(signatures), indptr=np.cumsum([0] + [len(s) for s in signatures]))
    print(f"{len(accessions):,} signatures (k={args.k}) -> {directory / 'signatures.npz'}")


if __name__ == "__main__":
    main()

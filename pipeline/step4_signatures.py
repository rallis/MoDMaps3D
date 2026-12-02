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


def reverse_complement(sequence):
    """The other DNA strand, read in its own direction."""
    return sequence.upper()[::-1].translate(str.maketrans("ACGT", "TGCA"))


def signature(sequence, k):
    """Sorted, distinct k-mer numbers."""
    return np.unique(kmers(sequence, k))


def cgr_image(sequence, k, path):
    """Chaos game representation, as published: black where the k-mer occurs (1-bit PNG)."""
    from PIL import Image

    index = np.unique(kmers(sequence, k))
    x = np.zeros(len(index), dtype=np.int64)
    y = np.zeros(len(index), dtype=np.int64)
    # Corners: A bottom left, C top left, G top right, T bottom right.
    corner_x = np.array([0, 0, 1, 1])
    corner_y = np.array([1, 0, 0, 1])
    for position in range(k):
        base = (index >> (2 * (k - 1 - position))) & 3
        x += corner_x[base] << position
        y += corner_y[base] << position
    white = np.ones((2 ** k, 2 ** k), dtype=bool)
    white[y, x] = False
    Image.fromarray(white).save(path, optimize=True)


def main():
    p = parser(__doc__)
    p.add_argument("-k", type=int, default=9)
    p.add_argument("--images", action="store_true")
    args = p.parse_args()
    directory = run_dir(args.run)
    have = cached()
    selected = read_json(directory / "selected.json")
    accessions = [a for g in selected["groups"] for a in g["accessions"]]
    flipped = set(selected.get("flipped", []))  # see step3 --one-species
    if args.images:
        (directory / "fcgrs").mkdir(exist_ok=True)
    # Written as they are made: several gigabytes for tens of thousands of sequences.
    lengths = []
    with open(directory / "signatures.bin", "wb") as out:
        for i, accession in enumerate(accessions):
            sequence = have[accession]["sequence"]
            if accession in flipped:
                sequence = reverse_complement(sequence)
            found = signature(sequence, args.k).astype(np.int32)
            found.tofile(out)
            lengths.append(len(found))
            if args.images:
                cgr_image(sequence, args.k, directory / "fcgrs" / f"{accession}.png")
            if (i + 1) % 5000 == 0:
                print(f"  {i + 1:,} / {len(accessions):,} ({100 * (i + 1) / len(accessions):.0f}%)", flush=True)
    np.savez(directory / "signatures.npz", k=args.k, accessions=np.array(accessions), indptr=np.cumsum([0] + lengths))
    print(f"{len(accessions):,} signatures (k={args.k}) -> {directory / 'signatures.bin'}")


def load(directory):
    """(data, indptr, k, accessions). The data stays on disk and is read as needed."""
    stored = np.load(directory / "signatures.npz")
    if "data" in stored:  # runs made before signatures.bin
        data = stored["data"]
    else:
        data = np.memmap(directory / "signatures.bin", dtype=np.int32, mode="r")
    return data, stored["indptr"], int(stored["k"]), [str(a) for a in stored["accessions"]]


if __name__ == "__main__":
    main()

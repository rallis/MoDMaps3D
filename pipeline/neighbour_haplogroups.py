#!/usr/bin/env python3
"""How often does a sequence's nearest neighbour by k-mer distance carry its haplogroup?

Every sequence that Haplogrep labelled with enough quality takes the haplogroup of
its nearest neighbours among the others (never its own), which is then compared
with Haplogrep's call. Needs classify_haplogroups.py and step4_signatures.py.

    .venv/bin/python neighbour_haplogroups.py human-all

Writes work/<run>/neighbours.tsv. --sample N tries N sequences first.
"""
import collections
import csv
import time

import numpy as np

from classify_haplogroups import agreement, core, major
from common import base_accession, parser, run_dir
from step4_signatures import load
from step5_distances import Distances

NEAREST = 5  # neighbours that vote
KINDS = [("same", "identical"), ("Haplogrep is more detailed", "Haplogrep more detailed"),
         ("submitter is more detailed", "neighbour more detailed"), ("same major branch", "differ, same main branch"),
         ("different major branch", "differ in main branch")]


def vote(names):
    """The most common name; between equals, that of the closer neighbour (names are nearest first)."""
    counts = collections.Counter(names)
    return max(names, key=lambda n: counts[n])


def nearest(distances, own, count):
    """Positions of the `count` smallest distances, closest first, leaving out `own`."""
    distances = distances.copy()
    distances[own] = np.inf
    part = np.argpartition(distances, count)[:count]
    return part[np.lexsort((part, distances[part]))]


def table(title, pairs):
    """pairs: (neighbour's name, Haplogrep's name)."""
    counts = collections.Counter(agreement(found, called) for found, called in pairs)
    print(f"\n{title} ({len(pairs):,} sequences)")
    for kind, label in KINDS:
        print(f"  {counts[kind]:>7,}  {100 * counts[kind] / max(1, len(pairs)):5.1f}%  {label}")
    branch = sum(major(found) == major(called) for found, called in pairs)
    print(f"  {branch:>7,}  {100 * branch / max(1, len(pairs)):5.1f}%  in the same main branch, all told")


def main():
    p = parser(__doc__)
    p.add_argument("--quality", type=float, default=0.8, help="lowest Haplogrep quality used (default 0.8)")
    p.add_argument("--sample", type=int, help="compare only this many sequences, chosen at random")
    p.add_argument("--block", type=int, default=250)
    args = p.parse_args()
    directory = run_dir(args.run)
    data, indptr, k, accessions = load(directory)
    with open(directory / "haplogroups.tsv", newline="") as f:
        calls = {base_accession(r["accession"]): r for r in csv.DictReader(f, delimiter="\t")}

    used, names = [], []
    for i, accession in enumerate(accessions):
        call = calls.get(base_accession(accession))
        if call and call["haplogroup"] and major(call["haplogroup"]) and float(call["quality"]) >= args.quality:
            used.append(i)
            names.append(call["haplogroup"])
    print(f"{len(used):,} of {len(accessions):,} sequences have quality {args.quality} or better", flush=True)

    # Only the labelled sequences: they are both the questions and the possible neighbours.
    sizes = np.diff(indptr)[used]
    subset = np.concatenate([data[indptr[i]:indptr[i + 1]] for i in used])
    engine = Distances(subset, np.concatenate([[0], np.cumsum(sizes)]), k)
    del subset

    which = np.arange(len(used))
    if args.sample:
        which = np.sort(np.random.default_rng(1).choice(len(used), size=args.sample, replace=False))
    members = collections.Counter(core(n) for n in names)
    rows = []
    started = time.time()
    for start in range(0, len(which), args.block):
        part = which[start:start + args.block]
        for own, distances in zip(part, engine.rows(part)):
            close = nearest(distances, own, NEAREST)
            rows.append({"accession": accessions[used[own]], "haplogrep": names[own], "nearest": names[close[0]],
                         "voted": vote([names[i] for i in close]), "distance": f"{distances[close[0]]:.6f}",
                         "alone": int(members[core(names[own])] == 1)})
        done = start + len(part)
        print(f"  {done:,} / {len(which):,}  (about {(len(which) - done) * (time.time() - started) / done / 60:.0f} min left)",
              flush=True)

    suffix = "-sample" if args.sample else ""
    with open(directory / f"neighbours{suffix}.tsv", "w", newline="") as f:
        writer = csv.DictWriter(f, rows[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    table("Nearest neighbour", [(r["nearest"], r["haplogrep"]) for r in rows])
    table(f"Vote of the {NEAREST} nearest", [(r["voted"], r["haplogrep"]) for r in rows])
    # Copies (often one study's relatives) make agreement easy: leave them out too.
    apart = [r for r in rows if float(r["distance"]) > 0]
    table("Nearest neighbour, without sequences that have an identical twin", [(r["nearest"], r["haplogrep"]) for r in apart])
    print(f"\n{sum(r['alone'] for r in rows):,} sequences are alone in their haplogroup, so cannot come out identical")
    print(f"-> {directory / f'neighbours{suffix}.tsv'}")


if __name__ == "__main__":
    main()

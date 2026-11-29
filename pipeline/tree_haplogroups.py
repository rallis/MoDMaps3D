#!/usr/bin/env python3
"""Does a tree built from our k-mer distances have the branches of PhyloTree 17?

Takes about 600 sequences of different haplogroups, builds a neighbour-joining tree
from their distances and counts how many branches of the published tree (the part
that joins their haplogroups) are in it. Three distances are compared:

    aid        ours, 1 - shared k-mers / all k-mers
    corrected  the same overlap turned into an estimate of changes per base
    mutations  differences from the reference sequence that only one of the two has,
               as listed by Haplogrep, per base (for comparison)

Support: branches are rebuilt with k-mers (or positions of the genome) resampled, and
the whole test is repeated with other sequences. Needs classify_haplogroups.py and
step4_signatures.py.

    .venv/bin/python tree_haplogroups.py human-all

Writes work/<run>/tree/. --replicates 0 --draws 1 for one quick pass.
"""
import collections
import csv
import json
import re
import subprocess
import time
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
import scipy.sparse as sparse

from classify_haplogroups import core, major
from common import base_accession, parser, read_json, run_dir
from get_haplogrep import JAR
from step2_fetch import cached
from step4_signatures import load, reverse_complement

METHODS = ["aid", "corrected", "mutations"]
# Well-known branches, by their PhyloTree names.
NAMED = ["L0", "L2", "L3", "M", "N", "R", "D", "CZ", "C", "Z", "A", "I", "W", "X", "B", "R0", "HV",
         "H", "V", "JT", "J", "T", "U", "K"]
UNKNOWN_ALLOWED = 5  # bases other than ACGT
GENOME = 16569  # positions of the reference sequence (rCRS)


def published_tree():
    """{haplogroup: (parent, number of mutations on the branch leading to it)}."""
    top = ET.fromstring(zipfile.ZipFile(JAR).read("phylotree17.xml"))
    nodes = {}

    def walk(element, parent):
        for child in element.findall("haplogroup"):
            nodes[child.get("name")] = (parent, len(child.findall("details/poly")))
            walk(child, child.get("name"))

    walk(top, None)
    # The file hangs the tree from the reference sequence (inside H): hang it from the human root.
    return rooted_at(nodes, "mt-MRCA")


def rooted_at(nodes, root):
    """The same tree hung from `root`; each branch keeps its number of mutations."""
    path = [root]
    while nodes[path[-1]][0] is not None:
        path.append(nodes[path[-1]][0])
    turned = dict(nodes)
    turned[root] = (None, 0)
    for below, above in zip(path, path[1:]):
        turned[above] = (below, nodes[below][1])
    return turned


def canonical(mask, everyone):
    """One name for both sides of a branch: the side without the first sequence."""
    return mask ^ everyone if mask & 1 else mask


def informative(mask, n):
    return 2 <= bin(mask).count("1") <= n - 2


def published_branches(nodes, names):
    """{split: (haplogroup, mutations)} of the published tree cut down to `names`, one per sequence."""
    n = len(names)
    below = collections.defaultdict(int)
    for i, name in enumerate(names):
        at = name
        while at is not None:
            below[at] |= 1 << i
            at = nodes[at][0]
    found = {}
    for name, mask in below.items():
        split = canonical(mask, (1 << n) - 1)
        if informative(split, n):
            # Branches that separate the same sequences are one branch here: add their mutations.
            first, mutations = found.get(split, (name, 0))
            found[split] = (first, mutations + nodes[name][1])
    return found, below


def neighbour_joining(distances):
    """Saitou and Nei's method. Returns (splits, newick with positions as names)."""
    d = np.array(distances, dtype=np.float64)
    n = len(d)
    np.fill_diagonal(d, 0)
    masks = [1 << i for i in range(n)]
    text = [str(i) for i in range(n)]
    everyone = (1 << n) - 1
    splits = set()
    m = n
    total = d.sum(axis=1)
    while m > 3:
        q = (m - 2) * d[:m, :m] - total[:m, None] - total[None, :m]
        np.fill_diagonal(q, np.inf)
        i, j = divmod(int(np.argmin(q)), m)
        i, j = min(i, j), max(i, j)
        length = d[i, j] / 2 + (total[i] - total[j]) / (2 * (m - 2))
        text[i] = f"({text[i]}:{max(length, 0):.6f},{text[j]}:{max(d[i, j] - length, 0):.6f})"
        masks[i] |= masks[j]
        splits.add(canonical(masks[i], everyone))
        joined = (d[i, :m] + d[j, :m] - d[i, j]) / 2
        total[:m] += joined - d[i, :m] - d[j, :m]
        d[i, :m] = joined
        d[:m, i] = joined
        d[i, i] = 0
        total[i] = joined.sum() - joined[i] - joined[j]
        # The last row and column move into the freed place.
        last = m - 1
        d[j, :m] = d[last, :m]
        d[:m, j] = d[:m, last]
        d[j, j] = 0
        total[j] = total[last]
        masks[j], text[j] = masks[last], text[last]
        m -= 1
    rest = ",".join(f"{text[i]}:0" for i in range(m))
    return {s for s in splits if informative(s, n)}, f"({rest});"


def kmer_table(data, indptr, rows):
    """The chosen rows as (differences from the majority, the majority's k-mers, set sizes).

    Sequences of one species share almost every k-mer, so comparing only where each
    differs from the majority is far faster (as in step5_distances.py).
    """
    parts = [np.asarray(data[indptr[i]:indptr[i + 1]]) for i in rows]
    used, columns = np.unique(np.concatenate(parts), return_inverse=True)
    majority = np.bincount(columns, minlength=len(used)) > len(rows) / 2
    common = np.flatnonzero(majority)
    starts = np.concatenate([[0], np.cumsum([len(p) for p in parts])])
    differ = [np.setxor1d(columns[starts[i]:starts[i + 1]], common, assume_unique=True) for i in range(len(rows))]
    difference = sparse.csr_matrix(
        (np.ones(sum(map(len, differ))), np.concatenate(differ), np.concatenate([[0], np.cumsum([len(d) for d in differ])])),
        shape=(len(rows), len(used)))
    return difference, majority


def kmer_distances(table, k, weights=None):
    """(aid, corrected) matrices; weights counts how often each k-mer was drawn."""
    difference, majority = table
    if weights is None:
        weights = np.ones(len(majority))
    weighted = difference @ sparse.diags(weights)
    shared = (weighted @ difference.T).toarray()
    apart = np.asarray(weighted.sum(axis=1)).ravel()
    # A sequence's set: the majority's k-mers, less the ones it lacks, plus its own others.
    sizes = weights[majority].sum() + difference @ (weights * np.where(majority, -1.0, 1.0))
    differing = apart[:, None] + apart[None, :] - 2 * shared
    union = (sizes[:, None] + sizes[None, :] + differing) / 2
    jaccard = 1 - differing / union
    # Mash (Ondov et al. 2016): changes per base from the share of common k-mers.
    return differing / union, -np.log(2 * jaccard / (1 + jaccard)) / k


def mutations_of(records, work):
    """{accession: its differences from rCRS, as Haplogrep writes them, e.g. {'73G', '249d'}}."""
    work.mkdir(parents=True, exist_ok=True)
    (work / "in.fasta").write_text("".join(f">{r['accession']}\n{r['sequence']}\n" for r in records))
    done = subprocess.run(["java", "-Xmx4g", "-jar", str(JAR), "classify", "--in", "in.fasta", "--format", "fasta",
                           "--phylotree", "17", "--out", "out.txt", "--extend-report"], cwd=work, capture_output=True, text=True)
    if done.returncode:
        raise SystemExit(f"Haplogrep failed:\n{(done.stdout + done.stderr)[-2000:]}")
    with open(work / "out.txt") as f:
        # Insertions ('309.1C') are left out: they are mostly repeats of uncertain length.
        found = {row["SampleID"]: {v for v in row["Input_Sample"].split() if "." not in v}
                 for row in csv.DictReader(f, delimiter="\t")}
    for name in ["in.fasta", "out.txt"]:
        (work / name).unlink(missing_ok=True)
    return found


def mutation_table(sets):
    """(presence sequences x mutations, the genome position of each mutation, counted from 0)."""
    columns = {v: j for j, v in enumerate(sorted(set().union(*sets)))}
    starts = np.concatenate([[0], np.cumsum([len(s) for s in sets])])
    indices = np.array([columns[v] for s in sets for v in sorted(s)], dtype=np.int64)
    positions = np.array([int(re.match(r"\d+", v).group()) - 1 for v in columns])
    return sparse.csr_matrix((np.ones(len(indices)), indices, starts), shape=(len(sets), len(columns))), positions


def mutation_distances(table, weights=None):
    """Mutations only one of the two has, per base; weights counts how often each was drawn."""
    weighted = table if weights is None else table @ sparse.diags(weights)
    shared = (weighted @ table.T).toarray()
    sizes = np.asarray(weighted.sum(axis=1)).ravel()
    return (sizes[:, None] + sizes[None, :] - 2 * shared) / GENOME


def draw(pool, count, rng):
    """About `count` rows, shared evenly between main branches, one per haplogroup."""
    by_branch = collections.defaultdict(list)
    for name in sorted(pool):
        by_branch[major(name)].append(name)
    queues = [list(rng.permutation(names)) for _, names in sorted(by_branch.items())]
    chosen = []
    while len(chosen) < count and any(queues):
        for queue in queues:
            if queue and len(chosen) < count:
                chosen.append(str(queue.pop()))
    return [int(rng.choice(pool[name])) for name in sorted(chosen)], sorted(chosen)


def best_match(split, found, everyone, n):
    """Sequences on the wrong side in the closest branch of our tree."""
    return min((min(bin(split ^ other).count("1"), bin(split ^ other ^ everyone).count("1")) for other in found),
               default=n)


def score(found, reference, below, n):
    everyone = (1 << n) - 1
    named = {}
    for name in NAMED:
        split = canonical(below.get(name, 0), everyone)
        if informative(split, n):
            named[name] = {"found": split in found, "misplaced": best_match(split, found, everyone, n),
                           "size": min(bin(below[name]).count("1"), n - bin(below[name]).count("1"))}
    return {"recovered": [s for s in reference if s in found], "named": named}


def main():
    p = parser(__doc__)
    p.add_argument("--sequences", type=int, default=600)
    p.add_argument("--replicates", type=int, default=200, help="resamplings of k-mers and positions (default 200)")
    p.add_argument("--draws", type=int, default=200, help="sets of sequences tried (default 200)")
    p.add_argument("--quality", type=float, default=0.8, help="lowest Haplogrep quality used (default 0.8)")
    p.add_argument("--seed", type=int, default=1)
    args = p.parse_args()
    directory = run_dir(args.run)
    out = directory / "tree"
    data, indptr, k, accessions = load(directory)
    nodes = published_tree()
    have = cached()
    selected = directory / "selected.json"
    flipped = set(read_json(selected).get("flipped", [])) if selected.exists() else set()
    with open(directory / "haplogroups.tsv", newline="") as f:
        calls = {base_accession(r["accession"]): r for r in csv.DictReader(f, delimiter="\t")}

    def sequence_of(accession):
        sequence = have[base_accession(accession)]["sequence"]
        return reverse_complement(sequence) if accession in flipped else sequence.upper()

    pool = collections.defaultdict(list)
    skipped = set()
    for i, accession in enumerate(accessions):
        call = calls.get(base_accession(accession))
        if not call or not call["haplogroup"] or float(call["quality"]) < args.quality:
            continue
        name = call["haplogroup"] if call["haplogroup"] in nodes else core(call["haplogroup"])
        if name not in nodes or not major(name):
            skipped.add(call["haplogroup"])
            continue
        sequence = sequence_of(accession)
        if len(sequence) - sum(sequence.count(b) for b in "ACGT") <= UNKNOWN_ALLOWED:
            pool[name].append(i)
    print(f"{sum(map(len, pool.values())):,} usable sequences in {len(pool):,} haplogroups"
          f" ({len(skipped)} names not in the tree)", flush=True)

    rng = np.random.default_rng(args.seed)
    samples = [draw(pool, args.sequences, rng) for _ in range(max(1, args.draws))]
    needed = sorted({i for rows, _ in samples for i in rows})
    print(f"listing the mutations of {len(needed):,} sequences with Haplogrep", flush=True)
    records = [{"accession": accessions[i], "sequence": sequence_of(accessions[i])} for i in needed]
    listed = {}
    for start in range(0, len(records), 4000):
        listed.update(mutations_of(records[start:start + 4000], out / "haplogrep"))

    # Every set of sequences once.
    draws = []
    started = time.time()
    for number, (rows, names) in enumerate(samples):
        n = len(rows)
        reference, below = published_branches(nodes, names)
        table = kmer_table(data, indptr, rows)
        changes, positions = mutation_table([listed[accessions[i]] for i in rows])
        matrices = [*kmer_distances(table, k), mutation_distances(changes)]
        result = {}
        for method, matrix in zip(METHODS, matrices):
            found, newick = neighbour_joining(matrix)
            result[method] = score(found, reference, below, n)
            if number == 0:
                (out / f"{method}.nwk").write_text(newick + "\n")
        if number == 0:
            first = (n, reference, below, table, changes, positions)
            (out / "labels.tsv").write_text("".join(f"{j}\t{accessions[i]}\t{names[j]}\n" for j, i in enumerate(rows)))
        result["branches"] = len(reference)
        draws.append(result)
        if number < 3 or (number + 1) % 20 == 0:
            each = (time.time() - started) / (number + 1)
            print(f"  set {number + 1} / {len(samples)}: " + "  ".join(
                f"{m} {len(result[m]['recovered'])}/{len(reference)}" for m in METHODS)
                + f"  ({each:.1f} s a set)", flush=True)

    # The first set again with k-mers (or positions) resampled: how steady is each branch?
    n, reference, below, table, changes, positions = first
    support = {m: collections.Counter() for m in METHODS}
    started = time.time()
    for number in range(args.replicates):
        weights = np.bincount(rng.integers(0, len(table[1]), len(table[1])), minlength=len(table[1]))
        drawn = np.bincount(rng.integers(0, GENOME, GENOME), minlength=GENOME)
        matrices = [*kmer_distances(table, k, weights.astype(np.float64)),
                    mutation_distances(changes, drawn[positions].astype(np.float64))]
        for method, matrix in zip(METHODS, matrices):
            support[method].update(neighbour_joining(matrix)[0])
        if number < 1 or (number + 1) % 20 == 0:
            each = (time.time() - started) / (number + 1)
            print(f"  resampling {number + 1} / {args.replicates}  ({each:.1f} s each)", flush=True)

    summary = summarise(draws, reference, below, support, args.replicates, n)
    (out / "results.json").write_text(json.dumps(summary, indent=1))
    report(summary)
    print(f"-> {out}")


def summarise(draws, reference, below, support, replicates, n):
    everyone = (1 << n) - 1
    result = {"sequences": n, "sets": len(draws), "replicates": replicates,
              "branches_in_first_set": len(reference), "methods": {}}
    for method in METHODS:
        share = [len(d[method]["recovered"]) / d["branches"] for d in draws]
        recovered = set(draws[0][method]["recovered"])
        by_mutations = {}
        for label, low, high in [("1", 0, 1), ("2", 2, 2), ("3 or 4", 3, 4), ("5 or more", 5, 10**9)]:
            these = [s for s, (_, mutations) in reference.items() if low <= mutations <= high]
            by_mutations[label] = {"branches": len(these), "recovered": sum(s in recovered for s in these)}
        named = {}
        for name in NAMED:
            seen = [d[method]["named"][name] for d in draws if name in d[method]["named"]]
            if not seen:
                continue
            split = canonical(below.get(name, 0), everyone)
            named[name] = {"sets_found": sum(s["found"] for s in seen) / len(seen),
                           "misplaced_median": float(np.median([s["misplaced"] for s in seen])),
                           "size_median": float(np.median([s["size"] for s in seen])),
                           "support": support[method][split] / replicates if replicates else None}
        strong = [s for s, count in support[method].items() if replicates and count >= 0.95 * replicates]
        result["methods"][method] = {
            "share_mean": float(np.mean(share)), "share_low": float(np.min(share)), "share_high": float(np.max(share)),
            "by_mutations_first_set": by_mutations, "named": named,
            "strong_branches": len(strong), "strong_not_published": sum(s not in reference for s in strong)}
    return result


def report(summary):
    print(f"\n{summary['sequences']} sequences, {summary['sets']} sets, {summary['replicates']} resamplings")
    for method, found in summary["methods"].items():
        print(f"\n{method}: {100 * found['share_mean']:.1f}% of published branches"
              f" ({100 * found['share_low']:.1f} to {100 * found['share_high']:.1f})")
        for label, row in found["by_mutations_first_set"].items():
            print(f"  branches with {label} mutations: {row['recovered']} of {row['branches']}")
        print(f"  branches with 95% support: {found['strong_branches']},"
              f" of which not in the published tree: {found['strong_not_published']}")
        for name, row in found["named"].items():
            support = "-" if row["support"] is None else f"{100 * row['support']:.0f}%"
            print(f"  {name:<14} in {100 * row['sets_found']:5.1f}% of sets, support {support:>4},"
                  f" misplaced {row['misplaced_median']:.0f} (branch of {row['size_median']:.0f})")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Step 3: filter and group the records. Writes work/<run>/selected.json.

--group macro   the three groups of the published map: L, N and M lineages
--group letter  one group per first letter of the haplogroup
--group none    everything in one group
"""
import collections
import csv
import re

import numpy as np

from common import base_accession, parser, run_dir, write_json
from step2_fetch import cached, wanted
from step4_signatures import reverse_complement, signature

# As in the published "All haplogroups" map.
M_LETTERS = set("MCDEGQZ")
COLORS = ["green", "blue", "red", "orange", "purple", "cyan", "magenta", "brown", "yellow", "lime",
          "pink", "olive", "seagreen", "gray", "black"]


def letter_of(record):
    """First letter of the haplogroup, or None."""
    match = re.match(r"[A-Z]", record["qualifiers"].get("haplogroup", "").strip())
    return match.group(0) if match else None


def keep(record, args):
    length = len(record["sequence"])
    if not args.min_length <= length <= args.max_length:
        return "length"
    if args.max_ambiguous is not None and sum(c not in "ACGT" for c in record["sequence"]) > args.max_ambiguous:
        return "too many unknown bases"
    if args.exclude and re.search(args.exclude, record["definition"] + " " + " ".join(record["qualifiers"].values()), re.I):
        return "excluded text"
    return None


def check_species(records, minimum, k=9):
    """For sequences of one species: (records to keep, accessions to flip, number dropped).

    Typical k-mers are those in most of a sample. A record sharing little with them is
    tried as the other strand, and dropped if it still shares less than `minimum`.
    """
    sample = records[:: max(1, len(records) // 200)]
    found = np.concatenate([signature(r["sequence"], k) for r in sample])
    values, counts = np.unique(found, return_counts=True)
    typical = values[counts > len(sample) / 2]

    def share(sequence):
        own = signature(sequence, k)
        both = len(np.intersect1d(own, typical, assume_unique=True))
        return both / max(1, len(own) + len(typical) - both)

    kept, flipped, dropped = [], [], 0
    for record in records:
        similarity = share(record["sequence"])
        if similarity < minimum:
            other = share(reverse_complement(record["sequence"]))
            if other >= minimum:
                flipped.append(record["accession"])
            else:
                dropped += 1
                continue
        kept.append(record)
    return kept, flipped, dropped


def relabel(records, table, minimum):
    """The records with Haplogrep's haplogroup in place of the submitted one."""
    with open(table, newline="") as f:
        calls = {row["accession"]: row for row in csv.DictReader(f, delimiter="\t")}
    out = {}
    for accession, record in records.items():
        call = calls.get(accession)
        qualifiers = {k: v for k, v in record["qualifiers"].items() if k != "haplogroup"}
        if call and call["haplogroup"] and float(call["quality"]) >= minimum:
            qualifiers["haplogroup"] = call["haplogroup"]
        out[accession] = {**record, "qualifiers": qualifiers}
    return out


def grouped(records, args):
    """[(legend label, colour, records)]"""
    if args.group == "none":
        return [(f"all ({len(records)})", "blue", records)]
    by_letter = collections.defaultdict(list)
    for record in records:
        if letter_of(record):
            by_letter[letter_of(record)].append(record)
    big = {k: v for k, v in by_letter.items() if len(v) >= args.min_count}
    if args.group == "letter":
        order = sorted(big, key=lambda k: (k != "L", -len(big[k])))
        return [(f"{k} ({len(big[k])})", COLORS[i % len(COLORS)], big[k]) for i, k in enumerate(order)]
    macro = [("green", lambda k: k == "L"),
             ("blue", lambda k: k != "L" and k not in M_LETTERS),
             ("red", lambda k: k in M_LETTERS)]
    groups = []
    for color, belongs in macro:
        letters = sorted((k for k in big if belongs(k)), key=lambda k: -len(big[k]))
        if letters:
            label = " / ".join(f"{k} ({len(big[k])})" for k in letters)
            groups.append((label, color, [r for k in letters for r in big[k]]))
    return groups


def main():
    p = parser(__doc__)
    p.add_argument("--group", choices=["macro", "letter", "none"], default="macro")
    p.add_argument("--min-count", type=int, default=1, help="drop haplogroup letters with fewer sequences")
    p.add_argument("--labels", choices=["submitted", "haplogrep"], default="submitted",
                   help="haplogrep: use classify_haplogroups.py's calls")
    p.add_argument("--min-quality", type=float, default=0.8, help="Haplogrep calls below this count as unlabelled")
    p.add_argument("--keep-unlabelled",action="store_true", help="add sequences without a haplogroup as a grey group")
    p.add_argument("--one-species", action="store_true",
                   help="flip records deposited as the other strand, drop those unlike the rest")
    p.add_argument("--min-similarity", type=float, default=0.6, help="shared k-mers with a typical genome")
    p.add_argument("--min-length", type=int, default=15400)
    p.add_argument("--max-length", type=int, default=16700)
    p.add_argument("--max-ambiguous", type=int, help="drop sequences with more unknown bases than this")
    p.add_argument("--exclude", help="regular expression, e.g. 'ancient'")
    args = p.parse_args()

    have = cached()
    if args.labels == "haplogrep":
        have = relabel(have, run_dir(args.run) / "haplogroups.tsv", args.min_quality)
    records, dropped = [], collections.Counter()
    for accession in wanted(args.run):
        record = have.get(base_accession(accession))
        reason = "not downloaded" if record is None else keep(record, args)
        if reason:
            dropped[reason] += 1
        else:
            records.append(record)
    flipped = []
    if args.one_species:
        records, flipped, unlike = check_species(records, args.min_similarity)
        dropped["unlike the other sequences"] += unlike
        print(f"  {len(flipped):,} records are the other strand and will be flipped")
    groups = grouped(records, args)
    if args.keep_unlabelled and args.group != "none":
        unlabelled = [r for r in records if not letter_of(r)]
        if unlabelled:
            groups.append((f"no haplogroup given ({len(unlabelled)})", "silver", unlabelled))
    total = sum(len(g[2]) for g in groups)
    if args.group != "none":
        dropped["no haplogroup, or a letter below --min-count"] += len(records) - total
    write_json(run_dir(args.run) / "selected.json", {
        "groups": [{"label": label, "color": color, "accessions": [r["accession"] for r in members]}
                   for label, color, members in groups],
        "flipped": flipped})
    for label, color, members in groups:
        print(f"  {color:8} {len(members):>7,}  {label[:90]}")
    for reason, count in dropped.items():
        if count:
            print(f"  dropped {count:,}: {reason}")
    print(f"{total:,} sequences selected")


if __name__ == "__main__":
    main()

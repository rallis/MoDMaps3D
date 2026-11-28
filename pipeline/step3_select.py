#!/usr/bin/env python3
"""Step 3: filter and group the records. Writes work/<run>/selected.json.

--group macro   the three groups of the published map: L, N and M lineages
--group letter  one group per first letter of the haplogroup
--group none    everything in one group
"""
import collections
import re

from common import base_accession, parser, run_dir, write_json
from step2_fetch import cached, wanted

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
    p.add_argument("--min-length", type=int, default=15400)
    p.add_argument("--max-length", type=int, default=16700)
    p.add_argument("--max-ambiguous", type=int, help="drop sequences with more unknown bases than this")
    p.add_argument("--exclude", help="regular expression, e.g. 'ancient'")
    args = p.parse_args()

    have = cached()
    records, dropped = [], collections.Counter()
    for accession in wanted(args.run):
        record = have.get(base_accession(accession))
        reason = "not downloaded" if record is None else keep(record, args)
        if reason:
            dropped[reason] += 1
        else:
            records.append(record)
    groups = grouped(records, args)
    total = sum(len(g[2]) for g in groups)
    if args.group != "none":
        dropped["no haplogroup, or a letter below --min-count"] += len(records) - total
    write_json(run_dir(args.run) / "selected.json", {
        "groups": [{"label": label, "color": color, "accessions": [r["accession"] for r in members]}
                   for label, color, members in groups]})
    for label, color, members in groups:
        print(f"  {color:8} {len(members):>7,}  {label[:90]}")
    for reason, count in dropped.items():
        if count:
            print(f"  dropped {count:,}: {reason}")
    print(f"{total:,} sequences selected")


if __name__ == "__main__":
    main()

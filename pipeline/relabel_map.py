#!/usr/bin/env python3
"""A copy of a human map with Haplogrep's haplogroups: the same points in the same
places, coloured and grouped by classify_haplogroups.py's calls.

    .venv/bin/python relabel_map.py human-all ../maps/json/haplogroups-all-max2unknown-2026-66515.json ../maps/json/haplogroups-all-max2unknown-haplogrep-2026-66515.json

The run named first is the one holding haplogroups.tsv. The submitted label is kept
with each point. Calls under --min-quality are shown as not confident.
"""
import argparse
import csv
import json
import re

from common import base_accession, parser, read_json, run_dir
from step3_select import grouped

HAPLOGROUP = re.compile(r'\s*/haplogroup="([^"]*)"')


def with_haplogrep(details, name, quality):
    """The /key="value" text of a point with Haplogrep's call and its quality in front of the
    submitted haplogroup, which keeps its own field. The call is shown even where it is not
    confident enough to colour the point."""
    submitted = HAPLOGROUP.search(details)
    fields = [f'/haplogrep_haplogroup="{name}"', f'/haplogrep_quality="{quality:.2f}"'] if name else []
    if submitted:
        fields.append(f'/submitted_haplogroup="{submitted.group(1)}"')
    rest = HAPLOGROUP.sub("", details).strip()
    return " ".join(fields + ([rest] if rest else []))


def relabelled(source, calls, minimum):
    """The map `source` (parsed JSON) regrouped by `calls`: accession -> (haplogroup, quality)."""
    index, accession, details = (source["labels"].index(n) for n in ("Index", "Acc", "Taxa"))
    records, unsure = [], []
    for coords, labels in source["points"]:
        name, quality = calls.get(base_accession(labels[accession]), ("", 0.0))
        confident = bool(name) and quality >= minimum
        labels = list(labels)
        labels[details] = with_haplogrep(labels[details], name, quality)
        record = {"point": [coords, labels], "qualifiers": {"haplogroup": name} if confident else {}}
        (records if confident else unsure).append(record)

    groups = grouped(records, argparse.Namespace(group="macro", min_count=1))
    if unsure:
        groups.append((f"no confident haplogroup ({len(unsure)})", "silver", unsure))
    points = [r["point"] for _, _, members in groups for r in members]
    for row, (_, labels) in enumerate(points, 1):
        labels[index] = str(row)

    title = f"{source['title']}, coloured by Haplogrep"
    return {
        **source,
        "title": title,
        "groups": [{"size": len(members), "color": color} for _, color, members in groups],
        "legend": [{"label": label, "color": color} for label, color, _ in groups],
        "caption": "#".join([title] + source["caption"].split("#")[1:]),
        "points": points,
    }


def main():
    p = parser(__doc__)
    p.add_argument("source")
    p.add_argument("out")
    p.add_argument("--min-quality", type=float, default=0.8)
    args = p.parse_args()
    with open(run_dir(args.run) / "haplogroups.tsv", newline="") as f:
        calls = {base_accession(r["accession"]): (r["haplogroup"], float(r["quality"] or 0))
                 for r in csv.DictReader(f, delimiter="\t")}
    new = relabelled(read_json(args.source), calls, args.min_quality)
    points = new.pop("points")
    lines = ",\n".join(json.dumps(p) for p in points)
    with open(args.out, "w", encoding="utf-8") as f:
        f.write(json.dumps(new)[:-1] + ',"points":[\n' + lines + "\n]}\n")
    for group in new["legend"]:
        print(f"  {group['color']:8} {group['label'][:100]}")


if __name__ == "__main__":
    main()

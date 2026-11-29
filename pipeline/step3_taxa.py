#!/usr/bin/env python3
"""Step 3 for maps of many species: group the records by taxonomy. Writes work/<run>/selected.json.

Takes the place of step3_select.py. The groups, colours and titles are in data/taxa/<run>.json.
Lineages are the ones in the GenBank records, kept in work/<run>/lineages.json.
Run steps 4 to 6 as usual, then step7_taxa.py.
"""
import re

import ncbi
from common import PIPELINE, base_accession, parser, read_json, run_dir, write_json
from step2_fetch import cached, wanted


def spec_of(run):
    return read_json(PIPELINE / "data" / "taxa" / f"{run}.json")


def parse_genbank(text):
    """accession -> (name on the SOURCE line, [lineage]) from GenBank flat files."""
    found = {}
    for record in text.split("\n//"):
        accession = re.search(r"^ACCESSION\s+(\S+)", record, re.M)
        # The lineage is the lines indented by 12 spaces under ORGANISM, and nothing after them.
        source = re.search(r"^SOURCE\s+((?:[^\n]|\n {12})*)\n {2}ORGANISM[^\n]*\n((?: {12}[^\n]*\n?)*)", record, re.M)
        if accession and source:
            lines = source.group(2).strip().splitlines()
            # A long organism name runs on to lines of its own, before the lineage and its ";".
            while len(lines) > 1 and ";" not in lines[0]:
                lines.pop(0)
            lineage = " ".join(" ".join(lines).split()).rstrip(".")
            found[base_accession(accession.group(1))] = (
                " ".join(source.group(1).split()), [t.strip() for t in lineage.split(";") if t.strip()])
    return found


def lineages(run, accessions, batch=200):
    path = run_dir(run) / "lineages.json"
    known = read_json(path) if path.exists() else {}
    todo = [a for a in accessions if a not in known]
    for start in range(0, len(todo), batch):
        # Only the header is wanted: one base of sequence instead of the whole genome.
        text = ncbi.request("efetch.fcgi", {"db": "nuccore", "id": ",".join(todo[start:start + batch]),
                                            "rettype": "gb", "retmode": "text", "seq_start": 1, "seq_stop": 1})
        known.update(parse_genbank(text))
        write_json(path, known)
        print(f"  lineages {min(start + batch, len(todo)):,} / {len(todo):,}", flush=True)
    return known


def subgroups(spec):
    """[(heading, subgroup label or None, colour, terms)] in legend order."""
    out = []
    for group in spec["groups"]:
        for label, terms in group.get("subgroups", [[None, group.get("terms")]]):
            out.append((group["label"], label, group["color"], terms))
    return out


def assign(lineage, groups):
    """Index of the first subgroup with a term in the lineage, or None."""
    names = set(lineage)
    return next((i for i, (_, _, _, terms) in enumerate(groups) if names.intersection(terms)), None)


def main():
    args = parser(__doc__).parse_args()
    spec = spec_of(args.run)
    have = cached()
    accessions = [base_accession(a) for a in wanted(args.run)]
    missing = [a for a in accessions if a not in have]
    taxa = lineages(args.run, [a for a in accessions if a in have])
    groups = subgroups(spec)
    members = [[] for _ in groups]
    outside = {}
    for accession in accessions:
        if accession in have and accession in taxa:
            index = assign(taxa[accession][1], groups)
            if index is None:
                outside[accession] = taxa[accession][1]
            else:
                members[index].append(accession)
    write_json(run_dir(args.run) / "selected.json", {"groups": [
        {"heading": heading, "label": label, "color": color, "accessions": found}
        for (heading, label, color, _), found in zip(groups, members)]})
    for (heading, label, color, _), found in zip(groups, members):
        print(f"  {color:8} {len(found):>7,}  {heading}{' / ' + label if label else ''}")
    print(f"{sum(map(len, members)):,} selected; {len(outside):,} in none of the groups; "
          f"{len(missing):,} not downloaded; {sum(a in have and a not in taxa for a in accessions):,} without a lineage")


if __name__ == "__main__":
    main()

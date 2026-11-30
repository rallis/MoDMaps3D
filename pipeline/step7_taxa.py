#!/usr/bin/env python3
"""Step 7 for maps grouped by taxonomy (step3_taxa.py): writes maps/json/<run>.json.

No distance files: for thousands of species they would be too large to publish.
"""
import json

import numpy as np

from common import REPO, parser, read_json, run_dir
from step2_fetch import cached
from step3_taxa import spec_of
from step4_signatures import load


def legend(groups):
    """A heading in the group's colour, then its subgroups in black, as in the 2016 maps."""
    entries = []
    headings = list(dict.fromkeys(g["heading"] for g in groups))
    for heading in headings:
        part = [g for g in groups if g["heading"] == heading]
        total = sum(len(g["accessions"]) for g in part)
        if not total:
            continue
        entries.append({"label": f"<u>{heading} ({total})</u>", "color": part[0]["color"]})
        entries += [{"label": f"{g['label']} ({len(g['accessions'])})", "color": "black"}
                    for g in part if g["label"] and g["accessions"]]
    return entries


def main():
    args = parser(__doc__).parse_args()
    directory = run_dir(args.run)
    spec = spec_of(args.run)
    _, _, k, accessions = load(directory)
    points = np.load(directory / "points.npy")
    groups = [g for g in read_json(directory / "selected.json")["groups"] if g["accessions"]]
    if [a for g in groups for a in g["accessions"]] != accessions:
        raise SystemExit("selected.json changed since step 4: run steps 4 to 6 again")
    have = cached()
    taxa = read_json(directory / "lineages.json")
    method = f"Approx.Inf.Dist.(k={k})"
    average = f"{int(np.mean([len(have[a]['sequence']) for a in accessions])):,}"
    count = f"{len(accessions):,} sequences"
    head = {
        "format": "modmap", "version": 1,
        "title": spec["title"], "description": spec["material"], "sequences": count,
        "distance": method, "averageLength": average,
        "groups": [{"size": len(g["accessions"]), "color": g["color"]} for g in groups],
        "legend": legend(groups),
        "labels": ["Index", "Acc", "Name", "Length", "Taxa"],
        "cgrsAvailable": False, "distMatrixAvailable": False, "wikipediaImagesEnabled": True, "googleImagesEnabled": True,
        "caption": f"{spec['title']}#{spec['material']}#{count}#{method}#{average}",
    }
    lines = []
    for i, accession in enumerate(accessions):
        name, lineage = taxa[accession]
        lines.append(json.dumps([[round(float(c), 6) for c in points[i]], [
            str(i + 1), have[accession].get("version", accession), name,
            str(len(have[accession]["sequence"])), "{" + "  ".join(lineage) + "}"]]))
    out = REPO / "maps" / "json" / f"{args.run}.json"
    out.write_text(json.dumps(head)[:-1] + ',"points":[\n' + ",\n".join(lines) + "\n]}\n")
    print(f"{out}  ({out.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()

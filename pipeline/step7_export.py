#!/usr/bin/env python3
"""Step 7: write the map the website can open: maps/local/<run>.json

--blocks also writes dists/local/<run>/ (as for the published maps), so that
measuring and "build a map from these" work. For up to 10,000 sequences.
"""
import json

import numpy as np

from common import REPO, parser, read_json, run_dir
from step2_fetch import cached
from step4_signatures import load

BLOCK = 100


def point_labels(row, record):
    qualifiers = record["qualifiers"]
    name = ("mitochondrion Homo sapiens (human)" if qualifiers.get("organism") == "Homo sapiens"
            else record["definition"])
    shown = ["haplogroup", "country", "isolate", "pop_variant", "note"]
    details = " ".join(f'/{key}="{qualifiers[key]}"' for key in shown if key in qualifiers)
    return [str(row), record["accession"], name, str(len(record["sequence"])), details]


def write_blocks(distances, folder):
    folder.mkdir(parents=True, exist_ok=True)
    n = len(distances)
    for a in range(0, n, BLOCK):
        for b in range(a, n, BLOCK):
            part = distances[a:a + BLOCK, b:b + BLOCK]
            text = "\n".join("0." if v == 0 else f"{v:.7f}" for v in part.ravel())
            (folder / f"dSubMat_{a + 1}_{a + BLOCK}_{b + 1}_{b + BLOCK}.txt").write_text(text)


def main():
    p = parser(__doc__)
    p.add_argument("--title", help="shown at the top of the map")
    p.add_argument("--blocks", action="store_true")
    args = p.parse_args()
    directory = run_dir(args.run)
    _, _, k, accessions = load(directory)
    approximate = len(np.load(directory / "landmarks.npy"))
    method = f"Approx.Inf.Dist.(k={k})" + (f", placed from {approximate:,} reference sequences" if approximate else "")
    points = np.load(directory / "points.npy")
    groups = read_json(directory / "selected.json")["groups"]
    have = cached()
    title = (args.title or args.run).replace("#", " ")
    average = int(np.mean([len(have[a]["sequence"]) for a in accessions]))
    caption = f"{title}#mtDNA, complete genome#{len(accessions):,} sequences#{method}#{average:,}"
    head = {
        "format": "modmap", "version": 1,
        "title": title, "description": "mtDNA, complete genome",
        "sequences": f"{len(accessions):,} sequences",
        "distance": method, "averageLength": f"{average:,}",
        "groups": [{"size": len(g["accessions"]), "color": g["color"]} for g in groups],
        "legend": [{"label": g["label"], "color": g["color"]} for g in groups],
        "labels": ["Index", "Acc", "Name", "Length", "Taxa"],
        # No CGR images are exported. Distances: set false for a map that will have none.
        "cgrsAvailable": False, "distMatrixAvailable": True, "wikipediaImagesEnabled": True, "googleImagesEnabled": True,
        "caption": caption,
    }
    if args.blocks:
        if len(accessions) > 10000 or len(np.load(directory / "landmarks.npy")):
            raise SystemExit("--blocks needs the full matrix of at most 10,000 sequences")
        write_blocks(np.load(directory / "distances.npy"), REPO / "dists" / "local" / args.run)
        head["source"] = {"map": args.run, "folder": f"local/{args.run}", "size": len(accessions),
                          "rows": list(range(1, len(accessions) + 1))}
    lines = [json.dumps([[round(float(c), 6) for c in points[i]], point_labels(i + 1, have[a])])
             for i, a in enumerate(accessions)]
    out = REPO / "maps" / "local" / f"{args.run}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(head)[:-1] + ',"points":[\n' + ",\n".join(lines) + "\n]}\n")
    print(f"{out}  ({out.stat().st_size / 1e6:.1f} MB)")
    print(f"open: http://localhost:8027/load.html?mapid=local/{args.run}.json  (run ./dev.sh in this checkout)")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""The 2026 series of haplogroup maps: the 2016 series (Haplogroups_All, African, Asian,
Eurasian 1 to 7, H sub-groups ...) redone from today's records, coloured by Haplogrep.

Base set: the sequences of run human-all-clean2 (up to two unknown letters, at least 16,400
long) that Haplogrep 3 gives a haplogroup with quality at least 0.8. Every map is its own
run with its own full distance matrix and its own MDS (k = 9 as before), so a subset's
positions are not cut out of a larger map.

    .venv/bin/python haplogroup_series.py list
    .venv/bin/python haplogroup_series.py prepare                  the signatures all the runs share (do this first)
    .venv/bin/python haplogroup_series.py build <id> [<id> ...]    one run each, in order
    .venv/bin/python haplogroup_series.py export <id> [<id> ...]   only rewrite the map files

Maps are written to ../maps/json/<id>.json; add them to src/core/catalog.js and run
scripts/convert-maps.mjs. Runs are work/hg-<name>/. Distances are deleted after each run.
"""
import csv
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from common import REPO, WORK, base_accession, read_json, run_dir, write_json
from relabel_map import HAPLOGROUP, with_haplogrep
from step2_fetch import cached
from step7_export import point_labels

BASE_RUN = "human-all-clean2"  # which sequences
CALLS = WORK / "human-all" / "haplogroups.tsv"  # Haplogrep's haplogroups of every record
MINIMUM = 0.8  # Haplogrep quality below this does not count as a haplogroup
MASTER = "hg-all"  # the run all others take their k-mer signatures from

PALETTE = ["green", "blue", "red", "orange", "purple", "cyan", "magenta", "brown", "yellow", "lime",
           "pink", "olive", "seagreen", "gray", "black", "#008080", "#000080", "#ff7f50", "#8b4513"]
MACRO = [("green", lambda k: k == "L"), ("blue", lambda k: k != "L" and k not in "MCDEGQZ"),
         ("red", lambda k: k in "MCDEGQZ")]
EURASIAN = "HUBTJKIRAWVXNPFSYO"


def letters(allowed):
    return ("letters", allowed)


def prefixes(*names):
    return ("prefixes", names)


# id, title, how the points are divided. Ids and titles say what each map is.
SERIES = [
    ("all-one-colour", "Human 2026 series: all haplogroups, one colour", ("one", None)),
    ("all-three-colours", "Human 2026 series: all haplogroups, three colours", ("macro", None)),
    ("african", "Human 2026 series: African, L0 to L6", prefixes(*[f"L{i}" for i in range(7)])),
    ("l2-l3-l4-l6", "Human 2026 series: L2, L3, L4 and L6", prefixes("L2", "L3", "L4", "L6")),
    ("l3-l4-l6", "Human 2026 series: L3, L4 and L6", prefixes("L3", "L4", "L6")),
    ("l4-l6", "Human 2026 series: L4 and L6", prefixes("L4", "L6")),
    ("asian", "Human 2026 series: Asian branch, M C D Q E Z G", letters("MCDQEZG")),
    ("m-d-e-g", "Human 2026 series: M, D, E and G", letters("MDEG")),
    ("m-e-g", "Human 2026 series: M, E and G", letters("MEG")),
    ("eurasian-1", "Human 2026 series: Eurasian 1, all Eurasian letters", letters(EURASIAN)),
    ("eurasian-2", "Human 2026 series: Eurasian 2, without T and J", letters(EURASIAN.replace("T", "").replace("J", ""))),
    ("eurasian-3", "Human 2026 series: Eurasian 3, also without K and I", letters("HUBRAWVXNPFSYO")),
    ("eurasian-4", "Human 2026 series: Eurasian 4, also without U", letters("HBRAWVXNPFSYO")),
    ("eurasian-5", "Human 2026 series: Eurasian 5, also without B, A and W", letters("HRVXNPFSYO")),
    ("eurasian-6", "Human 2026 series: Eurasian 6, also without X and N", letters("HRVPFSYO")),
    ("eurasian-7", "Human 2026 series: Eurasian 7, also without R", letters("HVPFSYO")),
    ("h-subgroups", "Human 2026 series: H sub-groups", ("hsub", None)),
]
TITLES = {name: title for name, title, _ in SERIES}
SPECS = {name: spec for name, _, spec in SERIES}


def sorted_groups(groups):
    """Largest first, with the colours in that order."""
    order = sorted(groups, key=lambda key: -len(groups[key]))
    return [(f"{key} ({len(groups[key])})", PALETTE[i % len(PALETTE)], groups[key]) for i, key in enumerate(order)]


def calls():
    with open(CALLS, newline="") as f:
        return {base_accession(r["accession"]): (r["haplogroup"], float(r["quality"] or 0))
                for r in csv.DictReader(f, delimiter="\t")}


def base_set():
    """[(accession, haplogroup)] of the base run that Haplogrep is confident about, in file order."""
    found = calls()
    selected = read_json(WORK / BASE_RUN / "selected.json")
    out = []
    for group in selected["groups"]:
        for accession in group["accessions"]:
            name, quality = found.get(accession, ("", 0.0))
            if name and quality >= MINIMUM:
                out.append((accession, name))
    return out, set(selected.get("flipped", []))


def divide(name, haplogroups):
    """[(label, colour, [accessions])] for the map `name`, from [(accession, haplogroup)]."""
    kind, what = SPECS[name]
    if kind == "one":
        return [(f"all haplogroups ({len(haplogroups):,})", "blue", [a for a, _ in haplogroups])]
    first = {}
    for accession, haplogroup in haplogroups:
        first.setdefault(haplogroup[0], []).append(accession)
    if kind == "macro":
        groups = []
        for colour, belongs in MACRO:
            keys = sorted((k for k in first if belongs(k)), key=lambda k: -len(first[k]))
            groups.append((" / ".join(f"{k} ({len(first[k])})" for k in keys), colour, [a for k in keys for a in first[k]]))
        return groups
    if kind == "letters":
        return sorted_groups({k: first[k] for k in what if k in first})
    if kind == "prefixes":
        found = {}
        for accession, haplogroup in haplogroups:
            if haplogroup[:2] in what:
                found.setdefault(haplogroup[:2], []).append(accession)
        return sorted_groups(found)
    # H sub-groups: H1 to H9, HV, H itself, and any other name that starts with H
    found = {}
    for accession, haplogroup in haplogroups:
        if haplogroup[0] != "H":
            continue
        key = "HV" if haplogroup.startswith("HV") else haplogroup[:2] if re.match(r"H\d", haplogroup) else "H" if haplogroup == "H" else "H, other"
        found.setdefault(key, []).append(accession)
    return sorted_groups(found)


def members(name):
    """[(label, colour, [accessions])] and the flipped accessions that belong to the map."""
    haplogroups, flipped = base_set()
    groups = divide(name, haplogroups)
    return groups, flipped & {a for g in groups for a in g[2]}


def run_name(name):
    return MASTER if name in ("all-one-colour", "all-three-colours") else f"hg-{name}"


def python(script, run):
    """One of the numbered steps, waiting for it, in this folder."""
    started = time.time()
    subprocess.run([sys.executable, str(Path(__file__).parent / script), run], check=True, cwd=Path(__file__).parent,
                   env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"})
    print(f"  {script} {run}: {(time.time() - started) / 60:.1f} min", flush=True)


def subset_signatures(directory, accessions):
    """The k-mer signatures of `accessions`, taken from the master run's."""
    parent = run_dir(MASTER)
    stored = np.load(parent / "signatures.npz")
    where = {a: i for i, a in enumerate(stored["accessions"])}
    indptr = stored["indptr"]
    data = np.memmap(parent / "signatures.bin", dtype=np.int32, mode="r")
    lengths = []
    with open(directory / "signatures.bin", "wb") as out:
        for accession in accessions:
            row = where[accession]
            piece = np.asarray(data[indptr[row]:indptr[row + 1]])
            piece.tofile(out)
            lengths.append(len(piece))
    np.savez(directory / "signatures.npz", k=int(stored["k"]), accessions=np.array(accessions), indptr=np.cumsum([0] + lengths))


def prepare():
    """The master run: its selection and k-mer signatures."""
    groups, flipped = members("all-one-colour")
    directory = run_dir(MASTER)
    write_json(directory / "selected.json", {"groups": [{"label": l, "color": c, "accessions": m} for l, c, m in groups],
                                             "flipped": sorted(flipped)})
    if not (directory / "signatures.npz").exists():
        python("step4_signatures.py", MASTER)


def build(name):
    groups, flipped = members(name)
    run = run_name(name)
    directory = run_dir(run)
    accessions = [a for g in groups for a in g[2]]
    print(f"== {name}: {len(accessions):,} sequences, run {run}", flush=True)
    for label, colour, members_ in groups:
        print(f"   {colour:8} {len(members_):>7,}  {label[:80]}")
    if (directory / "points.npy").exists():
        print("   already computed; exporting")
        return export(name)
    if run == MASTER:
        prepare()
    else:
        write_json(directory / "selected.json", {"groups": [{"label": l, "color": c, "accessions": m} for l, c, m in groups],
                                                 "flipped": sorted(flipped)})
        subset_signatures(directory, accessions)
    python("step5_distances.py", run)
    python("step6_mds.py", run)
    (directory / "distances.npy").unlink(missing_ok=True)
    if run != MASTER:
        (directory / "signatures.bin").unlink(missing_ok=True)
    export(name)
    if run == MASTER:
        export("all-three-colours" if name == "all-one-colour" else "all-one-colour")


def export(name):
    """Write ../maps/json/haplogroups-series-<name>-2026-<points>.json from the run's points."""
    groups, _ = members(name)
    run = run_name(name)
    directory = WORK / run
    stored = np.load(directory / "signatures.npz")
    row = {a: i for i, a in enumerate(stored["accessions"])}
    points = np.load(directory / "points.npy")
    have = cached()
    found = calls()
    count = sum(len(g[2]) for g in groups)
    title = TITLES[name]
    average = int(np.mean([len(have[a]["sequence"]) for g in groups for a in g[2]]))
    method = "Approx.Inf.Dist.(k=9)"
    head = {
        "format": "modmap", "version": 1, "title": title, "description": "mtDNA, complete genome",
        "sequences": f"{count:,} sequences", "distance": method, "averageLength": f"{average:,}",
        "groups": [{"size": len(g[2]), "color": g[1]} for g in groups],
        "legend": [{"label": g[0], "color": g[1]} for g in groups],
        "labels": ["Index", "Acc", "Name", "Length", "Taxa"],
        "cgrsAvailable": False, "distMatrixAvailable": True, "wikipediaImagesEnabled": False, "googleImagesEnabled": True,
        "caption": f"{title}#mtDNA, complete genome#{count:,} sequences#{method}#{average:,}",
    }
    lines = []
    for number, accession in enumerate((a for g in groups for a in g[2]), 1):
        labels = point_labels(number, have[accession])
        labels[4] = with_haplogrep(labels[4], *found.get(accession, ("", 0.0)))
        lines.append(json.dumps([[round(float(c), 6) for c in points[row[accession]]], labels]))
    out = REPO / "maps" / "json" / f"haplogroups-series-{name}-2026-{count}.json"
    out.write_text(json.dumps(head)[:-1] + ',"points":[\n' + ",\n".join(lines) + "\n]}\n")
    print(f"   -> {out.name} ({out.stat().st_size / 1e6:.1f} MB)", flush=True)


def main():
    if len(sys.argv) < 2 or sys.argv[1] not in ("list", "prepare", "build", "export"):
        raise SystemExit(__doc__)
    names = sys.argv[2:] or [n for n, _, _ in SERIES]
    for name in names:
        if name not in TITLES:
            raise SystemExit(f"unknown map {name}; try: list")
    if sys.argv[1] == "prepare":
        prepare()
    elif sys.argv[1] == "list":
        for name in TITLES:
            groups, _ = members(name)
            print(f"{name:20} {sum(len(g[2]) for g in groups):>7,}  {len(groups):>2} groups  {TITLES[name]}")
    else:
        for name in names:
            (build if sys.argv[1] == "build" else export)(name)


if __name__ == "__main__":
    main()

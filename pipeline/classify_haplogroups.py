#!/usr/bin/env python3
"""Label every sequence of a run with Haplogrep, and compare with the submitted labels.

    .venv/bin/python get_haplogrep.py
    .venv/bin/python classify_haplogroups.py human-all

Writes work/<run>/haplogroups.tsv. step3_select.py --labels haplogrep then uses it.
"""
import collections
import csv
import re
import subprocess

from common import base_accession, parser, read_json, run_dir
from get_haplogrep import JAR, TREE, java
from step2_fetch import cached, wanted
from step4_signatures import reverse_complement

BATCH = 4000
FIELDS = ["accession", "submitted", "haplogroup", "quality", "range"]


def major(name):
    """The branch usually compared: L0..L6, HV, otherwise the first letter."""
    match = re.match(r"(L\d|HV|[A-Z])", name or "")
    return match.group(1) if match else None


def core(name):
    """'M30+16234' or 'H3a*' -> 'M30', 'H3a'."""
    return re.split(r"[+*'\s(@]", (name or "").strip())[0]


def agreement(submitted, called):
    """How a submitted label and a call relate: same, finer, coarser, same branch or different."""
    a, b = core(submitted), core(called)
    if a == b:
        return "same"
    if b.startswith(a):
        return "Haplogrep is more detailed"
    if a.startswith(b):
        return "submitter is more detailed"
    return "same major branch" if major(a) == major(b) else "different major branch"


def classify(records, work):
    # Haplogrep 3 stops at the codes for three possible bases; they count as unknown.
    three = str.maketrans("BDHVbdhv", "NNNNnnnn")
    (work / "in.fasta").write_text("".join(f">{r['accession']}\n{r['sequence'].translate(three)}\n" for r in records))
    done = subprocess.run([java(), "-Xmx4g", "-jar", str(JAR), "classify", "--in", "in.fasta",
                           "--tree", TREE, "--out", "out.txt"], cwd=work, capture_output=True, text=True)
    if done.returncode:
        raise SystemExit(f"Haplogrep failed:\n{(done.stdout + done.stderr)[-2000:]}")
    with open(work / "out.txt") as f:
        return {row["SampleID"]: row for row in csv.DictReader(f, delimiter="\t")}


def main():
    args = parser(__doc__).parse_args()
    if not JAR.exists():
        raise SystemExit("run get_haplogrep.py first")
    directory = run_dir(args.run)
    work = directory / "haplogrep"
    work.mkdir(exist_ok=True)
    have = cached()
    selected = directory / "selected.json"
    flipped = set(read_json(selected).get("flipped", [])) if selected.exists() else set()
    records = []
    for accession in wanted(args.run):
        record = have.get(base_accession(accession))
        if record:
            sequence = record["sequence"]
            if record["accession"] in flipped:
                sequence = reverse_complement(sequence)
            records.append({**record, "sequence": sequence})

    rows = []
    for start in range(0, len(records), BATCH):
        part = records[start:start + BATCH]
        calls = classify(part, work)
        for record in part:
            call = calls.get(record["accession"], {})
            rows.append({"accession": record["accession"], "submitted": record["qualifiers"].get("haplogroup", ""),
                         "haplogroup": call.get("Haplogroup", ""), "quality": call.get("Quality", ""),
                         "range": call.get("Range", "")})
        done = start + len(part)
        print(f"  classified {done:,} of {len(records):,} ({100 * done / len(records):.0f}%)", flush=True)
    for name in ["in.fasta", "out.txt"]:
        (work / name).unlink(missing_ok=True)
    with open(directory / "haplogroups.tsv", "w", newline="") as f:
        writer = csv.DictWriter(f, FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    report(rows)
    print(f"-> {directory / 'haplogroups.tsv'}")


def report(rows):
    called = [r for r in rows if r["haplogroup"]]
    quality = [float(r["quality"]) for r in called]
    print(f"\n{len(called):,} of {len(rows):,} got a haplogroup")
    for low, label in [(0.9, "quality 0.9 or better"), (0.8, "quality 0.8 to 0.9"), (0.0, "quality below 0.8")]:
        high = {0.9: 2, 0.8: 0.9, 0.0: 0.8}[low]
        print(f"  {sum(low <= q < high for q in quality):>7,}  {label}")
    new = [r for r in called if not r["submitted"]]
    print(f"{len(new):,} had no submitted label before")
    both = [r for r in called if major(r["submitted"])]
    counts = collections.Counter(agreement(r["submitted"], r["haplogroup"]) for r in both)
    print(f"Against the {len(both):,} usable submitted labels:")
    for kind in ["same", "Haplogrep is more detailed", "submitter is more detailed", "same major branch",
                 "different major branch"]:
        print(f"  {counts[kind]:>7,}  {100 * counts[kind] / max(1, len(both)):5.1f}%  {kind}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Step 2: download sequences and metadata. Can be stopped and run again.

Records are kept in work/records/ and reused by every run.
"""
import gzip
import json
import time

import ncbi
from common import RECORDS, base_accession, parser, run_dir


def cached():
    """accession -> record, from all earlier downloads."""
    records = {}
    for path in sorted(RECORDS.glob("*.jsonl.gz")):
        with gzip.open(path, "rt") as f:
            for line in f:
                record = json.loads(line)
                records[record["accession"]] = record
    return records


def wanted(run):
    return [a for a in (run_dir(run) / "accessions.txt").read_text().split()]


def main():
    p = parser(__doc__)
    p.add_argument("--batch", type=int, default=200)
    args = p.parse_args()
    RECORDS.mkdir(parents=True, exist_ok=True)
    have = set(cached())
    todo = [a for a in wanted(args.run) if base_accession(a) not in have]
    print(f"{len(have):,} already downloaded, {len(todo):,} to fetch")
    started = time.time()
    for start in range(0, len(todo), args.batch):
        batch = todo[start:start + args.batch]
        records = ncbi.fetch_records(batch)
        path = RECORDS / f"{int(time.time() * 1000)}.jsonl.gz"
        with gzip.open(path.with_suffix(".tmp"), "wt") as f:
            for record in records:
                f.write(json.dumps(record) + "\n")
        path.with_suffix(".tmp").rename(path)
        done = start + len(batch)
        rate = done / (time.time() - started)
        done = min(done, len(todo))
        print(f"  downloaded {done:,} of {len(todo):,} ({100 * done / len(todo):.1f}%), "
              f"about {(len(todo) - done) / rate / 60:.0f} min left", flush=True)
    have = set(cached())  # read once, not once per accession
    missing = [a for a in wanted(args.run) if base_accession(a) not in have]
    if missing:
        (run_dir(args.run) / "missing.txt").write_text("\n".join(missing) + "\n")
        print(f"{len(missing):,} could not be downloaded; see missing.txt")


if __name__ == "__main__":
    main()

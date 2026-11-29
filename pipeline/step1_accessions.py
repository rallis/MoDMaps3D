#!/usr/bin/env python3
"""Step 1: which sequences. Writes work/<run>/accessions.txt."""
import ncbi
from common import base_accession, parser, read_json, run_dir

# Full-length mitochondrial genomes of modern humans. Up to 2020-09-05 this gives
# 52,924 records, 52,765 of them among the 52,792 in data/ (collected in 2020).
HUMAN = ('"Homo sapiens"[Organism] AND mitochondrion[filter] AND 15400:16700[SLEN]'
         ' NOT "Homo sapiens neanderthalensis"[Organism] NOT "Homo sapiens subsp. \'Denisova\'"[Organism]')


def from_file(path):
    """Accessions from a published map (.json), a reference set, or a text file."""
    if not str(path).endswith(".json"):
        return [a for line in open(path) for a in line.replace(",", " ").split()]
    data = read_json(path)
    if "points" in data and data.get("format") == "modmap":
        column = data["labels"].index("Acc")
        return [labels[column] for _, labels in data["points"]]
    return [a for group in data["groups"] for a in group["accession_numbers"]]


def main():
    p = parser(__doc__)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--human", action="store_true", help="all full-length human mtDNA in GenBank today")
    source.add_argument("--search", help="any NCBI nucleotide query")
    source.add_argument("--file", help="a map .json, a refmap .json, or a list of accessions")
    args = p.parse_args()

    if args.file:
        accessions = from_file(args.file)
    else:
        accessions = ncbi.search(HUMAN if args.human else args.search)
    unique = list({base_accession(a): a.strip() for a in accessions}.values())
    out = run_dir(args.run) / "accessions.txt"
    out.write_text("\n".join(unique) + "\n")
    print(f"{len(unique):,} accessions -> {out}")


if __name__ == "__main__":
    main()

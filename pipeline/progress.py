#!/usr/bin/env python3
"""How much of a run has been downloaded. Safe to use while step 2 is running."""
from common import base_accession, parser
from step2_fetch import cached, wanted


def main():
    args = parser(__doc__).parse_args()
    have = cached()
    accessions = wanted(args.run)
    done = sum(base_accession(a) in have for a in accessions)
    print(f"downloaded {done:,} of {len(accessions):,} ({100 * done / max(1, len(accessions)):.1f}%)")


if __name__ == "__main__":
    main()

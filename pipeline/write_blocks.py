"""Write the 100 x 100 distance blocks (dSubMat_*.txt) of a run's full matrix into a folder.

usage: write_blocks.py <run> <output folder>

The files are those of dists/<folder>/ and are read by the viewer one block at a time.
Used for maps whose blocks are too large for the repository and are uploaded to the
datasets bucket instead (infra/). The run needs the full matrix (step 5, no --landmarks).
"""
import sys
from pathlib import Path

import numpy as np

from common import run_dir
from step7_export import write_blocks


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    directory = run_dir(sys.argv[1])
    if len(np.load(directory / "landmarks.npy")):
        raise SystemExit("this run has only approximate distances (landmarks)")
    distances = np.load(directory / "distances.npy", mmap_mode="r")
    out = Path(sys.argv[2])
    write_blocks(distances, out)
    print(f"{len(distances):,} sequences: {len(list(out.glob('dSubMat_*.txt'))):,} files in {out}")


if __name__ == "__main__":
    main()

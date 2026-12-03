"""Reads a published distance matrix (the text blocks of dists/<folder>) into memory."""
import re
from pathlib import Path

import numpy as np


def load_matrix(folder, size):
    """The full symmetric matrix as float32, rows in the order of the Index labels of the 2016 maps."""
    matrix = np.zeros((size, size), dtype=np.float32)
    for path in sorted(Path(folder).glob('dSubMat_*.txt')):
        r0, _, c0, c1 = map(int, re.fullmatch(r'dSubMat_(\d+)_(\d+)_(\d+)_(\d+)\.txt', path.name).groups())
        columns = min(c1, size) - c0 + 1
        block = np.loadtxt(path, dtype=np.float32).reshape(-1, columns)
        matrix[r0 - 1:r0 - 1 + block.shape[0], c0 - 1:c0 - 1 + columns] = block
    # Only blocks on or above the diagonal are stored: mirror them.
    upper = np.triu(matrix)
    return upper + upper.T - np.diag(np.diag(upper))

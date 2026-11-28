// Classical multidimensional scaling into 5 dimensions, each scaled to -1..1.
import { Matrix, EigenvalueDecomposition } from 'ml-matrix';

export const DIMENSIONS = 5;

/** The doubly centred matrix -1/2 J D^2 J. */
export function centre(distances) {
    const n = distances.length;
    const rowTotals = distances.map((row) => row.reduce((sum, d) => sum + d * d, 0));
    const total = rowTotals.reduce((a, b) => a + b, 0);
    return Array.from({ length: n }, (_, i) =>
        Array.from({ length: n }, (_, j) =>
            -0.5 * (distances[i][j] ** 2 - rowTotals[i] / n - rowTotals[j] / n + total / (n * n))));
}

export function mds(distances) {
    const n = distances.length;
    if (n < 2) throw new Error('at least 2 sequences are needed');
    const evd = new EigenvalueDecomposition(new Matrix(centre(distances)), { assumeSymmetric: true });
    const values = evd.realEigenvalues;
    const vectors = evd.eigenvectorMatrix;

    const largest = Math.max(...values);
    if (!(largest > 1e-9)) {
        throw new Error('The sequences are too similar to place them on a map. Try a larger k-mer size.');
    }
    const order = values
        .map((value, index) => ({ value, index }))
        .filter((e) => e.value > largest * 1e-9)
        .sort((a, b) => b.value - a.value)
        .slice(0, DIMENSIONS);

    const points = Array.from({ length: n }, () => new Array(DIMENSIONS).fill(0));
    order.forEach(({ value, index }, axis) => {
        const column = points.map((_, i) => vectors.get(i, index) * Math.sqrt(value));
        const min = column.reduce((a, b) => Math.min(a, b));
        const max = column.reduce((a, b) => Math.max(a, b));
        column.forEach((x, i) => {
            points[i][axis] = max > min ? (2 * x - min - max) / (max - min) : 0;
        });
    });
    return points;
}

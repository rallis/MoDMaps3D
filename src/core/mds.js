// Classical multidimensional scaling into 5 dimensions, each scaled to -1..1.
import { Matrix, EigenvalueDecomposition } from 'ml-matrix';

export const DIMENSIONS = 5;

/** The doubly centred matrix -1/2 J D^2 J. */
export function centre(distances) {
    const n = distances.length;
    const rowTotals = Array.from(distances, (row) => row.reduce((sum, d) => sum + d * d, 0));
    const total = rowTotals.reduce((a, b) => a + b, 0);
    return Array.from({ length: n }, (_, i) =>
        Array.from({ length: n }, (_, j) =>
            -0.5 * (distances[i][j] ** 2 - rowTotals[i] / n - rowTotals[j] / n + total / (n * n))));
}

const symmetricEigen = (rows) => new EigenvalueDecomposition(new Matrix(rows), { assumeSymmetric: true });

/** [{value, vector}] with positive values only, largest first, to scaled points. */
function toPoints(n, pairs) {
    const largest = pairs.reduce((max, p) => Math.max(max, p.value), 0);
    if (!(largest > 1e-9)) {
        throw new Error('The sequences are too similar to place them on a map. Try a larger k-mer size.');
    }
    const points = Array.from({ length: n }, () => new Array(DIMENSIONS).fill(0));
    pairs
        .filter((p) => p.value > largest * 1e-9)
        .sort((a, b) => b.value - a.value)
        .slice(0, DIMENSIONS)
        .forEach(({ value, vector }, axis) => {
            const column = Array.from(vector, (v) => v * Math.sqrt(value));
            const min = column.reduce((a, b) => Math.min(a, b));
            const max = column.reduce((a, b) => Math.max(a, b));
            column.forEach((x, i) => {
                points[i][axis] = max > min ? (2 * x - min - max) / (max - min) : 0;
            });
        });
    return points;
}

/** Full eigendecomposition. Time grows with the cube of the number of points. */
export function mds(distances) {
    const n = distances.length;
    if (n < 2) throw new Error('at least 2 sequences are needed');
    const evd = symmetricEigen(centre(distances));
    const vectors = evd.eigenvectorMatrix;
    return toPoints(n, evd.realEigenvalues.map((value, index) => ({ value, vector: vectors.getColumn(index) })));
}

const dot = (a, b) => {
    let sum = 0;
    for (let i = 0; i < a.length; i++) sum += a[i] * b[i];
    return sum;
};

const addScaled = (target, factor, source) => {
    for (let i = 0; i < target.length; i++) target[i] += factor * source[i];
};

/**
 * The same result computing only the largest eigenpairs (Lanczos with full
 * reorthogonalisation). Time grows with the square, for large selections.
 * onStep receives the number of steps done.
 */
export function mdsLargest(distances, onStep) {
    const n = distances.length;
    if (n <= 200) return mds(distances);

    // The centred matrix, flat.
    const b = new Float64Array(n * n);
    const rowTotals = Array.from(distances, (row) => row.reduce((sum, d) => sum + d * d, 0));
    const mean = rowTotals.reduce((a, c) => a + c, 0) / (n * n);
    for (let i = 0; i < n; i++) {
        for (let j = 0; j < n; j++) {
            b[i * n + j] = -0.5 * (distances[i][j] ** 2 - rowTotals[i] / n - rowTotals[j] / n + mean);
        }
    }

    let seed = 1;
    const random = () => (seed = (seed * 48271) % 2147483647) / 2147483647 - 0.5;
    const basis = [];
    const orthonormal = (vector) => {
        for (let pass = 0; pass < 2; pass++) {
            for (const q of basis) addScaled(vector, -dot(vector, q), q);
        }
        const norm = Math.sqrt(dot(vector, vector));
        if (norm > 1e-10) for (let i = 0; i < n; i++) vector[i] /= norm;
        return norm;
    };

    let q = Float64Array.from({ length: n }, random);
    orthonormal(q);
    const alpha = [];
    const beta = [];
    const limit = Math.min(n, 400);
    for (;;) {
        basis.push(q);
        const w = new Float64Array(n);
        for (let i = 0; i < n; i++) {
            let sum = 0;
            for (let j = 0, at = i * n; j < n; j++, at++) sum += b[at] * q[j];
            w[i] = sum;
        }
        alpha.push(dot(q, w));
        let norm = orthonormal(w);
        const steps = basis.length;
        onStep?.(steps);

        if (steps >= limit || (steps >= 20 && steps % 10 === 0)) {
            const tridiagonal = Array.from({ length: steps }, (_, i) =>
                Array.from({ length: steps }, (_, j) => {
                    if (i === j) return alpha[i];
                    return Math.abs(i - j) === 1 ? beta[Math.min(i, j)] : 0;
                }));
            const evd = symmetricEigen(tridiagonal);
            const small = evd.eigenvectorMatrix;
            const ritz = evd.realEigenvalues
                .map((value, index) => ({ value, column: small.getColumn(index) }))
                .sort((x, y) => y.value - x.value)
                .slice(0, DIMENSIONS);
            const scale = Math.abs(ritz[0].value);
            const converged = ritz.every((r) => Math.abs(norm * r.column[steps - 1]) <= 1e-7 * scale);
            if (converged || steps >= limit) {
                return toPoints(n, ritz.map(({ value, column }) => {
                    const vector = new Float64Array(n);
                    column.forEach((weight, k) => addScaled(vector, weight, basis[k]));
                    return { value, vector };
                }));
            }
        }

        if (norm <= 1e-10) {
            // The space found so far is closed: continue from a new direction.
            for (let i = 0; i < n; i++) w[i] = random();
            orthonormal(w);
            norm = 0;
        }
        beta.push(norm);
        q = w;
    }
}

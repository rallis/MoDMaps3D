// Approximated information distance (AID): 1 - shared k-mers / all k-mers.
import { popcount } from './kmer.js';

export function aidDistance(a, b) {
    if (a.k !== b.k) throw new Error('signatures use different k-mer sizes');
    let union = 0;
    for (let i = 0; i < a.bits.length; i++) union += popcount(a.bits[i] | b.bits[i]);
    if (union === 0) return 0;
    return 2 - (a.size + b.size) / union;
}

/** Symmetric N x N matrix. onProgress receives a fraction from 0 to 1. */
export function distanceMatrix(signatures, onProgress) {
    const n = signatures.length;
    const matrix = Array.from({ length: n }, () => new Float64Array(n));
    const pairs = (n * (n - 1)) / 2;
    let done = 0;
    for (let i = 0; i < n; i++) {
        for (let j = i + 1; j < n; j++) {
            matrix[i][j] = matrix[j][i] = aidDistance(signatures[i], signatures[j]);
        }
        done += n - i - 1;
        if (onProgress && pairs) onProgress(done / pairs);
    }
    return matrix;
}

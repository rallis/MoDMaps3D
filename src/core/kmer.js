// Which of the 4^k k-mers occur in a sequence, stored as one bit per k-mer.
import { cleanSequence } from './sequence.js';

export const MIN_K = 2;
export const MAX_K = 12;

const CODE = { A: 0, C: 1, G: 2, T: 3 };

export function popcount(x) {
    x -= (x >>> 1) & 0x55555555;
    x = (x & 0x33333333) + ((x >>> 2) & 0x33333333);
    return Math.imul((x + (x >>> 4)) & 0x0f0f0f0f, 0x01010101) >>> 24;
}

export function kmerSignature(sequence, k) {
    if (!Number.isInteger(k) || k < MIN_K || k > MAX_K) {
        throw new Error(`k-mer size must be an integer from ${MIN_K} to ${MAX_K}`);
    }
    const clean = cleanSequence(sequence);
    const total = 4 ** k;
    const mask = total - 1;
    const bits = new Uint32Array(Math.ceil(total / 32));
    let code = 0;
    let size = 0;
    for (let i = 0; i < clean.length; i++) {
        code = ((code << 2) | CODE[clean[i]]) & mask;
        if (i >= k - 1) {
            const word = code >>> 5;
            const bit = 1 << (code & 31);
            if (!(bits[word] & bit)) {
                bits[word] |= bit;
                size++;
            }
        }
    }
    return { k, size, bits };
}

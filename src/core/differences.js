// Distances from k-mer differences (pipeline/step8_differences.py): each sequence
// is stored as what it lacks of a typical sequence's k-mers and what it has
// beyond them. Both lists are sorted.

/** Sequences per file. */
export const PART = 500;

function reader(bytes) {
    let at = 0;
    return {
        get done() {
            return at >= bytes.length;
        },
        number() {
            let value = 0;
            for (let shift = 0; ; shift += 7) {
                if (at >= bytes.length) throw new Error('the distance data ends early');
                const byte = bytes[at++];
                value |= (byte & 127) << shift;
                if (byte < 128) return value;
            }
        },
        /** `length` numbers stored as the steps between them. */
        list(length) {
            const out = new Int32Array(length);
            let last = 0;
            for (let i = 0; i < length; i++) out[i] = last += this.number();
            return out;
        },
    };
}

export function decodeReference(bytes, size) {
    return reader(bytes).list(size);
}

/** [{removed, added}] of the sequences in one part. */
export function decodePart(bytes) {
    const from = reader(bytes);
    const out = [];
    while (!from.done) {
        const removed = from.number();
        const added = from.number();
        out.push({ removed: from.list(removed), added: from.list(added) });
    }
    return out;
}

/** How many numbers two sorted lists share. */
function shared(a, b) {
    let i = 0;
    let j = 0;
    let count = 0;
    while (i < a.length && j < b.length) {
        const x = a[i];
        const y = b[j];
        if (x === y) count++;
        if (x <= y) i++;
        if (y <= x) j++;
    }
    return count;
}

/**
 * 1 - shared k-mers / all k-mers, as aidDistance gives from full signatures.
 * `typical` is the number of k-mers of the typical sequence.
 */
export function differenceDistance(a, b, typical) {
    const sizeA = typical - a.removed.length + a.added.length;
    const sizeB = typical - b.removed.length + b.added.length;
    const missing = a.removed.length + b.removed.length - shared(a.removed, b.removed);
    const both = typical - missing + shared(a.added, b.added);
    const all = sizeA + sizeB - both;
    return all ? 1 - both / all : 0;
}

/** The symmetric matrix among `sequences`. */
export function differenceMatrix(sequences, typical) {
    const n = sequences.length;
    const matrix = Array.from({ length: n }, () => new Float64Array(n));
    for (let i = 0; i < n; i++) {
        for (let j = i + 1; j < n; j++) {
            matrix[i][j] = matrix[j][i] = differenceDistance(sequences[i], sequences[j], typical);
        }
    }
    return matrix;
}

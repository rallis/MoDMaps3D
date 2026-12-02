// Reading the published distance matrices in dists/.
import { distanceLocation } from './catalog.js';

const BLOCK = 100;

/** One value of a published matrix. One file uses Mathematica's 7.9*^-6. */
export const parseDistance = (text) => Number(String(text).trim().replace('*^', 'e'));

/**
 * The 1-based matrix row of a point. The Index label counts from 1 in most
 * maps and from 0 in some.
 */
export function matrixRows(map) {
    const index = map.points.map((_, i) => parseInt(map.label(i, 'Index'), 10));
    const base = index.reduce((a, b) => Math.min(a, b));
    return index.map((value) => value - base + 1);
}

/** The files needed for the distances among the given rows of an N x N matrix. */
export function submatrixFiles(folder, rows, size) {
    const blocks = [...new Set(rows.map((row) => Math.floor((row - 1) / BLOCK)))].sort((a, b) => a - b);
    const files = [];
    blocks.forEach((a, i) => {
        for (const b of blocks.slice(i)) {
            files.push({ a, b, url: distanceLocation(folder, a * BLOCK + 1, b * BLOCK + 1, size).url });
        }
    });
    return files;
}

/**
 * The matrix among `rows`, in their order. `texts` maps each file URL to its
 * contents.
 */
export function assembleSubmatrix(folder, rows, size, texts) {
    const matrix = Array.from({ length: rows.length }, () => new Float64Array(rows.length));
    const lines = new Map();
    for (let i = 0; i < rows.length; i++) {
        for (let j = i + 1; j < rows.length; j++) {
            const { url, line } = distanceLocation(folder, rows[i], rows[j], size);
            if (!lines.has(url)) lines.set(url, texts.get(url).trim().split('\n'));
            const value = parseDistance(lines.get(url)[line]);
            if (!Number.isFinite(value)) throw new Error(`unreadable distance in ${url}`);
            matrix[i][j] = matrix[j][i] = value;
        }
    }
    return matrix;
}

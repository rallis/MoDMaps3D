// Closest pairs between parts of a map, off the main thread: a large view takes
// minutes. Differences are compared as they are needed, so no matrix is held.
import { differenceDistance } from '../core/differences.js';
import { assembleSubmatrix } from '../core/distances.js';
import { closestLinks } from '../core/hulls.js';

self.onmessage = ({ data: { pieces, differences, published } }) => {
    try {
        let between;
        if (differences) {
            const { sequences, typical } = differences;
            between = (i, j) => differenceDistance(sequences[i], sequences[j], typical);
        } else {
            const { folder, rows, size, texts } = published;
            const matrix = assembleSubmatrix(folder, rows, size, texts);
            between = (i, j) => matrix[i][j];
        }
        // Each pair of points in different parts is compared once.
        const count = pieces.reduce((sum, p) => sum + p.length, 0);
        const total = pieces.reduce((sum, p) => sum + p.length * (count - p.length), 0) / 2;
        let done = 0;
        let shown = 0;
        const pairs = closestLinks(pieces, (i, j) => {
            if (++done / total >= shown + 0.01) {
                shown = done / total;
                self.postMessage({ type: 'progress', fraction: shown });
            }
            return between(i, j);
        });
        self.postMessage({ type: 'done', pairs });
    } catch (error) {
        const message = error instanceof RangeError ? 'This is more than the browser can hold. Open a smaller group.' : error.message;
        self.postMessage({ type: 'error', message });
    }
};

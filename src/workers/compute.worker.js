// Distances and MDS off the main thread, so the page stays responsive.
import { distanceMatrix } from '../core/distance.js';
import { centre, mds } from '../core/mds.js';

self.onmessage = ({ data: { signatures, offline } }) => {
    try {
        let reported = 0;
        const distances = distanceMatrix(signatures, (fraction) => {
            if (fraction - reported >= 0.01 || fraction === 1) {
                reported = fraction;
                self.postMessage({ type: 'progress', fraction });
            }
        });
        if (offline) {
            self.postMessage({ type: 'done', centred: centre(distances.map((row) => Array.from(row))) });
        } else {
            self.postMessage({ type: 'mds' });
            self.postMessage({ type: 'done', points: mds(distances) });
        }
    } catch (error) {
        self.postMessage({ type: 'error', message: error.message });
    }
};

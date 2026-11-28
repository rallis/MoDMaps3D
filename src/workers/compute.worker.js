// Distances and MDS off the main thread, so the page stays responsive.
// Send { signatures, offline } to build from sequences, or { distances } when
// the matrix is already known.
import { distanceMatrix } from '../core/distance.js';
import { centre, mds, mdsLargest } from '../core/mds.js';

self.onmessage = ({ data: { signatures, offline, distances: known } }) => {
    try {
        if (known) {
            self.postMessage({ type: 'done', points: mdsLargest(known, (step) => self.postMessage({ type: 'step', step })) });
            return;
        }
        let reported = 0;
        const distances = distanceMatrix(signatures, (fraction) => {
            if (fraction - reported >= 0.01 || fraction === 1) {
                reported = fraction;
                self.postMessage({ type: 'progress', fraction });
            }
        });
        if (offline) {
            self.postMessage({ type: 'done', centred: centre(distances) });
        } else {
            self.postMessage({ type: 'mds' });
            self.postMessage({ type: 'done', points: mds(distances) });
        }
    } catch (error) {
        self.postMessage({ type: 'error', message: error.message });
    }
};

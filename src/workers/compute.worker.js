// Distances and MDS off the main thread, so the page stays responsive.
// Send { signatures, offline } to build from sequences, or { published } to
// build from downloaded matrix files; the latter reports each phase it enters.
import { distanceMatrix } from '../core/distance.js';
import { assembleSubmatrix } from '../core/distances.js';
import { centre, mds, mdsLargest } from '../core/mds.js';

self.onmessage = ({ data: { signatures, offline, published } }) => {
    try {
        if (published) {
            const { folder, rows, size, texts } = published;
            self.postMessage({ type: 'phase', phase: 'assembling' });
            const distances = assembleSubmatrix(folder, rows, size, texts);
            self.postMessage({ type: 'phase', phase: 'preparing' });
            const points = mdsLargest(distances, (step) => self.postMessage({ type: 'step', step }));
            self.postMessage({ type: 'done', points });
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

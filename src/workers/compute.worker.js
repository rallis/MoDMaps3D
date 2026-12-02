// Distances and MDS off the main thread, so the page stays responsive.
// Send { signatures } to build from sequences, or { published } to
// build from downloaded matrix files; the latter reports each phase it enters.
import { distanceMatrix } from '../core/distance.js';
import { assembleSubmatrix } from '../core/distances.js';
import { differenceMatrix } from '../core/differences.js';
import { mds, mdsLargest } from '../core/mds.js';

const FULL_MDS_UP_TO = 2000;

self.onmessage = ({ data: { signatures, published } }) => {
    try {
        if (published) {
            const { differences, folder, rows, size, texts } = published;
            self.postMessage({ type: 'phase', phase: 'assembling' });
            const distances = differences
                ? differenceMatrix(differences.sequences, differences.typical)
                : assembleSubmatrix(folder, rows, size, texts);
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
        self.postMessage({ type: 'mds' });
        // The full method as before for smaller maps, so their results stay the same;
        // above that it is too slow, and only the largest axes are computed.
        const points = distances.length > FULL_MDS_UP_TO ? mdsLargest(distances) : mds(distances);
        self.postMessage({ type: 'done', points });
    } catch (error) {
        self.postMessage({ type: 'error', message: error.message });
    }
};

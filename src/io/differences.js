// Reading dists/<folder> of k-mer differences.
import { decodePart, decodeReference, PART } from '../core/differences.js';

async function unzipped(url, signal) {
    const response = await fetch(url, { signal });
    if (!response.ok) throw new Error(`${url}: status ${response.status}`);
    const stream = response.body.pipeThrough(new DecompressionStream('gzip'));
    return new Uint8Array(await new Response(stream).arrayBuffer());
}

// Asked for by every map of the folder, so read once.
const heads = new Map();

function head(folder) {
    if (!heads.has(folder)) {
        heads.set(folder, (async () => {
            const response = await fetch(`dists/${folder}/index.json`);
            if (!response.ok) throw new Error(`dists/${folder}/index.json: status ${response.status}`);
            const index = await response.json();
            if (index.format !== 'kmer-differences' || index.version !== 1 || index.block !== PART) {
                throw new Error('these distances are in a form this page does not read');
            }
            const text = new TextDecoder().decode(await unzipped(`dists/${folder}/accessions.bin`));
            const rows = new Map(text.trim().split('\n').map((accession, i) => [accession, i + 1]));
            return { index, rows };
        })());
        // A failure is not remembered: the next time may work.
        heads.get(folder).catch(() => heads.delete(folder));
    }
    return heads.get(folder);
}

/**
 * { size, rows } of the points of `map` in the folder, by accession, or null if
 * some point is not there.
 */
export async function differenceRows(map, folder) {
    const { index, rows } = await head(folder);
    const found = map.points.map((_, i) => rows.get(String(map.label(i, 'Acc')).split('.')[0]));
    return found.includes(undefined) ? null : { size: index.count, rows: found };
}

/** The parts holding the given rows. */
export const partsOf = (rows) => [...new Set(rows.map((row) => Math.floor((row - 1) / PART)))].sort((a, b) => a - b);

/**
 * { typical, sequences } for the rows, in their order. onProgress(done, total)
 * counts the parts.
 */
export async function loadDifferences(folder, rows, { signal, onProgress } = {}) {
    const { index } = await head(folder);
    const reference = decodeReference(await unzipped(`dists/${folder}/reference.bin`, signal), index.reference);
    const wanted = partsOf(rows);
    const parts = new Map();
    let next = 0;
    async function worker() {
        while (next < wanted.length) {
            const part = wanted[next++];
            const url = `dists/${folder}/part-${String(part).padStart(5, '0')}.bin`;
            parts.set(part, decodePart(await unzipped(url, signal)));
            onProgress?.(parts.size, wanted.length);
        }
    }
    await Promise.all(Array.from({ length: 8 }, worker));
    const sequences = rows.map((row) => parts.get(Math.floor((row - 1) / PART))[(row - 1) % PART]);
    return { typical: reference.length, sequences };
}

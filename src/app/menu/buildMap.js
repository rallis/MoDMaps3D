// Builds a map from groups of accession numbers and FASTA files, whole or in fragments.
import { kmerSignature } from '../../core/kmer.js';
import { parseFasta, parseFastaRecords } from '../../core/sequence.js';
import { fragmentRanges } from '../../core/fragments.js';
import { fileText } from './localFiles.js';
import { NcbiClient } from '../../io/ncbi.js';
import { saveMap } from '../../io/mapStore.js';
import { putMap } from '../../io/selectionStore.js';
import { mapFromDataset, serializeMapJson } from '../../core/mapFile.js';

export const MIN_SEQUENCES = 5;
/** With splitting on, a map is not built above this: it is easy to ask for millions of fragments. */
export const MAX_FRAGMENT_POINTS = 10000;
/** Letters of fetched sequences held for saving; a browser tab cannot hold a whole large genome. */
export const MAX_KEPT_BASES = 500e6;

export const accessionList = (text) => String(text).split(/[,\s]+/).filter(Boolean);

export async function sequenceInfo(accession, { k, taxonomy, file, client }) {
    const parsed = file ? parseFasta(await file.text()) : await client.fasta(accession);
    const signature = kmerSignature(parsed.sequence, k);
    if (!signature.size) throw new Error(`No ${k}-mers in the sequence of ${accession}`);
    return {
        signature,
        info: {
            accession_number: accession,
            header: parsed.header,
            sequence_length: parsed.sequence.length,
            taxa_info: taxonomy && !file ? await client.taxonomy(accession) : '',
        },
    };
}

function compute(signatures, onProgress, signal) {
    signal?.throwIfAborted();
    const worker = new Worker(new URL('../../workers/compute.worker.js', import.meta.url), { type: 'module' });
    return new Promise((resolve, reject) => {
        signal?.addEventListener('abort', () => reject(signal.reason), { once: true });
        worker.onmessage = ({ data }) => {
            if (data.type === 'progress') onProgress('Computing distances', data.fraction);
            else if (data.type === 'mds') onProgress('Computing 3D coordinates (MDS)', null);
            else if (data.type === 'error') reject(new Error(data.message));
            else resolve(data);
        };
        worker.onerror = (e) => reject(new Error(e.message || 'the computation failed'));
        worker.postMessage({ signatures });
    }).finally(() => worker.terminate());
}

/**
 * Stores a built map and returns its id. A map too large for localStorage goes
 * to IndexedDB, so that a long run is not lost.
 */
export async function keepMap(map) {
    try {
        return saveMap(map);
    } catch {
        const id = `sel-big-${Date.now().toString(36)}`;
        await putMap(id, serializeMapJson(map));
        return id;
    }
}

/** The sequences in a FASTA file, as `records` says to treat several of them. */
async function fileRecords({ file, path }, records) {
    let found;
    try {
        found = parseFastaRecords(await fileText(file));
    } catch (e) {
        throw new Error(`Could not read ${path}: ${e.message}`);
    }
    if (!found.length) throw new Error(`No sequence in ${path}`);
    const fileName = path.split('/').pop();
    if (records === 'join' && found.length > 1) {
        return [{ header: `${fileName} (${found.length} records joined)`, sequence: found.map((r) => r.sequence).join('') }];
    }
    const kept = records === 'first' ? found.slice(0, 1) : found;
    return kept.map((r) => ({ header: r.header || fileName, sequence: r.sequence }));
}

const range = (start, end) => `${start.toLocaleString('en-US')}-${end.toLocaleString('en-US')}`;

/**
 * groups: [{ name, color, accession_numbers, files?, split? }].
 *   files: [{ file, path }] from this computer.
 *   split: has a key 'ncbi:<accession>' or 'file:<path>' for each sequence to
 *          cut into fragments of fragmentSize bp.
 * leftover: what to do with a short last piece; see fragmentRanges.
 * records: a FASTA file with several sequences gives 'each' a point, has them
 *          'join'ed, or only its 'first' one used.
 * Accessions named fastaFileN are read from `files` (of the whole map), in order.
 * Resolves to { map, empty }: empty counts fragments left out for having no k-mers.
 * fetched: accession -> { header, sequence, taxonomy? }. Sequences found here are
 *          not asked of NCBI again, and those that are fetched are added to it.
 * Aborting `signal` stops the downloads and the computation.
 */
export async function buildMap({
    groups, k, taxonomy, description = 'user-built map', files = [],
    fragmentSize = 100000, leftover = 'drop', records = 'each', fetched = new Map(),
}, onProgress = () => {}, signal = undefined) {
    const inputs = groups.flatMap((g, group) => [
        ...g.accession_numbers.map((accession) => ({ group, accession, key: `ncbi:${accession}` })),
        ...(g.files ?? []).map((local) => ({ group, local, key: `file:${local.path}` })),
    ]);
    for (const input of inputs) {
        if (input.key in (groups[input.group].split ?? {})) input.size = Number(fragmentSize);
    }
    const splitting = inputs.some((input) => input.size !== undefined);
    const tooFew = (n) => new Error(`Found ${n} point${n === 1 ? '' : 's'}. A map needs at least ${MIN_SEQUENCES}: add sequences, or split long ones into more pieces.`);
    // Each input gives one point unless it is split or a file: say so before fetching anything.
    if (inputs.length < MIN_SEQUENCES && !splitting && !inputs.some((i) => i.local)) throw tooFew(inputs.length);
    // Bad sizes are reported before anything is fetched, too.
    for (const { size } of inputs) if (size !== undefined) fragmentRanges(0, size, leftover);

    const client = new NcbiClient({ signal });
    const perGroup = groups.map(() => []);
    let nextFile = 0;
    let points = 0;
    let empty = 0;
    let kept = [...fetched.values()].reduce((sum, r) => sum + r.sequence.length, 0);
    let paused = Date.now();
    // Says where they come from: files on this computer are not "fetched".
    const fromDisk = inputs.filter((i) => i.local || i.accession.startsWith('fastaFile')
        || (fetched.has(i.accession) && (!taxonomy || fetched.get(i.accession).taxonomy !== undefined))).length;
    let gathering = 'Fetching sequences from NCBI';
    if (fromDisk === inputs.length) gathering = 'Reading sequences';
    else if (fromDisk) gathering = 'Collecting sequences';
    onProgress(`${gathering}: 0 of ${inputs.length}`, 0);

    for (const [done, input] of inputs.entries()) {
        signal?.throwIfAborted();
        const { accession, local, size } = input;
        const upload = accession?.startsWith('fastaFile') ? files[nextFile++] : null;
        if (accession?.startsWith('fastaFile') && !upload) throw new Error(`No file was loaded for ${accession}`);
        let found;
        let taxa = '';
        if (local) found = await fileRecords(local, records);
        else if (upload) found = [parseFasta(await upload.text())];
        else {
            let record = fetched.get(accession);
            if (!record) {
                record = await client.fasta(accession);
                if (kept + record.sequence.length <= MAX_KEPT_BASES) {
                    fetched.set(accession, record);
                    kept += record.sequence.length;
                }
            }
            if (taxonomy) {
                record.taxonomy ??= await client.taxonomy(accession);
                taxa = record.taxonomy;
            }
            found = [record];
        }
        const label = local ? local.path : accession;

        for (const { header, sequence } of found) {
            const ranges = size === undefined ? [{ start: 1, end: sequence.length }] : fragmentRanges(sequence.length, size, leftover);
            const cut = ranges.length > 1;
            points += ranges.length;
            if (splitting && points > MAX_FRAGMENT_POINTS) {
                throw new Error(`More than ${MAX_FRAGMENT_POINTS.toLocaleString()} points: use a larger fragment size or fewer sequences.`);
            }
            for (const [n, { start, end }] of ranges.entries()) {
                const signature = kmerSignature(cut ? sequence.slice(start - 1, end) : sequence, k);
                if (!signature.size) {
                    if (!cut) throw new Error(`No ${k}-mers in the sequence of ${label}`);
                    empty++;
                    continue;
                }
                const where = cut ? `bp ${range(start, end)}` : '';
                perGroup[input.group].push({
                    signature,
                    info: {
                        // Only NCBI records have an accession: it is what links to NCBI.
                        accession_number: local ? '' : accession,
                        header: cut ? `${header.split('|').pop()} [fragment ${n + 1} of ${ranges.length}]` : header,
                        sequence_length: end - start + 1,
                        taxa_info: taxa,
                        source: local || cut ? [label, where].filter(Boolean).join(', ') : '',
                        local: !!local,
                    },
                });
                // Let the page draw, and Stop work, while many fragments are counted.
                if (Date.now() - paused > 100) {
                    await new Promise((resolve) => setTimeout(resolve));
                    signal?.throwIfAborted();
                    paused = Date.now();
                }
            }
        }
        onProgress(`${gathering}: ${done + 1} of ${inputs.length}`, (done + 1) / inputs.length);
    }

    const sequences = perGroup.flat();
    if (sequences.length < MIN_SEQUENCES) throw tooFew(sequences.length);
    const filled = groups
        .map((g, i) => ({ name: g.name, color: g.color, accession_numbers: perGroup[i].map((s) => s.info.accession_number) }))
        .filter((g) => g.accession_numbers.length);
    const result = await compute(sequences.map((s) => s.signature), onProgress, signal);
    const dataset = { description, kmer: k, enable_taxa_info: taxonomy, groups: filled };
    const infos = sequences.map((s) => s.info);
    return { map: mapFromDataset({ ...dataset, points: result.points, all_sequences_info: infos }), empty };
}

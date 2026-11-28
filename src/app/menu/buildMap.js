// Builds a map from groups of accession numbers or uploaded FASTA files.
import { kmerSignature } from '../../core/kmer.js';
import { parseFasta } from '../../core/sequence.js';
import { mapFromDataset } from '../../core/mapFile.js';
import { NcbiClient } from '../../io/ncbi.js';

export const MIN_SEQUENCES = 5;
export const OFFLINE_ABOVE = 2000;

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

function compute(signatures, offline, onProgress) {
    const worker = new Worker(new URL('../../workers/compute.worker.js', import.meta.url), { type: 'module' });
    return new Promise((resolve, reject) => {
        worker.onmessage = ({ data }) => {
            if (data.type === 'progress') onProgress('Computing distances', data.fraction);
            else if (data.type === 'mds') onProgress('Computing 3D coordinates (MDS)', null);
            else if (data.type === 'error') reject(new Error(data.message));
            else resolve(data);
        };
        worker.onerror = (e) => reject(new Error(e.message || 'the computation failed'));
        worker.postMessage({ signatures, offline });
    }).finally(() => worker.terminate());
}

/**
 * groups: [{ name, color, accession_numbers }]. Accessions named fastaFileN
 * are read from `files`, in order.
 * Resolves to { map } or, above the size limit, { offline: { name: content } }.
 */
export async function buildMap({ groups, k, taxonomy, description = 'user-built map', files = [] }, onProgress = () => {}) {
    const filled = groups.filter((g) => g.accession_numbers.length);
    const accessions = filled.flatMap((g) => g.accession_numbers);
    if (accessions.length < MIN_SEQUENCES) {
        throw new Error(`Found ${accessions.length} sequences. Please enter at least ${MIN_SEQUENCES} sequences and try again.`);
    }
    const client = new NcbiClient();
    const sequences = [];
    let nextFile = 0;
    // Says where they come from: uploaded files are not "fetched".
    const uploaded = accessions.filter((a) => a.startsWith('fastaFile')).length;
    let gathering = 'Fetching sequences from NCBI';
    if (uploaded === accessions.length) gathering = 'Reading sequences';
    else if (uploaded) gathering = 'Collecting sequences';
    onProgress(`${gathering}: 0 of ${accessions.length}`, 0);
    for (const [i, accession] of accessions.entries()) {
        const file = accession.startsWith('fastaFile') ? files[nextFile++] : null;
        if (accession.startsWith('fastaFile') && !file) throw new Error(`No file was loaded for ${accession}`);
        sequences.push(await sequenceInfo(accession, { k, taxonomy, file, client }));
        onProgress(`${gathering}: ${i + 1} of ${accessions.length}`, (i + 1) / accessions.length);
    }

    const offline = accessions.length > OFFLINE_ABOVE;
    const result = await compute(sequences.map((s) => s.signature), offline, onProgress);
    const dataset = { description, kmer: k, enable_taxa_info: taxonomy, groups: filled };
    const infos = sequences.map((s) => s.info);
    if (offline) {
        return {
            offline: {
                'dMatrix.json': JSON.stringify(result.centred),
                'dataset.json': JSON.stringify(dataset),
                'all_sequences_info.json': JSON.stringify(infos),
            },
        };
    }
    return { map: mapFromDataset({ ...dataset, points: result.points, all_sequences_info: infos }) };
}

// The sequences of a build and the settings it was run with, in one zip file,
// so that it can be run again without asking NCBI for anything.
import JSZip from 'jszip';
import { parseFasta } from '../../core/sequence.js';

const FORMAT = 'modmaps3d-sequences';
const SETTINGS = 'modmaps.json';

const toFasta = ({ header, sequence }) => `>${header}\n${(sequence.match(/.{1,70}/g) ?? []).join('\n')}\n`;
const safe = (name) => name.replace(/[^\w.-]/g, '_');

/**
 * run: { k, taxonomy, fragmentSize, leftover, records,
 *        groups: [{ name, color, accession_numbers, files: [{ file, path }], split }] }
 * fetched: accession -> { header, sequence, taxonomy? }, as NCBI gave them.
 * Resolves to a zip as a Uint8Array.
 */
export async function packRun(run, fetched) {
    const zip = new JSZip();
    const ncbi = {};
    const groups = [];
    for (const [g, group] of run.groups.entries()) {
        for (const accession of group.accession_numbers) {
            const found = fetched.get(accession);
            if (!found || Object.hasOwn(ncbi, accession)) continue;
            const file = `ncbi/${Object.keys(ncbi).length + 1}-${safe(accession)}.fasta`;
            zip.file(file, toFasta(found));
            ncbi[accession] = { file, taxonomy: found.taxonomy };
        }
        const files = [];
        for (const [n, { file, path }] of (group.files ?? []).entries()) {
            const stored = `files/${g + 1}-${n + 1}-${safe(file.name)}`;
            zip.file(stored, await file.arrayBuffer());
            files.push({ path, name: file.name, file: stored });
        }
        groups.push({ ...group, files });
    }
    zip.file(SETTINGS, JSON.stringify({ format: FORMAT, version: 1, ...run, groups, ncbi }, null, 2));
    return zip.generateAsync({ type: 'uint8array', compression: 'DEFLATE' });
}

/** The reverse of packRun: resolves to { run, fetched }. */
export async function unpackRun(data) {
    const wrong = new Error('This is not a zip file saved from this page.');
    const zip = await JSZip.loadAsync(data).catch(() => { throw wrong; });
    const text = await zip.file(SETTINGS)?.async('string');
    let saved;
    try {
        saved = JSON.parse(text);
    } catch {
        throw wrong;
    }
    if (saved?.format !== FORMAT || !Array.isArray(saved.groups)) throw wrong;
    const content = async (name, type) => {
        const entry = zip.file(name);
        if (!entry) throw new Error(`The zip file is incomplete: ${name} is missing.`);
        return entry.async(type);
    };
    const fetched = new Map();
    for (const [accession, { file, taxonomy }] of Object.entries(saved.ncbi ?? {})) {
        fetched.set(accession, { ...parseFasta(await content(file, 'string')), taxonomy });
    }
    const groups = [];
    for (const group of saved.groups) {
        const files = [];
        for (const { path, name, file } of group.files ?? []) {
            files.push({ path, file: new File([await content(file, 'uint8array')], name) });
        }
        groups.push({ ...group, files });
    }
    const { k, taxonomy, fragmentSize, leftover, records } = saved;
    return { run: { k, taxonomy, fragmentSize, leftover, records, groups }, fetched };
}

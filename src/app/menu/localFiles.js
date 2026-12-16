// FASTA files from this computer: chosen, from a folder, or dropped. They are
// read in the browser and are not sent anywhere.

const FASTA = /\.(fa|fasta|fna|ffn|frn|fas)(\.gz)?$/i;

const entry = (file, path) => ({ file, path: path || file.webkitRelativePath || file.name });

/**
 * From a folder only FASTA files are taken (by their ending, hidden files not);
 * files picked one by one are all taken.
 * Returns { files: [{ file, path }], skipped }.
 */
export function selectFasta(found) {
    const files = found.filter(({ path }) =>
        !path.includes('/') || (FASTA.test(path) && !path.split('/').some((part) => part.startsWith('.'))));
    files.sort((a, b) => a.path.localeCompare(b.path, undefined, { numeric: true }));
    return { files, skipped: found.length - files.length };
}

export const fromInput = (list) => selectFasta(Array.from(list, (file) => entry(file)));

const asFile = (item) => new Promise((resolve, reject) => item.file(resolve, reject));
const readBatch = (reader) => new Promise((resolve, reject) => reader.readEntries(resolve, reject));

async function walk(item, out) {
    if (item.isFile) {
        out.push(entry(await asFile(item), item.fullPath.replace(/^\//, '')));
        return;
    }
    const reader = item.createReader();
    // A folder is listed a batch at a time, until a batch is empty.
    for (let batch = await readBatch(reader); batch.length; batch = await readBatch(reader)) {
        for (const child of batch) await walk(child, out);
    }
}

export async function fromDrop(dataTransfer) {
    // Both lists are emptied once the drop event is over: take them before waiting.
    const items = Array.from(dataTransfer.items ?? [], (i) => i.webkitGetAsEntry?.()).filter(Boolean);
    const plain = Array.from(dataTransfer.files);
    if (!items.length) return selectFasta(plain.map((file) => entry(file)));
    const found = [];
    for (const item of items) await walk(item, found);
    return selectFasta(found);
}

export async function fileText(file) {
    if (!/\.gz$/i.test(file.name)) return file.text();
    return new Response(file.stream().pipeThrough(new DecompressionStream('gzip'))).text();
}

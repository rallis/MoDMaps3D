// Published maps (fetched) and maps built in this browser (localStorage).
import { parseMap, serializeMapJson } from '../core/mapFile.js';
import { distanceFolder, distanceLocation, findMap, isDifferences } from '../core/catalog.js';
import { differenceDistance } from '../core/differences.js';
import { loadDifferences } from './differences.js';
import { matrixRows, parseDistance } from '../core/distances.js';
import { getMap } from './selectionStore.js';

async function fetchOk(url) {
    const response = await fetch(url);
    if (!response.ok) throw new Error(`${url}: status ${response.status}`);
    return response;
}

/** A map id is a file under maps/ or "local<number>"; never another address. */
export function safeMapId(id) {
    return !!id && !id.includes('..') && !/^[/\\]|[:\\?#]/.test(id);
}

export async function loadMap(id, base = '') {
    if (!safeMapId(id)) throw new Error('that map id is not valid');
    if (/^local\d*$/.test(id)) {
        const text = localStorage.getItem(id);
        if (!text) throw new Error('this map is not stored in this browser');
        return parseMap(text);
    }
    if (/^sel-/.test(id)) {
        const text = await getMap(id);
        if (!text) throw new Error('this map is not stored in this browser');
        return parseMap(text);
    }
    // Published maps are read as JSON, whether asked for by short name or old file name.
    const known = findMap(id);
    // The developer maps in tmp/ were .txt files too: their old names open the JSON.
    id = id.replace(/^(tmp\/[^/]+)\.txt$/, '$1.json');
    // '+' and '=' stay as they are: some file names contain them, and not every static
    // server decodes %2B or %3D.
    const path = known
        ? `json/${known.slug}.json`
        : id.split('/').map((part) => encodeURIComponent(part).replace(/%2B/g, '+').replace(/%3D/g, '=')).join('/');
    return parseMap(await (await fetchOk(`${base}maps/${path}`)).text());
}

export const loadJson = async (url) => (await fetchOk(url)).json();
export const loadText = async (url) => (await fetchOk(url)).text();

export async function loadDistance(folder, a, b, size) {
    if (isDifferences(folder)) {
        const { typical, sequences } = await loadDifferences(folder, [a, b]);
        return a === b ? '0.' : differenceDistance(sequences[0], sequences[1], typical).toFixed(7);
    }
    const { url, line } = distanceLocation(folder, a, b, size);
    const value = parseDistance((await loadText(url)).trim().split('\n')[line]);
    if (!Number.isFinite(value)) throw new Error('no distance stored for these points');
    return String(value);
}

/**
 * Matrices under dists/local/ exist only where someone generated them. A missing
 * file may come back as a web page, so the contents are checked too.
 */
export async function hasMatrix(folder) {
    if (!folder.startsWith('local/')) return true;
    try {
        const response = await fetch(`dists/${folder}/dSubMat_1_100_1_100.txt`);
        return response.ok && (await response.text()).startsWith('0.');
    } catch {
        return false;
    }
}

/** Downloads several files, a few at a time. onProgress(done, total). */
export async function loadTexts(urls, { signal, onProgress } = {}) {
    const texts = new Map();
    let next = 0;
    async function worker() {
        while (next < urls.length) {
            const url = urls[next++];
            const response = await fetch(url, { signal });
            if (!response.ok) throw new Error(`${url}: status ${response.status}`);
            texts.set(url, await response.text());
            onProgress?.(texts.size, urls.length);
        }
    }
    await Promise.all(Array.from({ length: 8 }, worker));
    return texts;
}

/**
 * Selection maps saved before the origin was recorded: find the published map
 * with the same title whose points they are (same Index and accession).
 */
export async function recoverOrigin(map) {
    const title = map.caption.split('#')[0].replace(/ \(selection\)$/, '');
    const index = await loadJson('maps/json/index.json');
    for (const { slug } of index.filter((entry) => entry.subject === title && distanceFolder(entry.slug) && !isDifferences(distanceFolder(entry.slug)))) {
        const published = await loadMap(slug);
        const rows = matrixRows(published);
        const at = new Map(published.points.map((_, i) => [published.label(i, 'Index'), i]));
        const matches = map.points.map((_, i) => {
            const j = at.get(map.label(i, 'Index'));
            return j !== undefined && published.label(j, 'Acc') === map.label(i, 'Acc') ? j : -1;
        });
        if (!matches.includes(-1)) return { map: slug, size: published.size, rows: matches.map((j) => rows[j]) };
    }
    return null;
}

/** Stores a built map and returns its id. */
export function saveMap(map) {
    const id = `local${Date.now()}`;
    try {
        localStorage.setItem(id, serializeMapJson(map));
    } catch {
        throw new Error('The map does not fit in browser storage. Clear this site\'s data and try again.');
    }
    return id;
}

/** URL parameters, decoded, with '+' kept as it is (some map names contain it). */
export function queryParams(search = window.location.search) {
    const params = {};
    for (const pair of search.replace(/^\?/, '').split('&').filter(Boolean)) {
        const [key, ...rest] = pair.split('=');
        let value = rest.join('=');
        try {
            value = decodeURIComponent(value);
        } catch {
            // keep the raw text
        }
        params[key] = value;
    }
    return params;
}

// Published maps (fetched) and maps built in this browser (localStorage).
import { parseMap, serializeMapJson } from '../core/mapFile.js';
import { distanceLocation, findMap } from '../core/catalog.js';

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
    // Published maps are read as JSON, whether asked for by short name or old file name.
    const known = findMap(id);
    // '+' stays as it is: some file names contain it, and static servers do not decode %2B.
    const path = known
        ? `json/${known.slug}.json`
        : id.split('/').map((part) => encodeURIComponent(part).replace(/%2B/g, '+')).join('/');
    return parseMap(await (await fetchOk(`${base}maps/${path}`)).text());
}

export const loadJson = async (url) => (await fetchOk(url)).json();
export const loadText = async (url) => (await fetchOk(url)).text();

export async function loadDistance(folder, a, b, size) {
    const { url, line } = distanceLocation(folder, a, b, size);
    return (await loadText(url)).trim().split('\n')[line]?.trim();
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

// A photo of the species behind a sequence, from Wikipedia (no key needed).
// Google Images cannot be embedded without a registered API key.

const SUMMARY = 'https://en.wikipedia.org/api/rest_v1/page/summary/';
const cache = new Map();

/**
 * Names to try, most precise first, from texts such as
 * "mitochondrion Homo sapiens (human)" or "NC_1.1 Gadus morhua mitochondrion, complete genome".
 */
export function speciesNames(text) {
    const cleaned = String(text ?? '')
        .replace(/\([^)]*\)/g, ' ')
        .replace(/\b(mitochondrion|mitochondrial|chloroplast|plastid|apicoplast|kinetoplast)\b/gi, ' ');
    const match = /\b([A-Z][a-z]+) ([a-z][a-z-]+)(?: (?!complete|genome|partial|sequence|isolate|strain|voucher|chromosome|plasmid|virus|ssp|sp|var|subsp)([a-z][a-z-]+))?/.exec(cleaned);
    if (!match || ['virus', 'sp', 'complete', 'genome'].includes(match[2])) return [];
    const [, genus, species, subspecies] = match;
    const binomial = `${genus} ${species}`;
    return subspecies ? [`${binomial} ${subspecies}`, binomial] : [binomial];
}

async function lookUp(names) {
    for (const name of names) {
        const response = await fetch(SUMMARY + encodeURIComponent(name.replace(/ /g, '_')));
        if (response.status === 404) continue; // try the less precise name
        if (!response.ok) throw new Error(`status ${response.status}`);
        const page = await response.json();
        // A page without a photo is an answer: a relative's photo would mislead.
        const src = page.type === 'standard' ? page.thumbnail?.source : null;
        // Only Wikimedia's own image hosts (thumb., upload.).
        return /^https:\/\/[a-z]+\.wikimedia\.org\//.test(src ?? '')
            ? { src, title: page.title, page: page.content_urls?.desktop?.page }
            : null;
    }
    return null;
}

/** { src, title, page } or null. Answers are remembered for the visit. */
export function speciesPhoto(text) {
    const names = speciesNames(text);
    if (!names.length) return Promise.resolve(null);
    const key = names[0];
    if (!cache.has(key)) {
        cache.set(key, lookUp(names).catch(() => {
            cache.delete(key); // offline or throttled: try again later
            return null;
        }));
    }
    return cache.get(key);
}

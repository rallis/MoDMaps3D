// Common browser setup: NCBI is faked, analytics is blocked, and any uncaught
// page error fails the test.
const base = require('@playwright/test');

// Deterministic made-up sequence for an accession number.
function fakeSequence(accession, length = 2000) {
    let seed = 2166136261;
    for (const char of accession) {
        seed = Math.imul(seed ^ char.charCodeAt(0), 16777619) >>> 0;
    }
    let out = '';
    for (let i = 0; i < length; i++) {
        seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0;
        out += 'ACGT'[seed >>> 30];
    }
    return out;
}

const test = base.test.extend({
    page: async ({ context, page }, use) => {
        const errors = [];
        page.on('pageerror', (error) => errors.push(error.message));

        await context.route(/googletagmanager\.com|google-analytics\.com/, (route) => route.abort());
        // No photos unless a test provides them: tests do not call Wikipedia.
        await context.route(/wikipedia\.org|wikimedia\.org/, (route) =>
            route.fulfill({ status: 404, headers: { 'Access-Control-Allow-Origin': '*' } }));
        await context.route(/eutils\.ncbi\.nlm\.nih\.gov/, (route) => {
            const url = new URL(route.request().url());
            const id = url.searchParams.get('id').trim();
            const headers = { 'Access-Control-Allow-Origin': '*' };
            if (url.searchParams.get('retmode') === 'xml') {
                return route.fulfill({ headers, body: '<GBSeq_taxonomy>Eukaryota; Fake</GBSeq_taxonomy>' });
            }
            const sequence = fakeSequence(id).match(/.{1,70}/g).join('\n');
            return route.fulfill({ headers, body: `>${id} fake sequence\n${sequence}\n` });
        });
        // The app spaces NCBI requests by 400 ms; there is no NCBI here.
        await page.addInitScript(() => {
            const original = window.setTimeout;
            window.setTimeout = (fn, ms, ...args) => original(fn, ms === 400 ? 0 : ms, ...args);
        });

        await use(page);
        base.expect(errors, 'uncaught page errors').toEqual([]);
    },
});

module.exports = { test, expect: base.expect, fakeSequence };

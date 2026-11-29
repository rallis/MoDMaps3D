import { test } from 'node:test';
import assert from 'node:assert';
import { gunzipSync } from 'node:zlib';
import { readFileSync } from 'node:fs';
import { decodePart, decodeReference, differenceDistance, differenceMatrix } from '../../src/core/differences.js';
import { CATALOG, isDifferences } from '../../src/core/catalog.js';

test('numbers are read as steps in 7-bit groups', () => {
    assert.deepStrictEqual([...decodeReference(new Uint8Array([5, 4, 172, 2]), 3)], [5, 9, 309]);
    const [first, second] = decodePart(new Uint8Array([2, 1, 5, 4, 2, 0, 0]));
    assert.deepStrictEqual([[...first.removed], [...first.added]], [[5, 9], [2]]);
    assert.deepStrictEqual([second.removed.length, second.added.length], [0, 0]);
});

test('the distance equals the one from the full sets of k-mers', () => {
    const typical = [1, 2, 3, 4, 5, 6, 7, 8];
    const of = (removed, added) => ({ removed, added });
    const set = ({ removed, added }) => new Set([...typical.filter((k) => !removed.includes(k)), ...added]);
    const cases = [of([], []), of([1, 2], [9]), of([2, 3], [9, 10]), of(typical, [20]), of([], [9, 10, 11])];
    for (const a of cases) {
        for (const b of cases) {
            const [x, y] = [set(a), set(b)];
            const both = [...x].filter((k) => y.has(k)).length;
            const expected = 1 - both / (x.size + y.size - both);
            assert.ok(Math.abs(differenceDistance(a, b, typical.length) - expected) < 1e-12);
        }
    }
    assert.strictEqual(differenceMatrix(cases.slice(0, 2), typical.length)[1][0], differenceDistance(cases[0], cases[1], 8));
});

test('every human map has its sequences in the published differences', () => {
    const folder = new URL('../../dists/human-mtdna-2026/', import.meta.url);
    const known = new Set(gunzipSync(readFileSync(new URL('accessions.bin', folder))).toString().trim().split('\n'));
    for (const { slug } of CATALOG.filter((m) => isDifferences(m.distances))) {
        const map = JSON.parse(readFileSync(new URL(`../../maps/json/${slug}.json`, import.meta.url), 'utf8'));
        const column = map.labels.indexOf('Acc');
        const missing = map.points.filter((p) => !known.has(String(p[1][column]).split('.')[0]));
        assert.strictEqual(missing.length, 0, `${slug}: ${missing.length} points not found`);
    }
});

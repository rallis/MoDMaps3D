import { test } from 'node:test';
import assert from 'node:assert';
import { createRequire } from 'node:module';
import { assembleSubmatrix, matrixRows, parseDistance, submatrixFiles } from '../../src/core/distances.js';
import { mds, mdsLargest } from '../../src/core/mds.js';
import { parseMapJson } from '../../src/core/mapFile.js';
import { subsetMap, selectionId } from '../../src/core/subset.js';
import { combine, pointInPolygon } from '../../src/core/selection.js';
import { sourceQualifiers } from '../../src/core/genbank.js';
import { findMap } from '../../src/core/catalog.js';

const require = createRequire(import.meta.url);
const { read, publishedMatrix, correlation } = require('../helpers');
const load = (slug) => parseMapJson(read(`maps/json/${slug}.json`));

test('Mathematica notation is read', () => {
    assert.strictEqual(parseDistance('7.9*^-6'), 7.9e-6);
});

test('a sub-matrix matches the full matrix', () => {
    const rows = [1, 5, 100, 101, 148];
    const files = submatrixFiles('primates', rows, 148);
    const texts = new Map(files.map((f) => [f.url, read(f.url)]));
    const sub = assembleSubmatrix('primates', rows, 148, texts);
    const full = publishedMatrix('primates', 148);
    rows.forEach((a, i) => rows.forEach((b, j) => assert.strictEqual(sub[i][j], full[a - 1][b - 1])));
});

test('matrix rows are right for a map that numbers its points from 0', () => {
    const map = load('protists-ptdna-2016-211');
    const rows = matrixRows(map);
    assert.strictEqual(Math.min(...rows), 1);
    const folder = findMap('protists-ptdna').distances;
    const files = submatrixFiles(folder, rows, map.size);
    const points = mds(assembleSubmatrix(folder, rows, map.size, new Map(files.map((f) => [f.url, read(f.url)]))));
    const r = correlation(map.points.map((p) => p.coords[0]), points.map((p) => p[0]));
    assert.ok(Math.abs(r) > 0.999, `correlation ${r}`);
});

test('the fast MDS agrees with the full one', () => {
    // 300 points in 8 dimensions with clearly different spreads.
    let seed = 7;
    const random = () => (seed = (seed * 48271) % 2147483647) / 2147483647;
    const cloud = Array.from({ length: 300 }, () => Array.from({ length: 8 }, (_, k) => random() * (9 - k)));
    const distances = cloud.map((a) => cloud.map((b) => Math.hypot(...a.map((x, k) => x - b[k]))));
    const full = mds(distances);
    const fast = mdsLargest(distances);
    for (let axis = 0; axis < 5; axis++) {
        const r = correlation(full.map((p) => p[axis]), fast.map((p) => p[axis]));
        assert.ok(Math.abs(r) > 0.99999, `axis ${axis + 1}: ${r}`);
    }
});

test('a subset keeps labels, colours and group order', () => {
    const map = load('primates-2016-148');
    const indices = [0, 1, 40, 41, 42, 43];
    const sub = subsetMap(map, indices, indices.map(() => [0, 0, 0, 0, 0]));
    assert.deepStrictEqual(sub.validate(), []);
    assert.deepStrictEqual(sub.groupSizes, [2, 4]);
    assert.deepStrictEqual(sub.colors, map.colors);
    assert.deepStrictEqual(sub.legendLabels, ['Strepsirrhini (2)', 'Haplorrhini (4)']);
    assert.strictEqual(sub.label(2, 'Acc'), map.label(40, 'Acc'));
    assert.strictEqual(selectionId('a', indices), selectionId('a', indices));
    assert.notStrictEqual(selectionId('a', indices), selectionId('b', indices));
});

test('polygon and selection modes', () => {
    const square = [[0, 0], [10, 0], [10, 10], [0, 10]];
    assert.ok(pointInPolygon([5, 5], square));
    assert.ok(!pointInPolygon([15, 5], square));
    assert.deepStrictEqual(combine([1, 2], [3, 2], 'add'), [1, 2, 3]);
    assert.deepStrictEqual(combine([1, 2], [2], 'remove'), [1]);
    assert.deepStrictEqual(combine([1, 2], [2, 3], 'keep'), [2]);
    assert.deepStrictEqual(combine([1], [3, 2], 'new'), [2, 3]);
});

test('species names are found in sequence titles', async () => {
    const { speciesNames } = await import('../../src/io/photo.js');
    assert.deepStrictEqual(speciesNames('mitochondrion Homo sapiens (human)'), ['Homo sapiens']);
    assert.deepStrictEqual(speciesNames('mitochondrion Homo sapiens neanderthalensis (Neandertal)'),
        ['Homo sapiens neanderthalensis', 'Homo sapiens']);
    assert.deepStrictEqual(speciesNames('NC_002081.1 Gadus morhua mitochondrion, complete genome'), ['Gadus morhua']);
    assert.deepStrictEqual(speciesNames('Set[0]'), []);
});

test('haplogroup details are split into fields', () => {
    const map = load('haplogroups-2016-7430');
    const rows = sourceQualifiers(map.label(0, 'Taxa'));
    const value = (label) => rows.find((r) => r.label === label)?.value;
    assert.strictEqual(value('Haplogroup'), 'L2a1l2a');
    assert.strictEqual(value('Origin'), 'Poland: Warsaw');
    assert.ok(!rows.some((r) => r.value.includes('FEATURES')));
    assert.strictEqual(sourceQualifiers('{Eukaryota  Metazoa}'), null);
});

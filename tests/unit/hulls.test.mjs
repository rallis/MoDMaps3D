import { test } from 'node:test';
import assert from 'node:assert';
import { createRequire } from 'node:module';
import { childGroups, clouds, hierarchy,spanningTree, startPath } from '../../src/core/hulls.js';
import { parseMapJson } from '../../src/core/mapFile.js';

const require = createRequire(import.meta.url);
const { read } = require('../helpers');
const load = (slug) => parseMapJson(read(`maps/json/${slug}.json`));

test('taxonomy: the shared top is skipped, then the sub-groups', () => {
    const tree = hierarchy(load('primates-2016-148'));
    assert.strictEqual(tree.kind, 'taxonomy');
    const path = startPath(tree);
    assert.strictEqual(path.at(-1), 'Primates');
    const { groups } = childGroups(tree, path);
    assert.deepStrictEqual(groups.map((g) => [g.name, g.indices.length]), [['Haplorrhini', 115], ['Strepsirrhini', 33]]);
});

test('haplogroups are a hierarchy by their parts', () => {
    const tree = hierarchy(load('haplogroups-african-2016-1954'));
    assert.strictEqual(tree.kind, 'haplogroup');
    const path = startPath(tree);
    assert.deepStrictEqual(path, ['L']); // every point is an L
    const { groups } = childGroups(tree, path);
    assert.ok(groups.length > 2);
    assert.ok(groups.every((g) => /^L\d+$/.test(g.name)));
});

test('a map without either uses its colour groups; large lists are cut', () => {
    const tree = hierarchy(load('escherichia-2016-40'));
    assert.strictEqual(tree.kind, 'group');
    assert.strictEqual(childGroups(tree, []).groups.length, 2);
    const many = { paths: Array.from({ length: 30 }, (_, i) => [`g${i % 10}`]) };
    const cut = childGroups(many, [], 8);
    assert.strictEqual(cut.groups.length, 8);
    assert.strictEqual(cut.others, 6);
});

test('the highlight colour avoids the colours of the map', async () => {
    const { contrastColor } = await import('../../src/core/colors.js');
    // Human haplogroups: green, blue, red.
    assert.strictEqual(contrastColor(['green', 'blue', 'red']), '#ffe600');
    assert.strictEqual(contrastColor(['green', 'blue', 'red', 'silver']), '#ffe600');
    // Vertebrata already has yellow.
    assert.strictEqual(contrastColor(load('vertebrata-2016-4322').colors), '#ff1fd1');
    // Never a colour of a family the map already uses.
    for (const slug of ['haplogroups-african-2016-1954', 'mammals-2016-872', 'protists-mtdna-2016-117']) {
        assert.strictEqual(contrastColor(load(slug).colors), '#ff1fd1', slug);
    }
});

test('the readable JSON holds the same data, one point per line', async () => {
    const { readableMapJson } = await import('../../src/core/mapFile.js');
    const text = read('maps/json/escherichia-2016-40.json');
    const readable = readableMapJson(text);
    assert.deepStrictEqual(JSON.parse(readable), JSON.parse(text));
    assert.ok(readable.includes('\n  "title": '));
    assert.strictEqual(readable.split('\n').filter((line) => line.startsWith('    [ [')).length, 40);
});

test('separate clusters are wrapped separately', () => {
    const blob = (at) => Array.from({ length: 50 }, (_, i) => [at + (i % 5) / 100, (i % 7) / 100, (i % 3) / 100]);
    const parts = clouds([...blob(-0.8), ...blob(0.8), [0.05, 0.5, 0.5]]);
    assert.deepStrictEqual(parts.map((p) => p.length).sort((a, b) => a - b), [1, 50, 50]); // the stray is kept
    assert.strictEqual(clouds([[0, 0, 0]]).length, 1);
});

test('the spanning tree joins nearest neighbours', () => {
    assert.deepStrictEqual(spanningTree([[0, 0], [10, 0], [1, 0], [11, 0]]), [[0, 2], [2, 1], [1, 3]]);
});

test('closest pairs link the pieces, nearest first', async () => {
    const { closestLinks } = await import('../../src/core/hulls.js');
    const at = [0, 1, 10, 12, 5, 30]; // points on a line
    const links = closestLinks([[0, 1], [2, 3], [4], [5]], (i, j) => Math.abs(at[i] - at[j]));
    assert.deepStrictEqual(links, [{ from: 1, to: 4, length: 4 }, { from: 4, to: 2, length: 5 }, { from: 3, to: 5, length: 18 }]);
});

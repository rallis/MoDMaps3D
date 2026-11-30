// Checks the published data files.
const { test } = require('node:test');
const assert = require('node:assert');
const fs = require('fs');
const path = require('path');
const { ROOT, read, publishedMaps } = require('../helpers');

test('the map list names 22 maps', () => {
    assert.strictEqual(publishedMaps().length, 22);
});

for (const folder of ['maps/refmaps', 'maps/samplemaps']) {
    for (const file of fs.readdirSync(path.join(ROOT, folder)).filter((f) => f.endsWith('.json'))) {
        test(`${folder}/${file} has groups with accession numbers`, () => {
            const data = JSON.parse(read(`${folder}/${file}`));
            assert.ok(data.groups.length > 0);
            for (const group of data.groups) {
                assert.ok(group.name && group.color);
                assert.ok(group.accession_numbers.length > 0);
            }
        });
    }
}

test('every map of the catalog is well formed', async () => {
    const { CATALOG } = await import('../../src/core/catalog.js');
    const { parseMapJson } = await import('../../src/core/mapFile.js');
    for (const { slug } of CATALOG) assert.deepStrictEqual(parseMapJson(read(`maps/json/${slug}.json`)).validate(), [], slug);
});

test('every old file name of 2016 still stands for a map', async () => {
    const { CATALOG, findMap } = await import('../../src/core/catalog.js');
    assert.deepStrictEqual(CATALOG.filter((m) => m.file).map((m) => m.file).sort(), publishedMaps().sort());
    for (const name of publishedMaps()) assert.ok(findMap(name), name);
});

// The homepage reads index.json, which is generated: adding a map to the catalog
// does not list it until scripts/convert-maps.mjs has run.
test('the homepage lists every map of the catalog', async () => {
    const { CATALOG } = await import('../../src/core/catalog.js');
    const listed = JSON.parse(read('maps/json/index.json'));
    assert.deepStrictEqual(listed.map((m) => m.slug), CATALOG.map((m) => m.slug));
});

test('every developer map has a short name that leads to its file', async () => {
    const { findMap } = await import('../../src/core/catalog.js');
    const names = JSON.parse(read('maps/maps.json')).dev.flatMap((group) => group.maps);
    assert.strictEqual(names.length, 7);
    for (const name of names) {
        assert.ok(fs.existsSync(path.join(ROOT, 'maps', findMap(name).path)), name);
        assert.ok(name.endsWith(`-${JSON.parse(read(`maps/${name}.json`)).points.length}`), name);
    }
    assert.strictEqual(findMap('toString'), null);
});

test('every id ends in the year and number of points of its map', async () => {
    for (const { slug, year, points } of JSON.parse(read('maps/json/index.json'))) {
        assert.ok(slug.endsWith(`-${year}-${points}`), slug);
    }
});

test('the short names used before still stand for the same maps', async () => {
    const { findMap } = await import('../../src/core/catalog.js');
    assert.strictEqual(findMap('primates').slug, 'primates-2016-148');
    assert.strictEqual(findMap('vertebrata-2026').slug, 'vertebrata-2026-7745');
    assert.strictEqual(findMap('haplogroups-all-2026-clean').slug, 'haplogroups-all-clean-2026-53371');
    assert.strictEqual(findMap('Fungi_mtDNA.txt').slug, 'fungi-2016-311');
});

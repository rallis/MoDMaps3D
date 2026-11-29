// Checks the published data files.
const { test } = require('node:test');
const assert = require('node:assert');
const fs = require('fs');
const path = require('path');
const { ROOT, read, publishedMaps, parseMap } = require('../helpers');

test('the map list names 22 maps', () => {
    assert.strictEqual(publishedMaps().length, 22);
});

for (const name of publishedMaps()) {
    test(`map ${name} is well formed`, () => {
        const map = parseMap(read(`maps/${name}`));
        assert.strictEqual(map.leftover, 0, 'incomplete last point');
        assert.ok(map.groupSizes.every((n) => /^\d+$/.test(n)), `group sizes: ${map.groupSizes}`);
        const total = map.groupSizes.reduce((sum, n) => sum + Number(n), 0);
        assert.strictEqual(total, map.points.length, 'group sizes do not add up');
        assert.strictEqual(map.colors.length, map.groupSizes.length, 'one colour per group');
        assert.strictEqual(map.legendColors.length, map.legendLabels.length, 'legend');
        for (const color of [...map.colors, ...map.legendColors]) {
            assert.ok(color.length > 0, 'empty colour');
        }
        map.points.forEach((point, i) => {
            assert.ok(point.coords.every(Number.isFinite), `point ${i} coordinates`);
        });
    });
}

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

test('every JSON map holds the same data as its .txt file', async () => {
    const { CATALOG } = await import('../../src/core/catalog.js');
    const { parseMapText, parseMapJson } = await import('../../src/core/mapFile.js');
    const converted = CATALOG.filter((m) => m.file);
    assert.deepStrictEqual(converted.map((m) => m.file).sort(), publishedMaps().sort());
    for (const { slug, file } of converted) {
        // The settings exist only in the JSON.
        const data = (map) => Object.assign(map, { cgrsAvailable: null, distMatrixAvailable: null });
        assert.deepStrictEqual(data(parseMapJson(read(`maps/json/${slug}.json`))), data(parseMapText(read(`maps/${file}`))), slug);
    }
    // Maps that only exist as JSON must be consistent on their own.
    for (const { slug } of CATALOG.filter((m) => !m.file)) {
        assert.deepStrictEqual(parseMapJson(read(`maps/json/${slug}.json`)).validate(), [], slug);
    }
});

// The homepage reads index.json, which is generated: adding a map to the catalog
// does not list it until scripts/convert-maps.mjs has run.
test('the homepage lists every map of the catalog', async () => {
    const { CATALOG } = await import('../../src/core/catalog.js');
    const listed = JSON.parse(read('maps/json/index.json'));
    assert.deepStrictEqual(listed.map((m) => m.slug), CATALOG.map((m) => m.slug));
});

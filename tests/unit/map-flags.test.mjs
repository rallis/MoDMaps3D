import test from 'node:test';
import assert from 'node:assert';
import { readFileSync } from 'node:fs';
import { mapFromDataset, parseMapJson, serializeMapJson } from '../../src/core/mapFile.js';
import { subsetMap } from '../../src/core/subset.js';

const text = readFileSync(new URL('../../maps/json/primates-2016-148.json', import.meta.url), 'utf8');

test('a map keeps its settings through writing, reading and taking a selection', () => {
    const map = parseMapJson(text);
    assert.deepStrictEqual([map.cgrsAvailable, map.distMatrixAvailable], [true, true]);
    map.cgrsAvailable = false;
    map.distMatrixAvailable = true;
    map.wikipediaImagesEnabled = false;
    const again = parseMapJson(serializeMapJson(map));
    assert.deepStrictEqual([again.cgrsAvailable, again.distMatrixAvailable], [false, true]);
    const part = subsetMap(again, [0, 1], [[0, 0, 0, 0, 0], [1, 1, 1, 1, 1]]);
    assert.deepStrictEqual([part.cgrsAvailable, part.distMatrixAvailable], [false, true]);
    assert.deepStrictEqual([part.wikipediaImagesEnabled, part.googleImagesEnabled], [false, true]);
});

test('every published map states its settings, and has folders for what it offers', async () => {
    const { CATALOG } = await import('../../src/core/catalog.js');
    for (const { slug, distances, images } of CATALOG) {
        const data = JSON.parse(readFileSync(new URL(`../../maps/json/${slug}.json`, import.meta.url), 'utf8'));
        assert.strictEqual(typeof data.cgrsAvailable, 'boolean', `${slug}: cgrsAvailable`);
        assert.strictEqual(typeof data.distMatrixAvailable, 'boolean', `${slug}: distMatrixAvailable`);
        assert.strictEqual(typeof data.wikipediaImagesEnabled, 'boolean', `${slug}: wikipediaImagesEnabled`);
        assert.strictEqual(typeof data.googleImagesEnabled, 'boolean', `${slug}: googleImagesEnabled`);
        assert.ok(!data.cgrsAvailable || images, `${slug}: no folder of CGR images`);
        assert.ok(!data.distMatrixAvailable || distances, `${slug}: no folder of distances`);
    }
    const custom = JSON.parse(readFileSync(new URL('../../maps/custom/index.json', import.meta.url), 'utf8'));
    for (const { slug } of custom) {
        const data = JSON.parse(readFileSync(new URL(`../../maps/custom/${slug}.json`, import.meta.url), 'utf8'));
        assert.strictEqual(typeof data.cgrsAvailable, 'boolean', `${slug}: cgrsAvailable`);
        assert.strictEqual(typeof data.distMatrixAvailable, 'boolean', `${slug}: distMatrixAvailable`);
        assert.strictEqual(typeof data.wikipediaImagesEnabled, 'boolean', `${slug}: wikipediaImagesEnabled`);
        assert.strictEqual(typeof data.googleImagesEnabled, 'boolean', `${slug}: googleImagesEnabled`);
    }
});

test('a map computed from sequences offers neither', () => {
    const map = mapFromDataset({
        groups: [{ name: 'a', color: 'blue', accession_numbers: ['x'] }],
        points: [[0, 0, 0, 0, 0]],
        all_sequences_info: [{ accession_number: 'x', header: 'x', sequence_length: 1, taxa_info: '' }],
    });
    assert.deepStrictEqual([map.cgrsAvailable, map.distMatrixAvailable], [false, false]);
});

test('the developer maps have folders for what they offer', async () => {
    const { findMap } = await import('../../src/core/catalog.js');
    for (const id of ['tmp/hominidae-hylobatidae-2016-17', 'tmp/virus-hiv1-2016-39', 'tmp/hiv-tempmap5-2016-4034']) {
        const data = JSON.parse(readFileSync(new URL(`../../maps/${id}.json`, import.meta.url), 'utf8'));
        assert.ok(!data.cgrsAvailable || findMap(id).images, `${id}: no folder of CGR images`);
        assert.ok(!data.distMatrixAvailable || findMap(id).distances, `${id}: no folder of distances`);
    }
});

import test from 'node:test';
import assert from 'node:assert';
import { readFileSync } from 'node:fs';
import { parseMapJson, serializeMapJson } from '../../src/core/mapFile.js';
import { subsetMap } from '../../src/core/subset.js';

const text = readFileSync(new URL('../../maps/json/primates.json', import.meta.url), 'utf8');

test('a map keeps its settings through writing, reading and taking a selection', () => {
    const map = parseMapJson(text);
    assert.strictEqual('cgrsAvailable' in map, false);
    map.cgrsAvailable = false;
    map.distMatrixAvailable = true;
    const again = parseMapJson(serializeMapJson(map));
    assert.deepStrictEqual([again.cgrsAvailable, again.distMatrixAvailable], [false, true]);
    const part = subsetMap(again, [0, 1], [[0, 0, 0, 0, 0], [1, 1, 1, 1, 1]]);
    assert.deepStrictEqual([part.cgrsAvailable, part.distMatrixAvailable], [false, true]);
});

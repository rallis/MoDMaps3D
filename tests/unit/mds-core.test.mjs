// The new MDS against the published primates map, like mds.test.js for the old one.
import { test } from 'node:test';
import assert from 'node:assert';
import { createRequire } from 'node:module';
import { mds } from '../../src/core/mds.js';
import { parseMapText } from '../../src/core/mapFile.js';

const require = createRequire(import.meta.url);
const { read, publishedMatrix, correlation } = require('../helpers');

test('new MDS reproduces the published primates map', () => {
    const published = parseMapText(read('maps/Animalia_mtDNA_OrderPrimates.txt'));
    const points = mds(publishedMatrix('primates', published.size));
    const indices = published.points.map((_, i) => Number(published.label(i, 'Index')));
    const base = Math.min(...indices);
    for (let axis = 0; axis < 5; axis++) {
        const r = correlation(
            published.points.map((p) => p.coords[axis]),
            indices.map((index) => points[index - base][axis]));
        assert.ok(Math.abs(r) > 0.9999, `axis ${axis + 1}: correlation ${r}`);
    }
});

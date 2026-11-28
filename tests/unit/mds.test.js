// Runs the old code's MDS on a published distance matrix and compares the result
// with the published coordinates. An axis may be mirrored, which is the same map.
const { test } = require('node:test');
const assert = require('node:assert');
const { loadApp, read, parseMap, publishedMatrix, correlation } = require('../helpers');

test('MDS reproduces the published primates map', () => {
    const published = parseMap(read('maps/Animalia_mtDNA_OrderPrimates.txt'));
    const size = published.points.length;
    const indexColumn = published.labelNames.indexOf('Index');

    const app = loadApp();
    const map = new app.MoDMap3D({
        groups: [{ name: 'all', color: 'red', accession_numbers: new Array(size).fill('x') }],
    });
    map.dist_matrix = publishedMatrix('primates', size);
    map.multidimensional_scaling();

    // The viewer treats the Index label as the 1-based row of the matrix.
    const indices = published.points.map((p) => Number(p.labels[indexColumn]));
    const base = Math.min(...indices);
    for (let axis = 0; axis < 5; axis++) {
        const r = correlation(
            published.points.map((p) => p.coords[axis]),
            indices.map((index) => map.finalPoints[index - base][axis]));
        assert.ok(Math.abs(r) > 0.9999, `axis ${axis + 1}: correlation ${r}`);
    }
});

// Runs today's MDS on a published distance matrix and compares the result with
// the published coordinates. An axis may be mirrored, which is the same map.
const { test } = require('node:test');
const assert = require('node:assert');
const { loadApp, read, parseMap } = require('../helpers');

function publishedMatrix(folder, size) {
    const matrix = Array.from({ length: size }, () => new Array(size).fill(0));
    for (let row = 0; row < size; row += 100) {
        for (let col = row; col < size; col += 100) {
            const name = `dists/${folder}/dSubMat_${row + 1}_${row + 100}_${col + 1}_${col + 100}.txt`;
            const values = read(name).trim().split('\n').map(Number);
            const rows = Math.min(100, size - row);
            const cols = Math.min(100, size - col);
            assert.strictEqual(values.length, rows * cols, name);
            values.forEach((value, i) => {
                const r = row + Math.floor(i / cols);
                const c = col + (i % cols);
                matrix[r][c] = value;
                matrix[c][r] = value;
            });
        }
    }
    return matrix;
}

function correlation(x, y) {
    const mean = (v) => v.reduce((a, b) => a + b, 0) / v.length;
    const mx = mean(x);
    const my = mean(y);
    let xy = 0;
    let xx = 0;
    let yy = 0;
    x.forEach((value, i) => {
        xy += (value - mx) * (y[i] - my);
        xx += (value - mx) ** 2;
        yy += (y[i] - my) ** 2;
    });
    return xy / Math.sqrt(xx * yy);
}

test('MDS reproduces the published primates map', (t) => {
    const published = parseMap(read('maps/Animalia_mtDNA_OrderPrimates.txt'));
    const size = published.points.length;
    const indexColumn = published.labelNames.indexOf('Index');
    const matrix = publishedMatrix('primates', size);

    const app = loadApp();
    const map = new app.MoDMap3D({
        groups: [{ name: 'all', color: 'red', accession_numbers: new Array(size).fill('x') }],
    });
    map.dist_matrix = matrix;
    map.multidimensional_scaling();

    // The viewer treats the Index label as the 1-based row of the matrix.
    const indices = published.points.map((p) => Number(p.labels[indexColumn]));
    const base = Math.min(...indices);
    for (let axis = 0; axis < 5; axis++) {
        const expected = published.points.map((p) => p.coords[axis]);
        const actual = indices.map((index) => map.finalPoints[index - base][axis]);
        const r = correlation(expected, actual);
        t.diagnostic(`axis ${axis + 1}: correlation ${r.toFixed(6)}`);
        assert.ok(Math.abs(r) > 0.9999, `axis ${axis + 1}: correlation ${r}`);
    }
});

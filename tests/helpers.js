// Shared by the unit, data and browser tests.
const fs = require('fs');
const path = require('path');

const ROOT = path.join(__dirname, '..');

function read(file) {
    return fs.readFileSync(path.join(ROOT, file), 'utf8').replace(/^﻿/, '');
}

function publishedMaps() {
    return JSON.parse(read('maps/maps.json')).maps.flatMap((group) => group.files);
}

/** The published map that an old file name (or a short name) stands for. */
async function publishedMap(name) {
    const { findMap } = await import('../src/core/catalog.js');
    const { parseMapJson } = await import('../src/core/mapFile.js');
    return parseMapJson(read(`maps/json/${findMap(name).slug}.json`));
}

/** Full symmetric matrix from the published 100 x 100 blocks in dists/. */
function publishedMatrix(folder, size) {
    const matrix = Array.from({ length: size }, () => new Array(size).fill(0));
    for (let row = 0; row < size; row += 100) {
        for (let col = row; col < size; col += 100) {
            const name = `dists/${folder}/dSubMat_${row + 1}_${row + 100}_${col + 1}_${col + 100}.txt`;
            const values = read(name).trim().split('\n').map(Number);
            const cols = Math.min(100, size - col);
            if (values.length !== Math.min(100, size - row) * cols) throw new Error(`bad block ${name}`);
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

module.exports = { ROOT, read,publishedMaps, publishedMap, publishedMatrix, correlation };

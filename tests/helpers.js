// Shared by the unit, data and browser tests.
const fs = require('fs');
const path = require('path');

const ROOT = path.join(__dirname, '..');

function read(file) {
    return fs.readFileSync(path.join(ROOT, file), 'utf8').replace(/^﻿/, '');
}

function publishedMaps() {
    return JSON.parse(read('extra/maps.json')).maps.flatMap((group) => group.files);
}

// Strict reader of the text map format, independent of the application code.
function parseMap(text) {
    const lines = text.trim().split('\n').map((line) => line.trim());
    const labelCount = Number(lines[2]);
    let dims = 5;
    let start = 7;
    if (lines[7] === 'pointDimensions') {
        dims = Number(lines[8]);
        start = 9;
    }
    const size = dims + labelCount;
    const points = [];
    for (let i = start; i < lines.length; i += size) {
        points.push({
            coords: lines.slice(i, i + dims).map(Number),
            labels: lines.slice(i + dims, i + size),
        });
    }
    return {
        groupSizes: lines[0].split(','),
        colors: lines[1].split(','),
        labelNames: lines[3].split(','),
        legendColors: lines[4].split(','),
        legendLabels: lines[5].split(','),
        caption: lines[6],
        leftover: (lines.length - start) % size,
        dims,
        points,
    };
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

module.exports = { ROOT, read,publishedMaps, parseMap, publishedMatrix, correlation };

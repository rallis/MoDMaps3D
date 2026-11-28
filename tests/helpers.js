// Shared by the unit, data and browser tests.
const fs = require('fs');
const path = require('path');
const vm = require('vm');

const ROOT = path.join(__dirname, '..');

function read(file) {
    return fs.readFileSync(path.join(ROOT, file), 'utf8').replace(/^﻿/, '');
}

// Loads the browser scripts, unchanged, into an isolated context.
function loadApp() {
    const quiet = { log() {}, debug() {}, info() {}, warn() {}, error() {} };
    const context = { console: quiet };
    context.FileReader = class {
        readAsText(text) { this.result = text; this.onload(); }
    };
    context.window = context;
    vm.createContext(context);
    for (const file of ['js/numeric-1.2.6.min.js', 'js/jsfeat.js', 'js/modmap3d.js']) {
        vm.runInContext(read(file), context, { filename: file });
    }
    vm.runInContext('this.MoDMap3D = MoDMap3D; this.FileUtils = FileUtils;', context);
    return context;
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

module.exports = { ROOT, read, loadApp, publishedMaps, parseMap };

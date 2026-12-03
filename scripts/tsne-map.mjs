// Makes a copy of a map whose points are placed by t-SNE (pipeline/tsne_map.py) instead of MDS.
// Usage: node scripts/tsne-map.mjs <source map id> <tsne.json> <new map id> "<new title>"
// The three t-SNE axes are divided by one common number so that the largest value is 1
// (the shape is kept; MDS maps use -1 to 1). Groups, legend and labels are copied.
// t-SNE rows are in matrix order, so each point takes the row named by its Index label.
import { readFileSync, writeFileSync } from 'node:fs';
import { parseMapJson, serializeMapJson } from '../src/core/mapFile.js';

const [sourceId, tsnePath, newId, title] = process.argv.slice(2);
if (!title) throw new Error('usage: node scripts/tsne-map.mjs <source id> <tsne.json> <new id> "<title>"');

const map = parseMapJson(readFileSync(`maps/json/${sourceId}.json`, 'utf8'));
const { coords } = JSON.parse(readFileSync(tsnePath, 'utf8'));
if (coords.length !== map.points.length) throw new Error('the t-SNE output and the map differ in size');

const scale = Math.max(...coords.flat().map(Math.abs));
const round = (value) => Number((value / scale).toPrecision(6));
// Points are stored in group order; the first label (Index) is the point's row in the distance matrix.
const indexColumn = map.labelNames.indexOf('Index');
if (indexColumn < 0) throw new Error('the map has no Index label');
map.points.forEach((point) => { point.coords = coords[Number(point.labels[indexColumn]) - 1].map(round); });
const [, ...rest] = map.caption.split('#');
map.caption = [title, ...rest].join('#');

writeFileSync(`maps/json/${newId}.json`, serializeMapJson(map));
console.log(`${newId}: ${map.points.length} points, t-SNE values divided by ${scale.toFixed(2)}`);

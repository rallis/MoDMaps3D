// Makes a copy of a map whose points are placed by another method (pipeline/tsne_map.py or smacof_map.py).
// Usage: node scripts/layout-map.mjs <source map id> <coordinates.json> <new map id> "<new title>"
// The three axes are divided by one common number so that the largest value is 1
// (the shape is kept; MDS maps use -1 to 1). Groups, legend and labels are copied.
// The rows are in matrix order, so each point takes the row named by its Index label.
import { readFileSync, writeFileSync } from 'node:fs';
import { parseMapJson, serializeMapJson } from '../src/core/mapFile.js';

const [sourceId, tsnePath, newId, title] = process.argv.slice(2);
if (!title) throw new Error('usage: node scripts/layout-map.mjs <source id> <tsne.json> <new id> "<title>"');

const map = parseMapJson(readFileSync(`maps/json/${sourceId}.json`, 'utf8'));
const { coords, order } = JSON.parse(readFileSync(tsnePath, 'utf8'));
if (coords.length !== map.points.length) throw new Error('the coordinates and the map differ in size');

const scale = Math.max(...coords.flat().map(Math.abs));
const round = (value) => Number((value / scale).toPrecision(6));
// Points are stored in group order; the first label (Index) is the point's row in the distance matrix.
const indexColumn = map.labelNames.indexOf('Index');
if (indexColumn < 0 && order !== 'points') throw new Error('the map has no Index label');
// "order": "points" means the rows are already in the order of the map's points.
map.points.forEach((point, i) => { point.coords = coords[order === 'points' ? i : Number(point.labels[indexColumn]) - 1].map(round); });
const [, ...rest] = map.caption.split('#');
map.caption = [title, ...rest].join('#');

writeFileSync(`maps/json/${newId}.json`, serializeMapJson(map));
console.log(`${newId}: ${map.points.length} points, values divided by ${scale.toFixed(2)}`);

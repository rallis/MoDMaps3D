// Writes maps/json/index.json, the homepage's list, from the maps in maps/json/.
// Run after adding a map to the catalog or changing one: node scripts/convert-maps.mjs
import { readFileSync, writeFileSync } from 'node:fs';
import { ABOUT, CATALOG, yearOf } from '../src/core/catalog.js';
import { parseMapJson } from '../src/core/mapFile.js';

const index = CATALOG.map(({ slug, file, title, category, dev }) => {
    const map = parseMapJson(readFileSync(`maps/json/${slug}.json`, 'utf8'));
    const problems = map.validate();
    if (problems.length) throw new Error(`${slug}: ${problems[0]}`);
    const [subject, material] = map.caption.split('#');
    return { slug, title, category, subject, material, points: map.size, groups: map.groupSizes.length, about: ABOUT[slug], dev, year: yearOf({ slug, file }) };
});
writeFileSync('maps/json/index.json', `${JSON.stringify(index, null, 1)}\n`);
console.log(`${index.length} maps listed`);

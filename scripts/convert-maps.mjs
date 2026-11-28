// Writes maps/json/<slug>.json and maps/json/index.json from the published .txt maps.
// Run after changing a .txt map: node scripts/convert-maps.mjs
import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { CATALOG } from '../src/core/catalog.js';
import { parseMapText, serializeMapJson } from '../src/core/mapFile.js';

mkdirSync('maps/json', { recursive: true });
const index = CATALOG.map(({ slug, file, title, category }) => {
    const map = parseMapText(readFileSync(`maps/${file}`, 'utf8'));
    const problems = map.validate();
    if (problems.length) throw new Error(`${file}: ${problems[0]}`);
    writeFileSync(`maps/json/${slug}.json`, serializeMapJson(map));
    const [subject, material] = map.caption.split('#');
    return { slug, title, category, subject, material, points: map.size, groups: map.groupSizes.length };
});
writeFileSync('maps/json/index.json', `${JSON.stringify(index, null, 1)}\n`);
console.log(`${index.length} maps converted`);

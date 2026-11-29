// Writes maps/json/<slug>.json and maps/json/index.json from the published .txt maps.
// Run after changing a .txt map: node scripts/convert-maps.mjs
import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { ABOUT, CATALOG, yearOf } from '../src/core/catalog.js';
import { parseMapJson, parseMapText, serializeMapJson } from '../src/core/mapFile.js';

mkdirSync('maps/json', { recursive: true });
const index = CATALOG.map(({ slug, file, title, category }) => {
    const year = yearOf({ slug, file });
    // Newer maps exist as JSON only.
    const map = file
        ? parseMapText(readFileSync(`maps/${file}`, 'utf8'))
        : parseMapJson(readFileSync(`maps/json/${slug}.json`, 'utf8'));
    const problems = map.validate();
    if (problems.length) throw new Error(`${slug}: ${problems[0]}`);
    if (file) writeFileSync(`maps/json/${slug}.json`, serializeMapJson(map));
    const [subject, material] = map.caption.split('#');
    return { slug, title, category, subject, material, points: map.size, groups: map.groupSizes.length, about: ABOUT[slug], year };
});
writeFileSync('maps/json/index.json', `${JSON.stringify(index, null, 1)}\n`);
console.log(`${index.length} maps converted`);

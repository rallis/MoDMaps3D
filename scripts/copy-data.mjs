// Copies the data the built pages fetch at run time into site/, keeping the paths.
import { cpSync, mkdirSync } from 'node:fs';

mkdirSync('site/extra', { recursive: true });
// maps/saved/ holds maps saved on this computer only: not part of the site.
for (const folder of ['maps', 'dists', 'fcgrs', 'img']) {
    cpSync(folder, `site/${folder}`, { recursive: true, filter: (source) => !source.startsWith('maps/saved') });
}
for (const file of ['maps.json', 'mds.py', 'mds.nb']) cpSync(`extra/${file}`, `site/extra/${file}`);

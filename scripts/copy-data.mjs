// Copies the data the built pages fetch at run time into site/, keeping the paths.
import { cpSync, mkdirSync } from 'node:fs';

mkdirSync('site/extra', { recursive: true });
for (const folder of ['maps', 'dists', 'fcgrs', 'img']) cpSync(folder, `site/${folder}`, { recursive: true });
for (const file of ['maps.json', 'mds.py', 'mds.nb']) cpSync(`extra/${file}`, `site/extra/${file}`);

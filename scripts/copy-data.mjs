// Copies the data the built pages fetch at run time into site/, keeping the paths.
import { cpSync, mkdirSync } from 'node:fs';

mkdirSync('site/extra', { recursive: true });
// maps/local, maps/saved and dists/local exist on this computer only: not part of the site.
for (const folder of ['maps', 'dists', 'fcgrs', 'img', 'classic']) {
    cpSync(folder, `site/${folder}`, { recursive: true, filter: (source) => !/^(maps\/(local|saved)|dists\/local)(\/|$)/.test(source) });
}
for (const file of ['maps.json', 'mds.py', 'mds.nb']) cpSync(`extra/${file}`, `site/extra/${file}`);

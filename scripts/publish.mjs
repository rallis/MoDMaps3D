// Puts the freshly built pages where GitHub Pages serves them: the repository
// root. Run by `npm run build`; commit the result to publish it.
import { copyFileSync, cpSync, rmSync } from 'node:fs';

rmSync('assets', { recursive: true, force: true });
cpSync('site/assets', 'assets', { recursive: true });
for (const page of ['index.html', 'load.html', 'extra/input.html']) copyFileSync(`site/${page}`, page);
console.log('Pages and assets/ written to the repository root. Commit them to publish.');

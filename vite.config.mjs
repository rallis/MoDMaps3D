import { fileURLToPath } from 'node:url';
import { defineConfig } from 'vite';
import vue from '@vitejs/plugin-vue';
import dataPlugin from './scripts/data-plugin.mjs';
import saveMapPlugin from './scripts/save-map-plugin.mjs';

// One branch holds both the source and the published site. The page sources are
// in pages/; `npm run build` writes the finished pages to the repository root,
// next to the data they read, which is what GitHub Pages serves.
const here = (path) => fileURLToPath(new URL(path, import.meta.url));
const repository = here('.').replace(/\/$/, '');

export default defineConfig({
    root: here('pages'),
    cacheDir: here('node_modules/.vite'),
    publicDir: false,
    plugins: [vue(), dataPlugin(repository), saveMapPlugin(repository)],
    base: './', // the site lives in a sub-folder on GitHub Pages
    appType: 'mpa', // a missing map must be a 404, not the main page
    // Anchored to this folder: a pattern such as **/.claude/** would also match a
    // checkout that itself sits under .claude/, and nothing would reload.
    server: { fs: { allow: [repository] }, watch: { ignored: [`${repository}/.claude/**`] } },
    // Listed up front: finding one later (in the worker) would reload the page mid-computation.
    optimizeDeps: {
        entries: ['index.html', 'load.html', 'extra/input.html'],
        include: ['vue', 'three', 'three/addons/geometries/ConvexGeometry.js',
            'three/addons/lines/LineMaterial.js', 'three/addons/lines/LineSegments2.js',
            'three/addons/lines/LineSegmentsGeometry.js', 'ml-matrix', 'jszip', 'file-saver'],
    },
    worker: { format: 'es' },
    build: {
        outDir: here('site'),
        emptyOutDir: true,
        rollupOptions: {
            input: { index: here('pages/index.html'), load: here('pages/load.html'), input: here('pages/extra/input.html') },
        },
    },
});

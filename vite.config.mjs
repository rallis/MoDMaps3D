import { fileURLToPath } from 'node:url';
import { defineConfig } from 'vite';
import vue from '@vitejs/plugin-vue';
import saveMapPlugin from './scripts/save-map-plugin.mjs';

const page = (file) => fileURLToPath(new URL(file, import.meta.url));
// Large data folders are served as they are and never bundled or watched.
// The paths are anchored to this folder: a pattern such as **/.claude/** would
// also match a checkout that itself sits under .claude/, and nothing would reload.
const UNWATCHED = ['maps', 'dists', 'fcgrs', '.claude'].map((folder) => `${page(folder)}/**`);

export default defineConfig({
    plugins: [vue(), saveMapPlugin()],
    base: './', // the site lives in a sub-folder on GitHub Pages
    appType: 'mpa', // a missing map must be a 404, not the main page
    server: { watch: { ignored: UNWATCHED } },
    // Listed up front: finding one later (in the worker) would reload the page mid-computation.
    optimizeDeps: {
        entries: ['index.html', 'load.html', 'extra/input.html'],
        include: ['vue', 'three', 'three/addons/geometries/ConvexGeometry.js',
            'three/addons/lines/LineMaterial.js', 'three/addons/lines/LineSegments2.js', 'three/addons/lines/LineSegmentsGeometry.js', 'ml-matrix', 'jszip', 'file-saver'],
    },
    worker: { format: 'es' },
    build: {
        outDir: 'site',
        rollupOptions: {
            input: { index: page('index.html'), load: page('load.html'), input: page('extra/input.html') },
        },
    },
});

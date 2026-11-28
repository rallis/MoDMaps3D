<script setup>
import { computed, markRaw, nextTick, onBeforeUnmount, onMounted, reactive, ref, shallowRef } from 'vue';
import { MapViewer } from '../../viewer/MapViewer.js';
import { distanceFolder, cgrImage } from '../../core/catalog.js';
import { legendEntries } from '../../core/MoDMap.js';
import { loadDistance, loadMap, queryParams } from '../../io/mapStore.js';

const params = queryParams();
const mapid = params.mapid ?? '';
const number = (value, fallback) => (Number.isFinite(parseFloat(value)) ? parseFloat(value) : fallback);
const dimension = (value, fallback) => ([1, 2, 3, 4, 5].includes(Number(value)) ? Number(value) : fallback);
const radius = number(params.radius, 0.04);

const stage = ref(null);
const searchBox = ref(null);
// Point data stays out of Vue's change tracking.
const map = shallowRef(null);
let viewer = null;

const error = ref('');
const settings = reactive({
    dims: [dimension(params.dim1, 1), dimension(params.dim2, 2), dimension(params.dim3, 3)],
    radius: radius > 0 && radius <= 0.1 ? radius : 0.04,
});
const panels = reactive({ left: window.innerWidth > 700, right: window.innerWidth > 700 });
const show = reactive({ cgr: false, distances: false, color: !!params.highlightcolor, hover: false });
const highlightColor = ref(/^[0-9a-f]{6}$/i.test(params.highlightcolor) ? `#${params.highlightcolor.toLowerCase()}` : '#28ee2f');
const query = ref('');
const hits = shallowRef([]);
const selected = ref(null);
const picked = ref(false);
const distance = reactive({ from: null, to: null, value: '', error: '' });
const shared = ref('');

const folder = distanceFolder(mapid);
const isLocal = mapid.startsWith('local');

document.title = `MoDMaps3D - ${mapid}`;

function draw() {
    const [x, y, z] = settings.dims;
    const m = map.value;
    viewer.setPoints(
        m.points.map((p) => [p.coords[x - 1] || 0, p.coords[y - 1] || 0, p.coords[z - 1] || 0]),
        m.pointColors(),
        settings.radius);
    viewer.highlight(selected.value !== null ? [selected.value] : query.value.length >= 4 ? hits.value : []);
}

function redraw() {
    settings.radius = Math.max(0.005, Math.min(0.1, number(settings.radius, 0.04)));
    draw();
    const [dim1, dim2, dim3] = settings.dims;
    const next = new URLSearchParams({ dim1, dim2, dim3, radius: settings.radius });
    window.history.replaceState(null, '', `load.html?mapid=${mapid}&${next}`);
}

function select(index) {
    selected.value = index;
    picked.value = false;
    query.value = '';
    hits.value = [];
    viewer.highlight([index]);
}

function onSearch() {
    picked.value = false;
    selected.value = null;
    hits.value = query.value.length >= 4 ? map.value.search(query.value) : [];
    viewer.highlight(hits.value);
}

function choose(index) {
    selected.value = index;
    query.value = map.value.label(index, 'Acc') ?? query.value;
    hits.value = [];
    picked.value = true;
    viewer.highlight([index]);
}

const searchStatus = computed(() => {
    if (picked.value) return 'Take a closer look, point is selected and highlighted!';
    const length = query.value.length;
    if (!length) return '';
    if (length < 4) return `Enter ${4 - length} more character${length === 3 ? '' : 's'}..`;
    if (!hits.value.length) return 'Nothing matches your search.';
    if (hits.value.length > 10) return `Found ${hits.value.length} matches, shown highlighted. Narrow it down to 10 or fewer to pick one.`;
    return '';
});

function plotDataset() {
    const id = Date.now();
    localStorage.setItem(`dataset${id}`, hits.value.map((i) => map.value.label(i, 'Acc')).join(','));
    window.location.href = `index.html?dataset=local${id}`;
}

const info = computed(() => {
    const m = map.value;
    const i = selected.value;
    if (!m) return [];
    return m.labelNames.map((name, column) => {
        if (i === null) return { name, value: 'Select a point', link: null };
        const value = m.points[i].labels[column];
        const row = { name, value, link: null, linkText: 'NCBI' };
        if (name === 'Acc' || name === 'AsmAcc') {
            const kind = name === 'Acc' && /^GC[AF]/.test(value) ? 'assembly' : 'nuccore';
            row.link = `https://www.ncbi.nlm.nih.gov/${kind}/${encodeURIComponent(value)}`;
        } else if (name === 'Name') {
            const words = value.replace(/mitochondrion|complete genome|complete sequence/g, ' ').trim();
            row.link = `https://www.google.com/search?tbm=isch&q=${encodeURIComponent(words)}`;
            row.linkText = 'Images';
        } else if (name === 'Index') {
            row.value = `${value} (${i})`;
        }
        return row;
    });
});

const cgr = computed(() => (map.value && selected.value !== null ? cgrImage(map.value, mapid, selected.value) : null));

async function setEnd(end) {
    if (selected.value === null) return;
    distance[end] = { name: map.value.label(selected.value, 'Acc'), row: parseInt(map.value.label(selected.value, 'Index'), 10) };
    distance.value = '';
    distance.error = '';
    const { from, to } = distance;
    if (!from || !to) return;
    try {
        const value = await loadDistance(folder, from.row, to.row, map.value.size);
        if (distance.from === from && distance.to === to) distance.value = value ?? '';
    } catch (e) {
        distance.error = e.message;
    }
}

async function share() {
    const [dim1, dim2, dim3] = settings.dims;
    const view = viewer.getView();
    const extra = new URLSearchParams({
        dim1, dim2, dim3, radius: settings.radius, ...view, autonavigate: true,
        highlightcolor: highlightColor.value.slice(1),
    });
    if (query.value.length >= 4) extra.set('search', query.value);
    const link = `${window.location.origin}${window.location.pathname}?mapid=${mapid}&${extra.toString().replace(/\+/g, '%20')}`;
    try {
        await navigator.clipboard.writeText(link);
        shared.value = 'Link copied';
    } catch {
        window.prompt('Copy this link', link);
        shared.value = '';
    }
}

const caption = computed(() => {
    const parts = map.value?.caption.split('#') ?? [];
    return parts.length < 5 ? parts : [...parts.slice(0, 4), `Avg. sequence length: ${parts[4]}`];
});
const legend = computed(() => (map.value ? legendEntries(map.value.legendLabels, map.value.legendColors) : []));

const KEYS = { a: [0.2, 0], d: [-0.2, 0], w: [0, -0.2], s: [0, 0.2] };
const ARROWS = { ArrowLeft: [-0.1, 0], ArrowRight: [0.1, 0], ArrowUp: [0, -0.1], ArrowDown: [0, 0.1] };

function onKey(e) {
    if (!viewer) return;
    const key = e.key.toLowerCase();
    if (e.ctrlKey && e.altKey && (e.code === 'KeyM' || e.code === 'KeyN')) {
        e.preventDefault();
        const side = e.code === 'KeyM' ? 'right' : 'left';
        panels[side] = !panels[side];
    } else if (e.ctrlKey && e.altKey && e.code === 'KeyR') {
        e.preventDefault();
        viewer.resetCamera();
    } else if (e.ctrlKey && key === 'f') {
        e.preventDefault();
        panels.right = true;
        nextTick(() => searchBox.value?.focus());
    } else if (e.ctrlKey && ARROWS[e.key]) {
        e.preventDefault();
        viewer.rotate(...ARROWS[e.key]);
    } else if (!e.ctrlKey && !e.metaKey && !e.altKey && !e.target.closest?.('input, select, textarea')) {
        if (KEYS[key]) viewer.pan(...KEYS[key]);
        else if (key === 'q') viewer.zoom(0.2);
        else if (key === 'e') viewer.zoom(-0.2);
    }
}

onMounted(async () => {
    if (!mapid) {
        error.value = 'Please choose a map to load from the main page.';
        return;
    }
    try {
        map.value = markRaw(await loadMap(mapid));
        viewer = new MapViewer(stage.value, { onSelect: select });
        viewer.highlightColor = highlightColor.value;
        draw();
    } catch (e) {
        error.value = `Cannot load the map "${mapid}": ${e.message}`;
        return;
    }
    if (params.search) {
        query.value = params.search;
        onSearch();
    }
    if (params.autonavigate === 'true') {
        viewer.setView({ cameraX: 0, cameraY: 0, cameraZ: 10 });
        viewer.animateTo({
            cameraX: number(params.cameraX, 0),
            cameraY: number(params.cameraY, 0),
            cameraZ: number(params.cameraZ, 15),
            meshesRotX: number(params.meshesRotX, 0),
            meshesRotY: number(params.meshesRotY, 0),
        });
    }
    window.addEventListener('keydown', onKey);
    // For tests and for poking around in the console.
    window.modmaps = { map: map.value, viewer };
});

onBeforeUnmount(() => {
    window.removeEventListener('keydown', onKey);
    viewer?.dispose();
});
</script>

<template>
  <div class="viewer">
    <div ref="stage" class="stage"></div>

    <p v-if="error" class="viewer-error">{{ error }} <a href="index.html">Main page</a></p>
    <p v-else-if="!map" class="viewer-loading">Loading map…</p>

    <template v-if="map && !error">
      <button v-if="!panels.left" class="open left" @click="panels.left = true">Settings</button>
      <button v-if="!panels.right" class="open right" @click="panels.right = true">Search</button>

      <aside v-show="panels.left" class="panel left">
        <header><a href="index.html">MoDMaps3D</a><button @click="panels.left = false">Hide</button></header>

        <h2>Legend</h2>
        <ul class="caption"><li v-for="(part, i) in caption" :key="i">{{ part }}</li></ul>
        <ul class="legend">
          <li v-for="(item, i) in legend" :key="i" :class="{ heading: item.heading }"><span class="swatch" :style="{ background: item.color }"></span>{{ item.text }}</li>
        </ul>

        <h2>Settings</h2>
        <label v-for="(_, axis) in settings.dims" :key="axis" class="row">
          Dim{{ axis + 1 }}
          <select :id="`dim${axis + 1}`" v-model.number="settings.dims[axis]">
            <option v-for="d in 5" :key="d" :value="d">{{ d }}</option>
          </select>
        </label>
        <label class="row">Radius <input id="radius" v-model="settings.radius" type="number" min="0.005" max="0.1" step="0.005"></label>
        <button class="primary" @click="redraw">Re-Draw!</button>

        <label class="check"><input v-model="show.cgr" type="checkbox"> Show CGR image</label>
        <label class="check"><input v-model="show.distances" type="checkbox"> Show distances</label>
        <label class="check"><input v-model="show.color" type="checkbox"> Show highlight color</label>
        <label class="check"><input v-model="show.hover" type="checkbox" @change="viewer && (viewer.hoverSelect = show.hover)"> Select on mouseover</label>
        <button v-if="!isLocal" @click="share">Share what you see</button>
        <span class="muted">{{ shared }}</span>

        <details>
          <summary>How to navigate</summary>
          <p>Drag to rotate, scroll or pinch to zoom, click a point to select it.<br>
            A / D left and right, W / S up and down, E / Q zoom.<br>
            Ctrl + arrows rotate, Ctrl + F search, Ctrl + Alt + R reset camera,<br>
            Ctrl + Alt + M and N toggle the panels.</p>
        </details>
      </aside>

      <aside v-show="panels.right" class="panel right">
        <header><strong>Search</strong><button @click="panels.right = false">Hide</button></header>
        <input id="tosearch" ref="searchBox" v-model="query" type="search" placeholder="Accession, name, taxonomy" autocomplete="off" @input="onSearch">
        <div id="searchstatus">
          <p v-if="searchStatus">{{ searchStatus }}</p>
          <button v-if="hits.length > 10" @click="plotDataset">Plot this dataset!</button>
          <ul v-else class="hits">
            <li v-for="i in hits" :key="i">
              <button class="hit" @click="choose(i)">[{{ map.label(i, 'Acc') }}] {{ map.label(i, 'Name') }}</button>
            </li>
          </ul>
        </div>

        <section v-show="show.distances" id="distPointsDiv">
          <h2>Distance between points</h2>
          <template v-if="folder">
            <div class="row">From <input id="fromHere" :value="distance.from?.name" disabled><button id="addFrom" @click="setEnd('from')">Add</button></div>
            <div class="row">To <input id="toHere" :value="distance.to?.name" disabled><button id="addTo" @click="setEnd('to')">Add</button></div>
            <div class="row">Distance <input id="outputDist" :value="distance.value" disabled></div>
            <p v-if="distance.error" class="problem">{{ distance.error }}</p>
          </template>
          <p v-else>No distance matrix for this map. Use "Compute a distance" on the main page.</p>
        </section>

        <label v-show="show.color" class="row">Highlight color
          <input v-model="highlightColor" type="color" @input="viewer.setHighlightColor(highlightColor)">
        </label>

        <section v-show="show.cgr">
          <h2>CGR image</h2>
          <a v-if="cgr" :href="cgr" target="_blank" rel="noopener"><img :src="cgr" alt="CGR image not available" width="200" height="200"></a>
          <p v-else>{{ selected === null ? 'Select a point' : 'Not available' }}</p>
        </section>

        <section id="pointInfoDiv">
          <h2>Point info</h2>
          <dl>
            <template v-for="row in info" :key="row.name">
              <dt>{{ row.name }}</dt>
              <dd>{{ row.value }} <a v-if="row.link" :href="row.link" target="_blank" rel="noopener">{{ row.linkText }}</a></dd>
            </template>
          </dl>
        </section>
      </aside>
    </template>
  </div>
</template>

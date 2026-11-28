<script setup>
import { computed, markRaw, nextTick, onBeforeUnmount, onMounted, reactive, ref, shallowRef, watch } from 'vue';
import { MapViewer } from '../../viewer/MapViewer.js';
import { cgrImage, distanceFolder, findMap } from '../../core/catalog.js';
import { legendEntries } from '../../core/MoDMap.js';
import { loadDistance, loadMap, queryParams } from '../../io/mapStore.js';
import Highlight from '../Highlight.vue';
import ThemeToggle from '../ThemeToggle.vue';
import { dark, pointColor } from '../theme.js';

const RESULTS = 50;
const params = queryParams();
// ?map=<short name> is the current form; ?mapid=<file> is kept for old links.
const requested = params.map ?? params.mapid ?? '';
const known = findMap(requested);
const mapid = known?.slug ?? requested;
const number = (value, fallback) => (Number.isFinite(parseFloat(value)) ? parseFloat(value) : fallback);
const dimension = (value, fallback) => ([1, 2, 3, 4, 5].includes(Number(value)) ? Number(value) : fallback);
const isLocal = /^local\d*$/.test(mapid);
const folder = distanceFolder(mapid);
const phone = window.innerWidth <= 700;

const stage = ref(null);
const searchBox = ref(null);
// Point data stays out of Vue's change tracking.
const map = shallowRef(null);
let viewer = null;

const error = ref('');
const radius = number(params.radius, 0.04);
const settings = reactive({
    dims: [dimension(params.dim1, 1), dimension(params.dim2, 2), dimension(params.dim3, 3)],
    radius: radius > 0 && radius <= 0.1 ? radius : 0.04,
    color: /^[0-9a-f]{6}$/i.test(params.highlightcolor) ? `#${params.highlightcolor.toLowerCase()}` : '#28ee2f',
    hover: false,
});
const open = reactive({ legend: !phone, settings: false, results: false });
const query = ref('');
const hits = shallowRef([]);
const cursor = ref(0);
const selected = ref(null);
const measure = reactive({ from: null, to: null, value: '', error: '' });
const toast = ref('');

const title = computed(() => known?.title ?? (isLocal ? 'Your map' : mapid));
const subtitle = computed(() => {
    const [, material, count, distance, average] = map.value?.caption.split('#') ?? [];
    return [material, count, distance, average && average !== 'NA' ? `average length ${average}` : '']
        .filter(Boolean).join(' · ');
});
const legend = computed(() => {
    if (!map.value) return [];
    const entries = legendEntries(map.value.legendLabels, map.value.legendColors);
    const nested = entries.some((e) => e.heading);
    // In maps with headings, the black entries under them are sub-groups without a colour.
    return entries.map((e) => ({ ...e, child: nested && !e.heading && e.color === 'black' }));
});

document.title = `${title.value} · MoDMaps3D`;

function marked() {
    if (selected.value !== null) return [selected.value];
    return query.value.length >= 2 ? hits.value : [];
}

function paint() {
    if (!viewer) return;
    const style = getComputedStyle(document.documentElement);
    viewer.setScene(style.getPropertyValue('--scene').trim(), style.getPropertyValue('--scene-edge').trim());
    const m = map.value;
    const [x, y, z] = settings.dims;
    viewer.highlightColor = settings.color;
    viewer.setPoints(
        m.points.map((p) => [p.coords[x - 1] || 0, p.coords[y - 1] || 0, p.coords[z - 1] || 0]),
        m.pointColors().map((name) => pointColor(name, dark.value)),
        Math.max(0.005, Math.min(0.1, number(settings.radius, 0.04))));
    viewer.highlight(marked());
}

watch(dark, () => nextTick(paint));
watch(() => [...settings.dims, settings.radius], () => {
    paint();
    const [dim1, dim2, dim3] = settings.dims;
    const key = known ? 'map' : 'mapid';
    const rest = new URLSearchParams({ dim1, dim2, dim3, radius: settings.radius });
    window.history.replaceState(null, '', `load.html?${key}=${mapid}&${rest}`);
});
watch(() => settings.color, (color) => viewer?.setHighlightColor(color));
watch(() => settings.hover, (value) => {
    if (viewer) viewer.hoverSelect = value;
});

function select(index) {
    selected.value = index;
    open.results = false;
    viewer.highlight([index]);
}

function clearSelection() {
    selected.value = null;
    viewer.highlight(marked());
}

function onSearch() {
    selected.value = null;
    cursor.value = 0;
    hits.value = query.value.length >= 2 ? map.value.search(query.value) : [];
    open.results = query.value.length > 0;
    viewer.highlight(hits.value);
}

function onSearchKey(e) {
    const last = Math.min(hits.value.length, RESULTS) - 1;
    if (e.key === 'ArrowDown') cursor.value = Math.min(last, cursor.value + 1);
    else if (e.key === 'ArrowUp') cursor.value = Math.max(0, cursor.value - 1);
    else if (e.key === 'Enter' && hits.value.length) select(hits.value[cursor.value]);
    else if (e.key === 'Escape') open.results = false;
    else return;
    e.preventDefault();
}

const results = computed(() => hits.value.slice(0, RESULTS).map((index) => {
    const m = map.value;
    const row = { index, acc: m.label(index, 'Acc') ?? '', name: m.label(index, 'Name') ?? '', extra: '' };
    const needle = query.value.toLowerCase();
    if (!row.acc.toLowerCase().includes(needle) && !row.name.toLowerCase().includes(needle)) {
        // Show the part of the taxonomy that matched.
        const text = String(m.label(index, 'Taxa') ?? m.label(index, 'BioInfo') ?? '');
        const at = Math.max(0, text.toLowerCase().indexOf(needle) - 30);
        row.extra = `${at ? '…' : ''}${text.slice(at, at + 80)}`;
    }
    return row;
}));

function plotDataset() {
    const id = Date.now();
    localStorage.setItem(`dataset${id}`, hits.value.map((i) => map.value.label(i, 'Acc')).join(','));
    window.location.href = `index.html?dataset=local${id}`;
}

const details = computed(() => {
    const m = map.value;
    const i = selected.value;
    if (!m || i === null) return null;
    const acc = m.label(i, 'Acc') ?? m.label(i, 'AsmAcc') ?? '';
    const name = m.label(i, 'Name') ?? acc;
    const words = name.replace(/mitochondrion|complete genome|complete sequence/g, ' ').trim();
    return {
        name,
        acc,
        ncbi: acc ? `https://www.ncbi.nlm.nih.gov/${/^GC[AF]/.test(acc) ? 'assembly' : 'nuccore'}/${encodeURIComponent(acc)}` : null,
        images: `https://www.google.com/search?tbm=isch&q=${encodeURIComponent(words)}`,
        color: pointColor(m.pointColors()[i], dark.value),
        rows: m.labelNames
            .map((label, column) => ({ label, value: String(m.points[i].labels[column]) }))
            .filter((row) => !['Acc', 'Name', 'Index'].includes(row.label) && row.value && row.value !== 'undefined')
            .map((row) => (row.label === 'Taxa'
                ? { label: 'Taxonomy', value: row.value.replace(/[{}]/g, '').split(/\s{2,}|;\s*/).filter(Boolean).join(' › ') }
                : row)),
        image: cgrImage(m, mapid, i),
    };
});

async function setEnd(end) {
    if (selected.value === null) return;
    measure[end] = { name: map.value.label(selected.value, 'Acc'), row: parseInt(map.value.label(selected.value, 'Index'), 10) };
    measure.value = '';
    measure.error = '';
    const { from, to } = measure;
    if (!from || !to) return;
    try {
        const value = await loadDistance(folder, from.row, to.row, map.value.size);
        if (measure.from === from && measure.to === to) measure.value = value ?? '';
    } catch (e) {
        measure.error = e.message;
    }
}

const clearMeasure = () => Object.assign(measure, { from: null, to: null, value: '', error: '' });

async function share() {
    const [dim1, dim2, dim3] = settings.dims;
    const extra = new URLSearchParams({
        dim1, dim2, dim3, radius: settings.radius, ...viewer.getView(), autonavigate: true,
        highlightcolor: settings.color.slice(1),
    });
    if (query.value.length >= 2) extra.set('search', query.value);
    const key = known ? 'map' : 'mapid';
    const link = `${window.location.origin}${window.location.pathname}?${key}=${mapid}&${extra.toString().replace(/\+/g, '%20')}`;
    try {
        await navigator.clipboard.writeText(link);
        toast.value = 'Link to this view copied';
        setTimeout(() => (toast.value = ''), 2500);
    } catch {
        window.prompt('Copy this link', link);
    }
}

const KEYS = { a: [0.2, 0], d: [-0.2, 0], w: [0, -0.2], s: [0, 0.2] };
const ARROWS = { ArrowLeft: [-0.1, 0], ArrowRight: [0.1, 0], ArrowUp: [0, -0.1], ArrowDown: [0, 0.1] };

function onKey(e) {
    if (!viewer) return;
    const key = e.key.toLowerCase();
    const typing = e.target.closest?.('input, select, textarea');
    if (e.ctrlKey && e.altKey && (e.code === 'KeyM' || e.code === 'KeyN')) {
        e.preventDefault();
        const panel = e.code === 'KeyM' ? 'settings' : 'legend';
        open[panel] = !open[panel];
    } else if (e.ctrlKey && e.altKey && e.code === 'KeyR') {
        e.preventDefault();
        viewer.resetCamera();
    } else if (((e.ctrlKey || e.metaKey) && (key === 'f' || key === 'k')) || (key === '/' && !typing)) {
        e.preventDefault();
        searchBox.value?.focus();
    } else if (e.ctrlKey && ARROWS[e.key]) {
        e.preventDefault();
        viewer.rotate(...ARROWS[e.key]);
    } else if (key === 'escape' && !typing) {
        clearSelection();
    } else if (!e.ctrlKey && !e.metaKey && !e.altKey && !typing) {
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
        paint();
    } catch (e) {
        error.value = `Cannot load the map "${requested}": ${e.message}`;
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

    <p v-if="error" class="viewer-message viewer-error">{{ error }} <a href="index.html">All maps</a></p>
    <p v-else-if="!map" class="viewer-message">Loading map…</p>

    <template v-if="map && !error">
      <header class="topbar">
        <div class="float title">
          <a href="index.html" class="back" aria-label="All maps" title="All maps">‹</a>
          <div>
            <h1>{{ title }}</h1>
            <p>{{ subtitle }}</p>
          </div>
        </div>

        <div class="search">
          <input id="tosearch" ref="searchBox" v-model="query" class="float" type="search" autocomplete="off"
            placeholder="Search accession, name, taxonomy   ( / )" aria-label="Search"
            @input="onSearch" @keydown="onSearchKey" @focus="open.results = query.length > 0">
          <div v-show="open.results && query" id="searchstatus" class="float results">
            <p v-if="query.length < 2" class="muted">Type one more character…</p>
            <p v-else-if="!hits.length" class="muted">Nothing matches your search.</p>
            <template v-else>
              <p class="muted summary">
                {{ hits.length.toLocaleString() }} match{{ hits.length === 1 ? '' : 'es' }}, highlighted on the map
                <button v-if="hits.length >= 5 && map.label(0, 'Acc')" class="link" @click="plotDataset">Build a map from these</button>
              </p>
              <ul>
                <li v-for="(row, i) in results" :key="row.index">
                  <button class="hit" :class="{ cursor: i === cursor }" @click="select(row.index)">
                    <strong><Highlight :text="row.name" :query="query" /></strong>
                    <span class="muted"><Highlight :text="row.acc" :query="query" /></span>
                    <span v-if="row.extra" class="muted extra"><Highlight :text="row.extra" :query="query" /></span>
                  </button>
                </li>
              </ul>
              <p v-if="hits.length > results.length" class="muted summary">Showing the first {{ results.length }}.</p>
            </template>
          </div>
        </div>

        <div class="actions">
          <ThemeToggle class="float" />
          <button v-if="!isLocal" class="float" title="Copy a link to this view" @click="share">Share</button>
          <button class="float" :class="{ active: open.settings }" :aria-expanded="open.settings" @click="open.settings = !open.settings">View</button>
        </div>
      </header>

      <section v-show="open.settings" class="float settings" :class="{ beside: details }" aria-label="View settings">
        <label v-for="(_, axis) in settings.dims" :key="axis" class="row between">
          {{ ['X', 'Y', 'Z'][axis] }} axis
          <select :id="`dim${axis + 1}`" v-model.number="settings.dims[axis]">
            <option v-for="d in 5" :key="d" :value="d">Dimension {{ d }}</option>
          </select>
        </label>
        <label class="row between">Point size
          <input id="radius" v-model.number="settings.radius" type="range" min="0.005" max="0.1" step="0.005">
        </label>
        <label class="row between">Highlight colour <input v-model="settings.color" type="color"></label>
        <label class="check"><input v-model="settings.hover" type="checkbox"> Select on mouseover</label>
        <div class="row between narrow-only">Theme <ThemeToggle /></div>
        <button @click="viewer.resetCamera()">Reset camera</button>
        <p class="muted help">Drag to rotate, scroll or pinch to zoom.<br>A D W S move, Q E zoom, Ctrl + arrows rotate.</p>
      </section>

      <section class="float legend-card">
        <button class="legend-toggle" :aria-expanded="open.legend" @click="open.legend = !open.legend">
          Legend <span>{{ open.legend ? '▾' : '▸' }}</span>
        </button>
        <ul v-show="open.legend" class="legend">
          <li v-for="(item, i) in legend" :key="i" :class="{ heading: item.heading, child: item.child }">
            <span v-if="!item.child" class="swatch" :style="{ background: pointColor(item.color, dark) }"></span>{{ item.text }}
          </li>
        </ul>
      </section>

      <aside v-if="details" id="pointInfoDiv" class="float details">
        <header>
          <span class="swatch" :style="{ background: details.color }"></span>
          <h2>{{ details.name }}</h2>
          <button class="close" aria-label="Close" @click="clearSelection">×</button>
        </header>
        <p class="links">
          <span class="muted">{{ details.acc }}</span>
          <a v-if="details.ncbi" :href="details.ncbi" target="_blank" rel="noopener">NCBI ↗</a>
          <a :href="details.images" target="_blank" rel="noopener">Images ↗</a>
        </p>
        <dl>
          <template v-for="row in details.rows" :key="row.label">
            <dt>{{ row.label }}</dt>
            <dd>{{ row.value }}</dd>
          </template>
        </dl>
        <template v-if="folder">
          <div class="row">
            <button id="addFrom" @click="setEnd('from')">Measure from here</button>
            <button id="addTo" @click="setEnd('to')">Measure to here</button>
          </div>
        </template>
        <figure v-if="details.image">
          <figcaption>Chaos game representation</figcaption>
          <a :href="details.image" target="_blank" rel="noopener"><img :key="details.image" :src="details.image" alt="CGR image not available"></a>
        </figure>
      </aside>

      <section v-if="measure.from || measure.to" id="distPointsDiv" class="float measure">
        <span>{{ measure.from?.name ?? 'pick a start' }}</span>
        <span class="muted">→</span>
        <span>{{ measure.to?.name ?? 'pick an end' }}</span>
        <input id="outputDist" :value="measure.value" readonly size="10" aria-label="Distance" placeholder="distance">
        <span v-if="measure.error" class="problem">{{ measure.error }}</span>
        <button class="close" aria-label="Clear measurement" @click="clearMeasure">×</button>
      </section>

      <p v-if="toast" class="float toast" role="status">{{ toast }}</p>
    </template>
  </div>
</template>

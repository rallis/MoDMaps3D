<script setup>
// Build a new map from the selected points.
import { computed, onBeforeUnmount, onMounted, ref, shallowRef } from 'vue';
import { submatrixFiles } from '../../core/distances.js';
import { distanceFolder, isDifferences } from '../../core/catalog.js';
import { loadDifferences, partsOf } from '../../io/differences.js';
import { memoryNeeded } from '../../core/memory.js';
import { serializeMapJson } from '../../core/mapFile.js';
import { trackBuilt } from '../analytics.js';
import { selectionId, subsetMap } from '../../core/subset.js';
import { loadTexts } from '../../io/mapStore.js';
import { getMap, putMap } from '../../io/selectionStore.js';

const MIN = 5;
// A shared map needing no more matrix files than this (a few MB) is built without asking.
const AUTO_FILES = 50;

const props = defineProps({
    map: { type: Object, required: true },
    mapName: { type: String, required: true },
    // { map, size, rows } of the published distances, if this map has any.
    origin: { type: Object, default: null },
    indices: { type: Array, required: true },
    // Set when a link asked for this map: the rest of its query, for the built map.
    then: { type: String, default: null },
});
const emit = defineEmits(['close']);

// Fixed while the panel is open.
const indices = [...props.indices].sort((a, b) => a - b);
const count = indices.length;
const folder = props.origin ? props.origin.folder ?? distanceFolder(props.origin.map) : null;
const chosenRows = props.origin ? indices.map((i) => props.origin.rows[i]) : [];
// Matrix blocks, or parts of the k-mer differences.
const differences = isDifferences(folder);
let files = [];
if (folder && count >= MIN) files = differences ? partsOf(chosenRows) : submatrixFiles(folder, chosenRows, props.origin.size);
const id = selectionId(props.origin?.map ?? props.mapName, props.origin ? chosenRows : indices);
const canReuse = computed(() => folder && count >= MIN);
const memory = memoryNeeded(count);
const ncbiMinutes = Math.max(1, Math.round((count * 0.5) / 60));

const shared = props.then !== null;
const target = `load.html?mapid=${id}${shared ? `&${props.then}` : ''}`;
const state = ref('idle'); // idle | loading | computing | done | error
const message = ref('');
const progress = ref({ done: 0, total: 0, step: 0 });
// What is happening once the files are in: none of these can say how far along it is.
const phase = ref('assembling');
const PHASES = {
    assembling: `Putting together the ${count.toLocaleString()} × ${count.toLocaleString()} distance matrix`,
    preparing: 'Preparing MDS',
    mds: 'Running MDS',
    saving: 'Saving the map',
};
// Lets the text on screen change before work that holds the page up.
const shown = () => new Promise((resolve) => setTimeout(resolve, 50));
const seconds = ref(0);
const stored = ref(false);
const worker = shallowRef(null);
let abort = null;
let timer = null;

onMounted(async () => {
    try {
        stored.value = !!(await getMap(id));
    } catch {
        stored.value = false;
    }
    if (stored.value) state.value = 'done';
    else if (shared && canReuse.value && files.length <= AUTO_FILES) start();
});

function finish() {
    clearInterval(timer);
    worker.value?.terminate();
    worker.value = null;
    abort = null;
}

function stop() {
    abort?.abort();
    finish();
    state.value = 'idle';
    message.value = 'Stopped.';
}

function compute(published) {
    return new Promise((resolve, reject) => {
        const w = new Worker(new URL('../../workers/compute.worker.js', import.meta.url), { type: 'module' });
        worker.value = w;
        w.onmessage = ({ data }) => {
            if (data.type === 'phase') phase.value = data.phase;
            else if (data.type === 'step') {
                phase.value = 'mds';
                progress.value = { ...progress.value, step: data.step };
            }
            else if (data.type === 'error') reject(new Error(data.message));
            else if (data.type === 'done') resolve(data.points);
        };
        w.onerror = (e) => reject(new Error(e.message || 'the computation failed (out of memory?)'));
        w.postMessage({ published });
    });
}

async function start() {
    message.value = '';
    seconds.value = 0;
    progress.value = { done: 0, total: files.length, step: 0 };
    const started = Date.now();
    timer = setInterval(() => (seconds.value = Math.round((Date.now() - started) / 1000)), 500);
    const controller = new AbortController();
    abort = controller;
    try {
        state.value = 'loading';
        const options = {
            signal: controller.signal,
            onProgress: (done, total) => (progress.value = { ...progress.value, done, total }),
        };
        const found = differences
            ? { differences: await loadDifferences(folder, chosenRows, options) }
            : { folder, rows: chosenRows, size: props.origin.size, texts: await loadTexts(files.map((f) => f.url), options) };
        if (controller.signal.aborted) return;
        phase.value = 'assembling';
        state.value = 'computing';
        await shown(); // handing the files to the worker takes a moment
        if (controller.signal.aborted) return;
        const points = await compute(found);
        phase.value = 'saving';
        await shown();
        await putMap(id, serializeMapJson(subsetMap(props.map, indices, points, props.origin)));
        trackBuilt('selection', indices.length);
        seconds.value = Math.round((Date.now() - started) / 1000);
        finish();
        stored.value = true;
        state.value = 'done';
        if (shared) window.location.replace(target);
    } catch (error) {
        if (controller.signal.aborted) return;
        controller.abort();
        finish();
        state.value = 'error';
        message.value = error.message;
    }
}

function fromNcbi() {
    const key = Date.now();
    localStorage.setItem(`dataset${key}`, indices.map((i) => props.map.label(i, 'Acc')).join(','));
    window.location.href = `index.html?dataset=local${key}`;
}

function close() {
    if (worker.value || abort) stop();
    emit('close');
}

onBeforeUnmount(() => {
    abort?.abort();
    finish();
});

const n = (value) => value.toLocaleString();
</script>

<template>
  <div class="dialog-backdrop" @click.self="close">
    <section id="buildPanel" class="float dialog" role="dialog" aria-modal="true" aria-label="Build a map from the selection">
      <header>
        <h2>{{ shared ? 'Build the shared map' : 'Build a map' }} from {{ n(count) }} points</h2>
        <button class="close" aria-label="Close" @click="close">×</button>
      </header>

      <p v-if="count < MIN" class="problem">Select at least {{ MIN }} points.</p>
      <template v-else>
        <div class="option">
          <h3>On the fly, in your browser</h3>
          <template v-if="canReuse">
            <p v-if="memory >= 1" class="note">Very large: it needs roughly {{ memory.toFixed(1) }} GB of memory, and the browser may run out.</p>
            <p>Uses the published distances, then runs MDS for the new {{ n(count) }} × {{ n(count) }} distance matrix.
              Nothing is fetched from NCBI. Downloads {{ n(files.length) }} data file{{ files.length === 1 ? '' : 's' }}.</p>
            <template v-if="state === 'loading' || state === 'computing'">
              <p aria-live="polite">
                <span class="spinner" aria-hidden="true"></span>
                <span v-if="state === 'loading'">Collecting distances: {{ progress.done }} of {{ progress.total }} files</span>
                <span v-else id="buildPhase">{{ PHASES[phase] }}<span v-if="phase === 'mds'">, step {{ progress.step }}</span></span>
                · {{ seconds }} s
              </p>
              <progress v-if="state === 'loading'" :value="progress.done" :max="progress.total"></progress>
              <progress v-else></progress>
              <p v-if="state === 'computing'" class="muted">Still working: large maps can take a while at each stage.</p>
              <p><button id="stopBuild" @click="stop">Stop</button></p>
            </template>
            <template v-else-if="state === 'done'">
              <p aria-live="polite">Ready{{ seconds ? ` in ${seconds} s` : ' (computed before)' }}. Saved in this browser.</p>
              <a id="openBuilt" class="button primary" :href="target">Open map</a>
            </template>
            <p v-else><button id="startBuild" class="primary" @click="start">Start</button></p>
            <p v-if="message" :class="state === 'error' ? 'problem' : 'muted'">{{ message }}</p>
          </template>
          <p v-else-if="!folder && /^(local|sel-)/.test(mapName)" class="muted">Not possible yet for maps you built: their distances are not kept.</p>
          <p v-else-if="!folder" class="muted">Not possible for this map: it has no published distance matrix.</p>
        </div>

        <!-- Fragments and local files cannot be fetched again by accession. -->
        <div v-if="!shared && map.label(0, 'Acc') && !map.labelNames.includes('Source')" class="option">
          <h3>From NCBI</h3>
          <p>Opens the build page with these accession numbers: downloads every sequence and recomputes the distances
            (at least {{ ncbiMinutes }} min). Lets you choose the k-mer size and add groups.</p>
          <button id="fromNcbi" @click="fromNcbi">Continue to the build page</button>
        </div>
      </template>
    </section>
  </div>
</template>

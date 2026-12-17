<script setup>
import { computed, onBeforeUnmount, onMounted, reactive, ref, shallowRef } from 'vue';
import { accessionList, buildMap, keepMap, MAX_FRAGMENT_POINTS } from './buildMap.js';
import SequenceInputs from './SequenceInputs.vue';
import { MIN_FRAGMENT } from '../../core/fragments.js';
import { trackBuilt } from '../analytics.js';
import { memoryNeeded } from '../../core/memory.js';
import { readableMapJson } from '../../core/mapFile.js';
import { loadJson, queryParams } from '../../io/mapStore.js';
import { getMap } from '../../io/selectionStore.js';

const COLORS = ['blue', 'red', 'green', 'orange', 'magenta', 'yellow', 'brown', 'lime', 'gray', 'pink', 'cyan', 'seagreen', 'olive', 'purple', 'black'];
const REFERENCE_MAPS = [
    'Animalia_mtDNA_ClassAmphibia', 'Animalia_mtDNA_ClassMammalia', 'Animalia_mtDNA_OrderPrimates',
    'Animalia_mtDNA_Vertebrata', 'Animalia_mtDNA_Ins_Mam_Amph', 'Fungi_mtDNA', 'Plants_mtDNA', 'Protists_mtDNA',
    'Protists_ptDNA', 'Archaea_nDNA', 'Bacteria_nDNA', 'Viruses_HIV1', 'Haplogroups_All', 'chimeras1', 'chimeras2',
];
const SAMPLES = ['62 mtDNA primates', '112 mtDNA amphibia', '39 HIV-1 genomes'];

const mode = ref('build');
const groups = ref([]);
const k = ref(9);
const taxonomy = ref(false);
const extend = reactive({ reference: 'Animalia_mtDNA_ClassAmphibia', source: 'ncbi', accessions: '' });
const files = shallowRef([]);
// How sequences are cut, when building from your own dataset.
const fragments = reactive({ size: 100000, leftover: 'drop', records: 'each' });
// From here a build takes long enough to say so.
const LARGE = 2000;
const status = reactive({ running: false, step: '', fraction: null, error: '', stopped: false });
// Of the run in progress, for its Stop button.
let controller = null;
const stop = () => controller?.abort();
const result = reactive({ id: '', text: '', showText: false, empty: 0 });

let made = 0;
const group = (name, color, accessions = '') => ({ id: ++made, name, color, accessions, files: [], split: {} });
const blank = (i) => group(`Group ${i + 1}`, COLORS[i % COLORS.length]);
groups.value = [blank(0)];
const addGroup = () => groups.value.push(blank(groups.value.length));
const removeGroup = (i) => groups.value.splice(i, 1);
const count = computed({
    get: () => groups.value.length,
    set: (n) => {
        groups.value = Array.from({ length: n }, (_, i) => groups.value[i] ?? blank(i));
    },
});
const fetched = computed(() => groups.value.reduce((sum, g) => sum + accessionList(g.accessions).length, 0));
const total = computed(() => fetched.value + groups.value.reduce((sum, g) => sum + g.files.length, 0));
const hasFiles = computed(() => groups.value.some((g) => g.files.length));
const splitting = computed(() => groups.value.some((g) => Object.keys(g.split).length));
// Guessed from the size of the split files (about a byte per base); NCBI lengths are not known yet.
const estimate = computed(() => groups.value.reduce((sum, g) => sum + g.files.reduce((n, { file, path }) => {
    const size = g.split[`file:${path}`];
    if (size === undefined) return n + 1;
    const bases = file.size * (path.toLowerCase().endsWith('.gz') ? 3.5 : 1);
    return n + Math.max(1, Math.floor(bases / (Number(size || fragments.size) || Infinity)));
}, 0), fetched.value));
// NCBI is asked for one sequence at a time, a little under one a second.
const minutes = computed(() => Math.ceil((fetched.value * 0.7) / 60));
const memory = computed(() => memoryNeeded(estimate.value, k.value));
const fromJson = (g) => group(g.name, g.color, g.accession_numbers.join(','));

function reset() {
    status.error = '';
    status.step = '';
    status.fraction = null;
    status.stopped = false;
    result.id = '';
}

function setMode(next) {
    mode.value = next;
    groups.value = next === 'build' ? [blank(0)] : [];
    reset();
}

async function loadSample(i) {
    reset();
    try {
        groups.value = (await loadJson(`maps/samplemaps/sample${i + 1}.json`)).groups.map(fromJson);
    } catch (e) {
        status.error = e.message;
    }
}

async function loadReference() {
    reset();
    try {
        const reference = await loadJson(`maps/refmaps/refmap_${extend.reference}.json`);
        const added = extend.source === 'fasta'
            ? files.value.map((_, i) => `fastaFile${i + 1}`).join(',')
            : extend.accessions;
        groups.value = [...reference.groups.map(fromJson), group('NEW_points', 'black', added)];
    } catch (e) {
        status.error = e.message;
    }
}

async function run() {
    reset();
    status.running = true;
    controller = new AbortController();
    const { signal } = controller;
    try {
        const own = mode.value === 'build';
        const { map: built, empty } = await buildMap({
            groups: groups.value.map((g) => ({
                name: g.name,
                color: g.color,
                accession_numbers: accessionList(g.accessions),
                files: own ? g.files : [],
                split: own ? { ...g.split } : {},
            })),
            k: k.value,
            taxonomy: taxonomy.value,
            files: files.value,
            ...(own ? { fragmentSize: fragments.size, leftover: fragments.leftover, records: fragments.records } : {}),
        }, (step, fraction) => {
            status.step = step;
            status.fraction = fraction;
        }, signal);
        result.id = await keepMap(built);
        result.empty = empty;
        trackBuilt('sequences', built.size);
        result.text = readableMapJson(localStorage.getItem(result.id) ?? await getMap(result.id));
    } catch (e) {
        if (signal.aborted) status.stopped = true;
        else status.error = e.message;
    } finally {
        status.running = false;
    }
}

// "Plot this dataset" from the viewer.
const dataset = queryParams().dataset;
if (dataset?.startsWith('local')) {
    const accessions = localStorage.getItem(`dataset${dataset.slice(5)}`);
    if (accessions) {
        mode.value = 'build';
        groups.value = [group('Set[0]', COLORS[0], accessions)];
    }
}

// A file dropped beside a drop area would otherwise replace the page.
const keepPage = (event) => {
    if (event.dataTransfer?.types.includes('Files')) event.preventDefault();
};
onMounted(() => {
    window.addEventListener('dragover', keepPage);
    window.addEventListener('drop', keepPage);
});
onBeforeUnmount(() => {
    window.removeEventListener('dragover', keepPage);
    window.removeEventListener('drop', keepPage);
});

</script>

<template>
  <h2>Build your map, for your dataset</h2>
  <!-- Nothing can be changed while a map is being computed: only Stop works. -->
  <fieldset id="buildform" class="lock" :disabled="status.running">
  <div class="card">
    <label class="check"><input id="mode-build" type="radio" name="mode" :checked="mode === 'build'" @change="setMode('build')"> Build a MoDMap from your dataset</label>
    <label class="check"><input id="mode-extend" type="radio" name="mode" :checked="mode === 'extend'" @change="setMode('extend')"> Extend an existing MoDMap</label>
  </div>

  <p v-if="mode === 'extend'">If you do not know the accession number of a species, you can
    <a href="https://www.ncbi.nlm.nih.gov/nuccore/?term=Homo+sapiens" target="_blank" rel="noopener">search NCBI</a>.</p>

  <template v-if="mode === 'build'">
    <div class="card">
      <h3>1. Add your sequences</h3>
      <p class="muted">Each sequence becomes a point on the map. Similar ones end up close together. You need at least 5.</p>
      <p>Just trying it out? Load an example:
        <button v-for="(sample, i) in SAMPLES" :id="`dataset${i + 1}`" :key="sample" class="link" @click="loadSample(i)">{{ sample }}</button>
      </p>
      <fieldset v-for="(g, i) in groups" :key="g.id">
        <div v-if="groups.length > 1" class="row">
          <input :id="`nameset${i}`" v-model="g.name" aria-label="Group name">
          <select :id="`colorset${i}`" v-model="g.color" aria-label="Group colour"><option v-for="c in COLORS" :key="c" :value="c">{{ c }}</option></select>
          <span class="swatch" :style="{ background: g.color }"></span>
          <button type="button" class="link" @click="removeGroup(i)">Remove group</button>
        </div>
        <SequenceInputs :group="g" :index="i" :fragment-size="fragments.size" :disabled="status.running" />
      </fieldset>
      <p><button id="addgroup" type="button" :disabled="groups.length >= COLORS.length" @click="addGroup">Add another group</button>
        <span class="muted"> Each group gets its own colour.</span></p>
    </div>

    <div v-if="splitting" class="card">
      <h3>Fragments</h3>
      <p class="muted">Each sequence ticked “Split” is cut into pieces, and each piece becomes a point.</p>
      <label class="field">Length of each piece (bp)
        <input id="fragsize" v-model.number="fragments.size" type="number" :min="MIN_FRAGMENT" step="1">
      </label>
      <label class="field">If the last piece is shorter
        <select id="leftover" v-model="fragments.leftover">
          <option value="drop">Leave it out</option>
          <option value="keep">Keep it as its own point</option>
          <option value="merge">Add it to the piece before</option>
        </select>
      </label>
    </div>

    <div class="card">
      <h3>2. Make the map</h3>
      <details id="moresettings">
        <summary>More settings</summary>
        <label class="field">Length of k-mers
          <select id="kmerslen" v-model.number="k"><option v-for="n in 10" :key="n" :value="n + 2">{{ n + 2 }} bp</option></select>
          <span class="muted">The short DNA words that are compared. 9 suits most data.</span>
        </label>
        <label class="field">Look up taxonomy at NCBI
          <select id="getTaxa" v-model="taxonomy"><option :value="false">No (fast)</option><option :value="true">Yes (slow)</option></select>
          <span class="muted">For accession numbers only.</span>
        </label>
        <label v-if="hasFiles" class="field">A file holding several sequences
          <select id="records" v-model="fragments.records">
            <option value="each">Each sequence is a point</option>
            <option value="join">Join them into one</option>
            <option value="first">Use the first only</option>
          </select>
        </label>
      </details>
      <div v-if="estimate > LARGE" class="note">
        A large build: <template v-if="fetched">fetching {{ fetched.toLocaleString() }} sequences from NCBI takes about {{ minutes.toLocaleString() }} minutes, and </template>computing the distances of {{ estimate.toLocaleString() }} points takes a while. Keep this tab open.
        <span v-if="splitting && estimate > MAX_FRAGMENT_POINTS">With splitting on, at most {{ MAX_FRAGMENT_POINTS.toLocaleString() }} points can be built.</span>
        <span v-if="memory >= 1">It needs roughly {{ memory.toFixed(1) }} GB of memory: the browser may run out, and the work would be lost.</span>
      </div>
      <p><button id="buildmap" class="primary" :disabled="status.running" @click="run">{{ status.running ? 'Computing…' : 'Compute MoDMap' }}</button>
        <span class="muted"> {{ total }} sequence{{ total === 1 ? '' : 's' }}<template v-if="estimate !== total">, about {{ estimate.toLocaleString() }} points</template></span></p>
    </div>
  </template>

  <div v-if="mode === 'extend'" class="card">
    <label class="row">Background map
      <select id="extendmapid" v-model="extend.reference"><option v-for="name in REFERENCE_MAPS" :key="name" :value="name">{{ name }}</option></select>
    </label>
    <label class="check"><input v-model="extend.source" type="radio" value="ncbi"> NCBI accession numbers</label>
    <label class="check"><input v-model="extend.source" type="radio" value="fasta"> FASTA files</label>
    <textarea v-if="extend.source === 'ncbi'" id="extrancbi" v-model="extend.accessions" rows="2" aria-label="Extra accession numbers"></textarea>
    <input v-else id="fastafiles" type="file" multiple aria-label="FASTA files" @change="files = Array.from($event.target.files)">
    <p><button id="loadrefmap" class="primary" @click="loadReference">Continue</button></p>
  </div>

  <div v-if="mode === 'extend' && groups.length" class="card">
    <label class="row">Length of k-mers
      <select id="kmerslen" v-model.number="k"><option v-for="n in 10" :key="n" :value="n + 2">{{ n + 2 }} bp</option></select>
    </label>
    <label class="row">Get taxonomy
      <select id="getTaxa" v-model="taxonomy"><option :value="false">No (fast)</option><option :value="true">Yes (slow)</option></select>
    </label>
    <label class="row">Number of groups
      <select id="numofsets" v-model.number="count">
        <option :value="0">Choose</option>
        <option v-for="n in Math.max(15, count)" :key="n" :value="n">{{ n }}</option>
      </select>
    </label>
    <fieldset v-for="(g, i) in groups" :key="g.id">
      <div class="row">
        <input :id="`nameset${i}`" v-model="g.name" aria-label="Group name">
        <select :id="`colorset${i}`" v-model="g.color" aria-label="Group colour"><option v-for="c in COLORS" :key="c" :value="c">{{ c }}</option></select>
        <span class="swatch" :style="{ background: g.color }"></span>
      </div>
      <textarea :id="`set${i}`" v-model="g.accessions" rows="2" placeholder="Comma separated NCBI accession numbers" aria-label="Accession numbers"></textarea>
    </fieldset>
    <div v-if="estimate > LARGE" class="note">
      A large build: fetching {{ fetched.toLocaleString() }} sequences from NCBI takes about {{ minutes.toLocaleString() }} minutes, and computing the distances adds to that. Keep this tab open.
      <span v-if="memory >= 1">It needs roughly {{ memory.toFixed(1) }} GB of memory: the browser may run out, and the work would be lost.</span>
    </div>
    <p v-if="groups.length"><button id="buildmap" class="primary" :disabled="status.running" @click="run">{{ status.running ? 'Computing…' : 'Compute MoDMap' }}</button> <span class="muted">{{ total }} sequences</span></p>
  </div>

  </fieldset>

  <div v-if="status.running || status.error || status.stopped || result.id" id="stepstatus" class="card" aria-live="polite">
    <p v-if="status.running" class="progress-line">
      <span class="spinner" aria-hidden="true"></span>
      <span>{{ status.step || 'Starting' }}</span>
      <progress v-if="status.fraction !== null" :value="status.fraction" max="1"></progress>
      <span v-if="status.fraction !== null" class="percent">{{ Math.round(status.fraction * 100) }}%</span>
      <button id="stopbuild" type="button" @click="stop">Stop</button>
    </p>
    <p v-if="status.stopped" class="muted">Stopped. Nothing was saved.</p>
    <p v-if="status.error" class="problem">{{ status.error }}</p>
    <template v-if="result.id">
      <p>Done. <a :href="`load.html?mapid=${result.id}`" target="_blank">Show MoDMap</a>
        or <button class="link" @click="result.showText = !result.showText">view contents</button></p>
      <p v-if="result.empty" class="muted">{{ result.empty.toLocaleString() }} fragment{{ result.empty === 1 ? '' : 's' }} without any {{ k }}-mer (unknown letters only) left out.</p>
      <pre v-if="result.showText">{{ result.text }}</pre>
    </template>
  </div>
</template>

<style scoped>
.field { display: flex; flex-direction: column; align-items: flex-start; gap: 4px; margin: 12px 0; }
.field input, .field select { max-width: 100%; }
summary { cursor: pointer; margin: 8px 0; }
h3 { margin: 0 0 6px; }
</style>

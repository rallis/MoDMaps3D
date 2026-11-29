<script setup>
import { computed, reactive, ref, shallowRef } from 'vue';
import JSZip from 'jszip';
import { saveAs } from 'file-saver';
import { accessionList, buildMap, keepMap } from './buildMap.js';
import { memoryNeeded } from '../../core/memory.js';
import { readableMapJson } from '../../core/mapFile.js';
import { loadJson, loadText, queryParams } from '../../io/mapStore.js';
import { getMap } from '../../io/selectionStore.js';

const COLORS = ['blue', 'red', 'green', 'orange', 'magenta', 'yellow', 'brown', 'lime', 'gray', 'pink', 'cyan', 'seagreen', 'olive', 'purple', 'black'];
const REFERENCE_MAPS = [
    'Animalia_mtDNA_ClassAmphibia', 'Animalia_mtDNA_ClassMammalia', 'Animalia_mtDNA_OrderPrimates',
    'Animalia_mtDNA_Vertebrata', 'Animalia_mtDNA_Ins_Mam_Amph', 'Fungi_mtDNA', 'Plants_mtDNA', 'Protists_mtDNA',
    'Protists_ptDNA', 'Archaea_nDNA', 'Bacteria_nDNA', 'Viruses_HIV1', 'Haplogroups_All', 'chimeras1', 'chimeras2',
];
const SAMPLES = ['62 mtDNA primates', '112 mtDNA amphibia', '39 HIV-1 genomes'];

const mode = ref('');
const groups = ref([]);
const k = ref(9);
const taxonomy = ref(false);
const extend = reactive({ reference: 'Animalia_mtDNA_ClassAmphibia', source: 'ncbi', accessions: '' });
const files = shallowRef([]);
// Chosen by the person: get the files and run MDS themselves.
const offline = ref(false);
// From here a build takes long enough to say so.
const LARGE = 2000;
const status = reactive({ running: false, step: '', fraction: null, error: '', stopped: false });
// Of the run in progress, for its Stop button.
let controller = null;
const stop = () => controller?.abort();
const result = reactive({ id: '', text: '', offline: false, showText: false });

const group = (name, color, accessions = '') => ({ name, color, accessions });
const blank = (i) => group(`Set[${i}]`, COLORS[i]);
const count = computed({
    get: () => groups.value.length,
    set: (n) => {
        groups.value = Array.from({ length: n }, (_, i) => groups.value[i] ?? blank(i));
    },
});
const total = computed(() => groups.value.reduce((sum, g) => sum + accessionList(g.accessions).length, 0));
// NCBI is asked for one sequence at a time, a little under one a second.
const minutes = computed(() => Math.ceil((total.value * 0.7) / 60));
const memory = computed(() => memoryNeeded(total.value, k.value));
const fromJson = (g) => group(g.name, g.color, g.accession_numbers.join(','));

function reset() {
    status.error = '';
    status.step = '';
    status.fraction = null;
    status.stopped = false;
    result.id = '';
    result.offline = false;
}

function setMode(next) {
    mode.value = next;
    groups.value = [];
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
        const built = await buildMap({
            groups: groups.value.map((g) => ({ name: g.name, color: g.color, accession_numbers: accessionList(g.accessions) })),
            k: k.value,
            taxonomy: taxonomy.value,
            files: files.value,
            offline: offline.value && total.value > LARGE,
        }, (step, fraction) => {
            status.step = step;
            status.fraction = fraction;
        }, signal);
        if (built.offline) {
            const zip = new JSZip();
            Object.entries(built.offline).forEach(([name, content]) => zip.file(name, content));
            const archive = await zip.generateAsync({ type: 'blob' });
            signal.throwIfAborted();
            saveAs(archive, 'dataForMMA.zip');
            result.offline = true;
        } else {
            result.id = await keepMap(built.map);
            result.text = readableMapJson(localStorage.getItem(result.id) ?? await getMap(result.id));
        }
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

const downloadScript = async (name) => saveAs(new Blob([await loadText(`extra/${name}`)]), name);
</script>

<template>
  <h2>Build your map, for your dataset</h2>
  <div class="card">
    <label class="check"><input id="mode-build" type="radio" name="mode" :checked="mode === 'build'" @change="setMode('build')"> Build a MoDMap from your dataset</label>
    <label class="check"><input id="mode-extend" type="radio" name="mode" :checked="mode === 'extend'" @change="setMode('extend')"> Extend an existing MoDMap</label>
  </div>

  <p>If you do not know the accession number of a species, you can
    <a href="https://www.ncbi.nlm.nih.gov/nuccore/?term=Homo+sapiens" target="_blank" rel="noopener">search NCBI</a>.</p>

  <div v-if="mode === 'build'" class="card">
    <p>Samples you can try:
      <button v-for="(sample, i) in SAMPLES" :id="`dataset${i + 1}`" :key="sample" class="link" @click="loadSample(i)">{{ sample }}</button>
    </p>
  </div>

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

  <div v-if="mode === 'build' || (mode === 'extend' && groups.length)" class="card">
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
    <fieldset v-for="(g, i) in groups" :key="i">
      <div class="row">
        <input :id="`nameset${i}`" v-model="g.name" aria-label="Group name">
        <select :id="`colorset${i}`" v-model="g.color" aria-label="Group colour"><option v-for="c in COLORS" :key="c" :value="c">{{ c }}</option></select>
        <span class="swatch" :style="{ background: g.color }"></span>
      </div>
      <textarea :id="`set${i}`" v-model="g.accessions" rows="2" placeholder="Comma separated NCBI accession numbers" aria-label="Accession numbers"></textarea>
    </fieldset>
    <div v-if="total > LARGE" class="note">
      A large build: fetching {{ total.toLocaleString() }} sequences from NCBI takes about {{ minutes.toLocaleString() }} minutes, and computing the distances adds to that. Keep this tab open.
      <span v-if="memory >= 1">It needs roughly {{ memory.toFixed(1) }} GB of memory: the browser may run out, and the work would be lost.</span>
      <label class="check"><input id="offline" v-model="offline" type="checkbox"> Instead, give me the files to run the last step (MDS) outside the browser</label>
    </div>
    <p v-if="groups.length"><button id="buildmap" class="primary" :disabled="status.running" @click="run">{{ status.running ? 'Computing…' : 'Compute MoDMap' }}</button> <span class="muted">{{ total }} sequences</span></p>
  </div>

  <div v-if="status.running || status.error || status.stopped || result.id || result.offline" id="stepstatus" class="card" aria-live="polite">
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
      <pre v-if="result.showText">{{ result.text }}</pre>
    </template>
    <div v-if="result.offline">
      <p><strong>Continue offline.</strong> <code>dataForMMA.zip</code> was downloaded.</p>
      <ol>
        <li>Extract it into a folder.</li>
        <li>Put <button class="link" @click="downloadScript('mds.py')">mds.py</button> or
          <button class="link" @click="downloadScript('mds.nb')">mds.nb</button> in the same folder and run it.</li>
        <li>Paste the contents of <code>json_mapfile.json</code> into <a href="extra/input.html" target="_blank">this page</a>.</li>
      </ol>
    </div>
  </div>
</template>

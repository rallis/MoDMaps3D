<script setup>
// The sequences of one group: accession numbers and FASTA files, and which of
// them are cut into fragments.
import { computed, ref } from 'vue';
import { accessionList } from './buildMap.js';
import { fromDrop, fromInput } from './localFiles.js';

// Rows drawn in the list; "Split all" covers the others too.
const SHOWN = 200;

const props = defineProps({
    group: { type: Object, required: true },
    index: { type: Number, required: true },
    fragmentSize: { type: [Number, String], required: true },
    disabled: Boolean,
});

// Phones and tablets have no drag and drop, and mostly cannot pick a folder.
const touch = window.matchMedia('(pointer: coarse)').matches;
const over = ref(false);
const note = ref('');

const rows = computed(() => [
    ...[...new Set(accessionList(props.group.accessions))].map((a) => ({ key: `ncbi:${a}`, label: a, kind: 'NCBI' })),
    ...props.group.files.map((f) => ({ key: `file:${f.path}`, label: f.path, kind: 'file' })),
]);
const allSplit = computed(() => rows.value.length > 0 && rows.value.every((r) => r.key in props.group.split));
const someSplit = computed(() => rows.value.some((r) => r.key in props.group.split));

function toggle(key, on) {
    if (!on) delete props.group.split[key];
    else if (!(key in props.group.split)) props.group.split[key] = '';
}

function add({ files, skipped }) {
    const known = new Set(props.group.files.map((f) => f.path));
    const fresh = files.filter((f) => !known.has(f.path));
    props.group.files = [...props.group.files, ...fresh];
    const repeated = files.length - fresh.length;
    note.value = [
        skipped ? `${skipped} file${skipped === 1 ? ' that is' : 's that are'} not FASTA left out.` : '',
        repeated ? `${repeated} already in the list.` : '',
        !files.length && !skipped ? 'No files found.' : '',
    ].filter(Boolean).join(' ');
}

function picked(event) {
    add(fromInput(event.target.files));
    event.target.value = ''; // the same choice can be made again
}

async function dropped(event) {
    over.value = false;
    if (props.disabled) return;
    try {
        add(await fromDrop(event.dataTransfer));
    } catch (e) {
        note.value = `Could not read what was dropped: ${e.message}`;
    }
}

function clearFiles() {
    for (const f of props.group.files) delete props.group.split[`file:${f.path}`];
    props.group.files = [];
    note.value = '';
}
</script>

<template>
  <div :id="`drop${index}`" class="drop" :class="{ over }" @dragover.prevent="over = !disabled" @dragleave="over = false" @drop.prevent="dropped">
    <label class="field">NCBI accession numbers
      <textarea :id="`set${index}`" v-model="group.accessions" rows="2" placeholder="e.g. NC_012920.1, NC_001643.1"></textarea>
    </label>
    <p class="helptext muted"><a href="https://www.ncbi.nlm.nih.gov/nuccore/?term=Homo+sapiens" target="_blank" rel="noopener">Find a number at NCBI</a></p>
    <p class="helptext">And/or FASTA files from this device <span class="muted">(read here, not uploaded)</span></p>
    <div class="row">
      <label class="button pick">Choose files<input :id="`files${index}`" type="file" class="unseen" multiple @change="picked"></label>
      <label v-if="!touch" class="button pick">Choose folder<input :id="`folder${index}`" type="file" class="unseen" webkitdirectory @change="picked"></label>
      <span v-if="!touch" class="muted">or drag them into this box</span>
      <button v-if="group.files.length" type="button" class="link" @click="clearFiles">Remove {{ group.files.length }} file{{ group.files.length === 1 ? '' : 's' }}</button>
    </div>
    <p v-if="note" class="muted" role="status">{{ note }}</p>
    <template v-if="rows.length">
      <p class="helptext">Long sequence, such as a whole genome? Tick “Split” to cut it into pieces.</p>
      <label v-if="rows.length > 1" class="check"><input :id="`splitall${index}`" type="checkbox" :checked="allSplit" :indeterminate="someSplit && !allSplit" @change="rows.forEach((r) => toggle(r.key, $event.target.checked))"> Split all {{ rows.length.toLocaleString() }}</label>
      <ul class="sequences">
        <li v-for="row in rows.slice(0, SHOWN)" :key="row.key">
          <span class="name">{{ row.label }} <span class="muted">{{ row.kind }}</span></span>
          <label class="check"><input type="checkbox" :checked="row.key in group.split" :aria-label="`Split ${row.label}`" @change="toggle(row.key, $event.target.checked)"> Split</label>
          <label v-if="row.key in group.split" class="size">
            <input v-model="group.split[row.key]" type="number" min="100" step="1" :placeholder="String(fragmentSize)" :aria-label="`Fragment size for ${row.label}`"> bp
          </label>
        </li>
      </ul>
      <p v-if="rows.length > SHOWN" class="muted">{{ (rows.length - SHOWN).toLocaleString() }} more not listed; “Split all” includes them.</p>
    </template>
  </div>
</template>

<style scoped>
.drop { border: 1px dashed var(--line); border-radius: 8px; padding: 8px; }
.drop.over { border-color: var(--accent); background: var(--bg); }
.pick:focus-within { outline: 2px solid var(--accent); outline-offset: 1px; }
.unseen { position: absolute; width: 1px; height: 1px; opacity: 0; overflow: hidden; }
.sequences { list-style: none; margin: 4px 0; padding: 0; max-height: 220px; overflow: auto; }
.sequences li { display: flex; flex-wrap: wrap; align-items: center; gap: 4px 10px; border-top: 1px solid var(--line); }
.field { display: block; margin: 4px 0; }
.helptext { margin: 6px 0; }
.sequences .check { margin: 3px 0; flex: none; }
.name { flex: 1 1 140px; overflow-wrap: anywhere; }
.size input { width: 120px; }
</style>

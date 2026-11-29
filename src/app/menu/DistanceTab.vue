<script setup>
import { reactive, ref } from 'vue';
import { aidDistance } from '../../core/distance.js';
import { NcbiClient } from '../../io/ncbi.js';
import { sequenceInfo } from './buildMap.js';

const form = reactive({ first: '', second: '', k: 9 });
const running = ref(false);
const error = ref('');
const result = ref(null);

async function compute() {
    error.value = '';
    result.value = null;
    running.value = true;
    try {
        const client = new NcbiClient();
        const options = { k: form.k, taxonomy: false, client };
        const first = await sequenceInfo(form.first.trim(), options);
        const second = await sequenceInfo(form.second.trim(), options);
        result.value = { k: form.k, infos: [first.info, second.info], distance: aidDistance(first.signature, second.signature) };
    } catch (e) {
        error.value = e.message;
    } finally {
        running.value = false;
    }
}

function sample(first, second) {
    Object.assign(form, { first, second });
    compute();
}
</script>

<template>
  <h2>Compute a distance</h2>
  <p>The approximated information distance (AID), between 0 and 1, for two NCBI sequences.</p>
  <form class="card" @submit.prevent="compute">
    <p>Samples:
      <button id="aid1" type="button" class="link" @click="sample('NC_012920', 'NC_001643')">H.sapiens vs P.troglodytes</button>
      <button id="aid2" type="button" class="link" @click="sample('NC_012920', 'NC_011137')">H.sapiens vs H.neanderthalensis</button>
    </p>
    <label class="row">First accession <input id="seq0" v-model="form.first" required></label>
    <label class="row">Second accession <input id="seq1" v-model="form.second" required></label>
    <label class="row">k-mer size <input id="aid-kmer-size" v-model.number="form.k" type="number" min="2" max="12" step="1"></label>
    <button id="computedist" type="submit" class="primary" :disabled="running">Compute AID distance</button>
  </form>
  <div v-if="running || error || result" id="aidinfo" class="card" aria-live="polite">
    <p v-if="running"><span class="spinner" aria-hidden="true"></span>Fetching from NCBI and computing…</p>
    <p v-if="error" class="problem">{{ error }}</p>
    <template v-if="result">
      <p v-for="info in result.infos" :key="info.accession_number">
        <strong>{{ info.accession_number }}</strong>, length {{ info.sequence_length }}<br>{{ info.header }}
      </p>
      <p class="big">AID (k={{ result.k }}): {{ result.distance.toFixed(5) }}</p>
    </template>
  </div>
</template>

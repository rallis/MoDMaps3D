<script setup>
import { onMounted, ref, shallowRef } from 'vue';
import { loadJson, loadMap, queryParams } from '../../io/mapStore.js';
import { legendEntries } from '../../core/MoDMap.js';

const categories = ref([]);
const chosen = ref('');
const preview = shallowRef(null);
const error = ref('');

onMounted(async () => {
    try {
        const catalog = await loadJson('extra/maps.json');
        categories.value = queryParams().dev === 'true' ? [...catalog.maps, ...catalog.dev] : catalog.maps;
    } catch (e) {
        error.value = e.message;
    }
});

async function choose(name) {
    chosen.value = name;
    preview.value = null;
    error.value = '';
    try {
        const map = await loadMap(name);
        if (chosen.value !== name) return;
        const parts = map.caption.split('#');
        preview.value = {
            name,
            size: map.size,
            title: parts.length > 1 ? parts[0] : map.legendLabels.join(', '),
            details: parts.slice(1, 4),
            average: parts[4],
            legend: legendEntries(map.legendLabels, map.legendColors),
        };
    } catch (e) {
        error.value = e.message;
    }
}
</script>

<template>
  <h2>Explore available MoDMaps</h2>
  <p>Pick a map to preview it, then open it in 3D.</p>
  <div class="columns">
    <div>
      <details v-for="group in categories" :key="group.category" class="card">
        <summary>{{ group.category }} <span class="badge">{{ group.files.length }}</span></summary>
        <ul class="files">
          <li v-for="file in group.files" :key="file">
            <button class="link" :class="{ active: chosen === file }" @click="choose(file)">{{ file }}</button>
          </li>
        </ul>
      </details>
    </div>
    <div id="filecontent">
      <p v-if="error" class="problem">{{ error }}</p>
      <p v-else-if="chosen && !preview">Loading…</p>
      <div v-else-if="preview" class="card">
        <h3>{{ preview.title }}</h3>
        <ul>
          <li v-for="(line, i) in preview.details" :key="i">{{ line }}</li>
          <li v-if="preview.average">Avg. sequence length: {{ preview.average }}</li>
          <li>{{ preview.size }} points</li>
        </ul>
        <ul class="legend">
          <li v-for="(item, i) in preview.legend" :key="i" :class="{ heading: item.heading }"><span class="swatch" :style="{ background: item.color }"></span>{{ item.text }}</li>
        </ul>
        <a class="button primary" :href="`load.html?mapid=${preview.name}`" target="_blank">Show Map</a>
      </div>
    </div>
  </div>
</template>

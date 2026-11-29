<script setup>
import { computed, onMounted, ref } from 'vue';
import { loadJson, queryParams } from '../../io/mapStore.js';

const maps = ref([]);
const extra = ref([]);
// Maps made by users of the site: published ones in maps/custom/, and those
// saved on this computer in maps/saved/ (development server only).
const experimental = ref([]);

async function listed(folder, local) {
    try {
        return (await loadJson(`maps/${folder}/index.json`)).map((m) => ({ ...m, folder, local }));
    } catch {
        return []; // none yet
    }
}
const filter = ref('');
const error = ref('');

onMounted(async () => {
    experimental.value = [
        ...await listed('custom', false),
        ...(import.meta.env.DEV ? await listed('saved', true) : []),
    ];
    try {
        maps.value = await loadJson('maps/json/index.json');
        // ?dev=true also lists the experimental maps.
        if (queryParams().dev === 'true') extra.value = (await loadJson('maps/maps.json')).dev;
    } catch (e) {
        error.value = e.message;
    }
});

const categories = computed(() => {
    const needle = filter.value.trim().toLowerCase();
    const shown = maps.value.filter((m) => `${m.title} ${m.subject} ${m.material} ${m.category} ${m.about ?? ''} ${m.year}`.toLowerCase().includes(needle));
    return [...new Set(shown.map((m) => m.category))].map((name) => ({ name, maps: shown.filter((m) => m.category === name) }));
});

const experiments = computed(() => {
    const needle = filter.value.trim().toLowerCase();
    return experimental.value.filter((m) => `${m.title} ${m.material} experimental`.toLowerCase().includes(needle));
});

const pretty = (file) => file.replace(/^tmp\//, '').replace(/\.txt$/, '').replace(/_/g, ' ');
</script>

<template>
  <input v-model="filter" type="search" class="filter" placeholder="Filter maps" aria-label="Filter maps">
  <p v-if="error" class="problem">{{ error }}</p>
  <section v-for="category in categories" :key="category.name">
    <h3 class="category">{{ category.name }}</h3>
    <div class="cards">
      <a v-for="map in category.maps" :key="map.slug" class="card map-card" :href="`load.html?map=${map.slug}`">
        <strong>{{ map.title }}</strong>
        <span v-if="map.about" class="about">{{ map.about }}</span>
        <span class="muted">{{ map.material }}</span>
        <span class="foot">
          <span class="count">{{ map.points.toLocaleString() }} points</span>
          <span class="year" :class="{ new: map.year >= 2026 }">{{ map.year }}</span>
        </span>
      </a>
    </div>
  </section>
  <section v-if="experiments.length" id="experimental">
    <h3 class="category">Experimental maps</h3>
    <div class="cards">
      <a v-for="map in experiments" :key="`${map.folder}/${map.slug}`" class="card map-card" :href="`load.html?mapid=${map.folder}/${map.slug}.json`">
        <strong>{{ map.title }}</strong>
        <span class="muted">{{ map.material }}</span>
        <span v-if="map.local" class="muted">On this computer only</span>
        <span class="foot"><span class="count">{{ map.points.toLocaleString() }} points</span></span>
      </a>
    </div>
  </section>
  <p v-if="maps.length && !categories.length && !experiments.length" class="muted">No map matches.</p>
  <section v-for="group in extra" :key="group.category">
    <h3 class="category">{{ group.category }} (experimental)</h3>
    <ul class="files">
      <li v-for="file in group.files" :key="file"><a :href="`load.html?mapid=${file}`">{{ pretty(file) }}</a></li>
    </ul>
  </section>
</template>

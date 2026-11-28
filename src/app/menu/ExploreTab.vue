<script setup>
import { computed, onMounted, ref } from 'vue';
import { loadJson, queryParams } from '../../io/mapStore.js';

const maps = ref([]);
const extra = ref([]);
const filter = ref('');
const error = ref('');

onMounted(async () => {
    try {
        maps.value = await loadJson('maps/json/index.json');
        // ?dev=true also lists the experimental maps.
        if (queryParams().dev === 'true') extra.value = (await loadJson('extra/maps.json')).dev;
    } catch (e) {
        error.value = e.message;
    }
});

const categories = computed(() => {
    const needle = filter.value.trim().toLowerCase();
    const shown = maps.value.filter((m) => `${m.title} ${m.subject} ${m.material} ${m.category}`.toLowerCase().includes(needle));
    return [...new Set(shown.map((m) => m.category))].map((name) => ({ name, maps: shown.filter((m) => m.category === name) }));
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
        <span class="muted">{{ map.material }}</span>
        <span class="count">{{ map.points.toLocaleString() }} points</span>
      </a>
    </div>
  </section>
  <p v-if="maps.length && !categories.length" class="muted">No map matches.</p>
  <section v-for="group in extra" :key="group.category">
    <h3 class="category">{{ group.category }} (experimental)</h3>
    <ul class="files">
      <li v-for="file in group.files" :key="file"><a :href="`load.html?mapid=${file}`">{{ pretty(file) }}</a></li>
    </ul>
  </section>
</template>

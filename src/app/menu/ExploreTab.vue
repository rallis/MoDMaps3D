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
        if (dev) extra.value = (await loadJson('maps/maps.json')).dev;
    } catch (e) {
        error.value = e.message;
    }
});

// ?dev=true also lists the experimental maps, among them those made in 2026.
const dev = queryParams().dev === 'true';
const isNew = (m) => m.year >= 2026;
const matching = (list, text) => {
    const needle = filter.value.trim().toLowerCase();
    return list.filter((m) => text(m).toLowerCase().includes(needle));
};
const words = (m) => `${m.title} ${m.subject} ${m.material} ${m.category} ${m.about ?? ''} ${m.year}`;

const categories = computed(() => {
    const shown = matching(maps.value.filter((m) => !isNew(m)), words);
    return [...new Set(shown.map((m) => m.category))].map((name) => ({ name, maps: shown.filter((m) => m.category === name) }));
});

const experiments = computed(() => [
    ...matching(dev ? maps.value.filter(isNew) : [], (m) => `${words(m)} experimental`)
        .map((m) => ({ ...m, key: m.slug, href: `load.html?map=${m.slug}` })),
    ...matching(experimental.value, (m) => `${m.title} ${m.material} experimental`)
        .map((m) => ({ ...m, key: `${m.folder}/${m.slug}`, href: `load.html?mapid=${m.folder}/${m.slug}.json` })),
]);

const pretty = (file) => file.replace(/^tmp\//, '').replace(/\.json$/, '').replace(/_/g, ' ');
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
      <a v-for="map in experiments" :key="map.key" class="card map-card" :href="map.href">
        <strong>{{ map.title }}</strong>
        <span v-if="map.about" class="about">{{ map.about }}</span>
        <span class="muted">{{ map.material }}</span>
        <span v-if="map.local" class="muted">On this computer only</span>
        <span class="foot">
          <span class="count">{{ map.points.toLocaleString() }} points</span>
          <span v-if="map.year" class="year" :class="{ new: isNew(map) }">{{ map.year }}</span>
        </span>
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

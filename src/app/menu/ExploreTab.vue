<script setup>
import { computed, onMounted, ref } from 'vue';
import { loadJson, queryParams } from '../../io/mapStore.js';

const maps = ref([]);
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

// Experimental maps in rows of those to be compared: a map and its filtered one
// share a row, and maps saved or made by users come last.
const rows = computed(() => {
    const out = new Map();
    for (const map of experiments.value) {
        const row = map.folder ?? (map.slug.startsWith('haplogroups-series') ? 'series' : map.slug.startsWith('haplogroups') ? map.slug.replace(/-max2unknown|-2026-\d+$/g, '') : 'others');
        out.set(row, [...(out.get(row) ?? []), map]);
    }
    return [...out].map(([key, maps]) => ({ key, maps }));
});
</script>

<template>
  <input v-model="filter" type="search" class="filter" placeholder="Filter maps" aria-label="Filter maps">
  <p v-if="error" class="problem">{{ error }}</p>
  <section v-for="category in categories" :key="category.name">
    <h3 class="category">{{ category.name }}</h3>
    <div class="cards">
      <a v-for="map in category.maps" :key="map.slug" class="card map-card" :href="`load.html?map=${map.slug}`">
        <strong>{{ map.title }}</strong>
        <ul v-if="map.about && map.about.includes('\n')" class="about"><li v-for="line in map.about.split('\n')" :key="line">{{ line }}</li></ul>
        <span v-else-if="map.about" class="about">{{ map.about }}</span>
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
    <div v-for="row in rows" :key="row.key" class="cards">
      <a v-for="map in row.maps" :key="map.key" class="card map-card" :href="map.href">
        <strong>{{ map.title }}</strong>
        <ul v-if="map.about && map.about.includes('\n')" class="about"><li v-for="line in map.about.split('\n')" :key="line">{{ line }}</li></ul>
        <span v-else-if="map.about" class="about">{{ map.about }}</span>
        <span class="muted">{{ map.material }}</span>
        <span class="foot">
          <span class="count">{{ map.points.toLocaleString() }} points</span>
          <span class="badges">
            <span v-if="map.local" class="year local" title="Saved on this computer; not on the published site">Local only</span>
            <span v-if="map.year" class="year" :class="{ new: isNew(map) }">{{ map.year }}</span>
          </span>
        </span>
      </a>
    </div>
  </section>
  <p v-if="maps.length && !categories.length && !experiments.length" class="muted">No map matches.</p>
</template>

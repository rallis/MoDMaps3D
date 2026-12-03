<script setup>
import { computed, onMounted, ref } from 'vue';
import { loadJson, queryParams } from '../../io/mapStore.js';
import AboutLine from './AboutLine.vue';
import { LAYOUT_SCORES } from '../../core/layoutScores.js';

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

// ?dev=true also lists the maps marked dev in the catalog.
const dev = queryParams().dev === 'true';
const isNew = (m) => m.year >= 2026;
const matching = (list, text) => {
    const needle = filter.value.trim().toLowerCase();
    return list.filter((m) => text(m).toLowerCase().includes(needle));
};
const words = (m) => `${m.title} ${m.subject} ${m.material} ${m.category} ${m.about ?? ''} ${m.year}`;

// 2026 maps join their category after the older maps; the
// human haplogroup ones go in rows of their own, a map and its filtered one together.
const rowOf = (m) => (m.slug.startsWith('haplogroups-series') ? 'series' : m.slug.replace(/-max2unknown|-2026-\d+$/g, ''));
const isHaplo2026 = (m) => isNew(m) && m.slug.startsWith('haplogroups');

const categories = computed(() => {
    const shown = matching(maps.value.filter((m) => !m.dev), words);
    return [...new Set(shown.map((m) => m.category))].map((name) => {
        const inCategory = shown.filter((m) => m.category === name);
        const rows = [{ key: 'main', maps: inCategory.filter((m) => !isHaplo2026(m)) }];
        for (const m of inCategory.filter(isHaplo2026)) {
            const key = rowOf(m);
            const row = rows.find((r) => r.key === key);
            if (row) row.maps.push(m); else rows.push({ key, maps: [m] });
        }
        return { name, rows };
    });
});

// Maps made by users first, then (with ?dev=true) the catalog's dev maps, last on the page.
const experiments = computed(() => [
    ...matching(experimental.value, (m) => `${m.title} ${m.material} experimental`)
        .map((m) => ({ ...m, key: `${m.folder}/${m.slug}`, href: `load.html?mapid=${m.folder}/${m.slug}.json` })),
    ...matching(dev ? maps.value.filter((m) => m.dev) : [], (m) => `${words(m)} experimental`)
        .map((m) => ({ ...m, key: m.slug, href: `load.html?map=${m.slug}` })),
]);

// For each map and number, the best layout (lowest stress, highest rank correlation) is shown in bold.
const best = (tag, field) => {
    const values = LAYOUT_SCORES.methods.map(({ key }) => LAYOUT_SCORES.scores[key][tag][field]);
    return field === 'stress' ? Math.min(...values) : Math.max(...values);
};

const rows = computed(() => {
    const out = new Map();
    for (const map of experiments.value) {
        const key = map.folder ?? map.dev;
        out.set(key, [...(out.get(key) ?? []), map]);
    }
    return [...out].map(([key, maps]) => ({ key, maps }));
});

// Rows shown after the score table: the human map laid out by PaCMAP.
const AFTER_TABLE = ['pacmap-human'];
const rowsBeforeTable = computed(() => rows.value.filter((r) => !AFTER_TABLE.includes(r.key)));
const rowsAfterTable = computed(() => rows.value.filter((r) => AFTER_TABLE.includes(r.key)));
</script>

<template>
  <input v-model="filter" type="search" class="filter" placeholder="Filter maps" aria-label="Filter maps">
  <p v-if="error" class="problem">{{ error }}</p>
  <section v-for="category in categories" :key="category.name">
    <h3 class="category">{{ category.name }}</h3>
    <div v-for="row in category.rows" :key="row.key" class="cards">
      <a v-for="map in row.maps" :key="map.slug" class="card map-card" :href="`load.html?map=${map.slug}`">
        <strong>{{ map.title }}</strong>
        <ul v-if="map.about && map.about.includes('\n')" class="about"><li v-for="line in map.about.split('\n')" :key="line"><AboutLine :text="line" /></li></ul>
        <span v-else-if="map.about" class="about"><AboutLine :text="map.about" /></span>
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
    <!-- The score table is about the four 2016 maps, so the rows after it (the human map) come last. -->
    <template v-for="(group, i) in [rowsBeforeTable, rowsAfterTable]" :key="i">
      <div v-if="i === 1 && dev && !filter.trim()" class="scores">
        <h4>How well each layout follows the distance matrix</h4>
        <p class="muted">Over 400,000 random pairs of points. Stress: 0 is perfect, lower is better. Rank correlation: 1 is perfect, higher is better. The best of each column is in bold. The hyperbolic layout is scored with true hyperbolic distances, not the distances in its radial view.</p>
        <div class="scroll">
          <table>
            <thead>
              <tr>
                <th rowspan="2">Layout</th>
                <th v-for="m in LAYOUT_SCORES.maps" :key="m.tag" colspan="2">{{ m.title }} ({{ m.points.toLocaleString() }})</th>
              </tr>
              <tr>
                <template v-for="m in LAYOUT_SCORES.maps" :key="m.tag"><th>Stress</th><th>Rank corr.</th></template>
              </tr>
            </thead>
            <tbody>
              <tr v-for="method in LAYOUT_SCORES.methods" :key="method.key">
                <th scope="row">{{ method.label }}</th>
                <template v-for="m in LAYOUT_SCORES.maps" :key="m.tag">
                  <td class="num" :class="{ top: LAYOUT_SCORES.scores[method.key][m.tag].stress === best(m.tag, 'stress') }">{{ LAYOUT_SCORES.scores[method.key][m.tag].stress.toFixed(2) }}</td>
                  <td class="num" :class="{ top: LAYOUT_SCORES.scores[method.key][m.tag].rank === best(m.tag, 'rank') }">{{ LAYOUT_SCORES.scores[method.key][m.tag].rank.toFixed(2) }}</td>
                </template>
              </tr>
            </tbody>
          </table>
        </div>
      </div>
      <div v-for="row in group" :key="row.key" class="cards" :class="{ four: row.maps.length === 4 }">
        <a v-for="map in row.maps" :key="map.key" class="card map-card" :href="map.href">
          <strong>{{ map.title }}</strong>
          <ul v-if="map.about && map.about.includes('\n')" class="about"><li v-for="line in map.about.split('\n')" :key="line"><AboutLine :text="line" /></li></ul>
          <span v-else-if="map.about" class="about"><AboutLine :text="map.about" /></span>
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
    </template>
  </section>
  <p v-if="maps.length && !categories.length && !experiments.length" class="muted">No map matches.</p>
</template>

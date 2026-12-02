<script setup>
// The list of hulls: where we are in the hierarchy, and its sub-groups.
import { computed } from 'vue';

const props = defineProps({
    kind: { type: String, required: true },
    path: { type: Array, required: true },
    groups: { type: Array, required: true }, // [{ name, color, indices }]
    others: { type: Number, default: 0 },
    links: { type: Boolean, default: true },
    split: { type: Boolean, default: false },
    mixed: { type: Boolean, default: false },
    clusters: { type: Array, default: null }, // [{ name, color, indices }] when they ignore the groups
    cell: { type: Number, required: true },
    defaultCell: { type: Number, required: true },
    matrix: { type: Boolean, default: false }, // whether this map's distances can be read
    near: { type: Boolean, default: false },
    nearNote: { type: String, default: '' },
    folded: { type: Boolean, default: false },
});
const emit = defineEmits(['go', 'links', 'split', 'hover', 'select', 'close', 'fold', 'cell', 'mixed', 'near']);

const LEVEL = { taxonomy: 'Taxonomy', haplogroup: 'Haplogroups', group: 'Map groups' };
const LISTED = 12;
const WITHIN = { taxonomy: 'Clusters respect taxonomy', haplogroup: 'Clusters respect haplogroups', group: 'Clusters respect map groups' };
const GROUPS = { taxonomy: 'Taxa groups', haplogroup: 'Haplogroups', group: 'Map groups' };
// Long lineages keep their last few levels.
const crumbs = computed(() => props.path.map((name, i) => ({ name, depth: i + 1 })).slice(-3));
</script>

<template>
  <section id="hullCard" class="float hull-card" aria-label="Convex hulls">
    <header>
      <button class="hull-toggle" :aria-expanded="!folded" @click="emit('fold', !folded)">
        Convex hulls · {{ LEVEL[kind] }} <span>{{ folded ? '▸' : '▾' }}</span>
      </button>
      <button class="close" aria-label="Turn convex hulls off" @click="emit('close')">×</button>
    </header>
    <div v-show="!folded">
    <div class="segmented modes" role="group" aria-label="What is wrapped">
      <button :class="{ active: !split }" :aria-pressed="!split" @click="emit('split', false)">{{ GROUPS[kind] }}</button>
      <button :class="{ active: split }" :aria-pressed="split" @click="emit('split', true)">Clusters</button>
    </div>
    <p class="crumbs">
      <button class="link" @click="emit('go', 0)">Top</button>
      <span v-if="path.length > crumbs.length" class="muted">… </span>
      <template v-for="crumb in crumbs" :key="crumb.depth">
        <span class="muted">›</span>
        <button class="link" @click="emit('go', crumb.depth)">{{ crumb.name }}</button>
      </template>
    </p>
    <template v-if="clusters">
      <ul>
        <li v-for="(cluster, i) in clusters.slice(0, LISTED)" :key="i" @mouseenter="emit('hover', i)" @mouseleave="emit('hover', -1)">
          <span class="swatch" :style="{ background: cluster.color }"></span>
          <span class="hull-name" :title="cluster.name">{{ cluster.name }}</span>
          <span class="muted">{{ cluster.indices.length.toLocaleString() }}</span>
          <button class="hull-select" :aria-label="`Select cluster ${i + 1}`" @click="emit('select', cluster)">Select</button>
        </li>
      </ul>
      <p v-if="clusters.length > LISTED" class="muted">{{ (clusters.length - LISTED).toLocaleString() }} smaller clusters are drawn but not listed.</p>
    </template>
    <template v-else>
      <ul v-if="groups.length">
        <li v-for="(group, i) in groups" :key="group.name" @mouseenter="emit('hover', i)" @mouseleave="emit('hover', -1)">
          <span class="swatch" :style="{ background: group.color }"></span>
          <button class="hull-name" :title="`Show the sub-groups of ${group.name}`" @click="emit('go', path.length + 1, group.name)">{{ group.name }}</button>
          <span class="muted">{{ group.indices.length.toLocaleString() }}</span>
          <button class="hull-select" :aria-label="`Select ${group.name}`" @click="emit('select', group)">Select</button>
        </li>
      </ul>
      <p v-else class="muted">No further sub-groups here.</p>
      <p v-if="others" class="muted">{{ others.toLocaleString() }} more points in smaller groups, not drawn.</p>
    </template>
    <template v-if="split">
      <label class="check"><input type="checkbox" :checked="!mixed" @change="emit('mixed', !$event.target.checked)"> {{ WITHIN[kind] }}</label>
      <div class="cell-size">
        <label>Cluster cube size: {{ cell.toFixed(2) }}
          <input id="hullCell" type="range" min="0.03" max="0.3" step="0.01" :value="cell" @input="emit('cell', Number($event.target.value))">
        </label>
        <p class="muted note-small">Smaller splits into more clusters.
          <button v-if="cell !== defaultCell" class="link" @click="emit('cell', defaultCell)">Reset to {{ defaultCell }}</button></p>
      </div>
    </template>
    <label class="check"><input type="checkbox" :checked="links" @change="emit('links', $event.target.checked)"> Link nearest {{ split ? 'clusters' : 'groups' }} (centres)</label>
    <label v-if="matrix" class="check"><input type="checkbox" :checked="near" @change="emit('near', $event.target.checked)"> Link nearest {{ split ? 'clusters' : 'groups' }} (closest pair)</label>
    <p v-if="matrix && near && nearNote" class="muted note-small">{{ nearNote }}</p>
    <p class="muted note-small">{{ split ? 'A cluster is a set of nearby points in the three axes shown.' : 'Each hull contains every point of its group.' }}
      Centres are measured on the map, in its 5 dimensions<span v-if="matrix">; closest pairs (thick lines) come from the distance matrix, so they can look long here</span>.
      Links are not an evolutionary tree.</p>
    </div>
  </section>
</template>

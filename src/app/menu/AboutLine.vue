<script setup>
import { computed } from 'vue';

// One line of a map card. "Haplogrep 3.3.2" gets a tooltip naming the tree behind it.
const props = defineProps({ text: { type: String, required: true } });
const TIP = 'Haplogrep 3.3.2 with PhyloTree 17, forensic update 1.3';
const pieces = computed(() => props.text.split(/(Haplogrep 3\.3\.2)/).filter(Boolean));
</script>

<template>
  <template v-for="(piece, i) in pieces" :key="i"><abbr v-if="piece === 'Haplogrep 3.3.2'" class="tip" :title="TIP">{{ piece }}</abbr><template v-else>{{ piece }}</template></template>
</template>

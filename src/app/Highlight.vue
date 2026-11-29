<script setup>
// Text with every occurrence of the query marked. Never builds HTML from strings.
import { computed } from 'vue';

const props = defineProps({ text: { type: String, default: '' }, query: { type: String, default: '' } });

const parts = computed(() => {
    const text = String(props.text);
    const needle = props.query.toLowerCase();
    if (!needle) return [{ text, hit: false }];
    const lower = text.toLowerCase();
    const out = [];
    let from = 0;
    for (let at = lower.indexOf(needle); at >= 0; at = lower.indexOf(needle, from)) {
        if (at > from) out.push({ text: text.slice(from, at), hit: false });
        out.push({ text: text.slice(at, at + needle.length), hit: true });
        from = at + needle.length;
    }
    if (from < text.length) out.push({ text: text.slice(from), hit: false });
    return out;
});
</script>

<template><span><template v-for="(part, i) in parts" :key="i"><mark v-if="part.hit">{{ part.text }}</mark><template v-else>{{ part.text }}</template></template></span></template>

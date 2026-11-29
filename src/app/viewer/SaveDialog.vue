<script setup>
// Save the map on screen to this computer's homepage (development server only).
import { onMounted, ref } from 'vue';
import { serializeMapJson } from '../../core/mapFile.js';

const props = defineProps({
    map: { type: Object, required: true },
    origin: { type: Object, default: null },
});
const emit = defineEmits(['close']);

const title = ref(props.map.caption.split('#')[0]);
const input = ref(null);
const saving = ref(false);
const saved = ref(null);
const error = ref('');

onMounted(() => input.value?.select());

async function save() {
    saving.value = true;
    error.value = '';
    try {
        // Record where it came from, so distances and sub-maps keep working.
        const text = serializeMapJson(Object.assign(Object.create(Object.getPrototypeOf(props.map)), props.map,
            props.origin ? { source: props.origin } : {}));
        const response = await fetch('__save-map', {
            method: 'POST',
            headers: { 'Content-Type': 'application/json' },
            body: JSON.stringify({ title: title.value, text }),
        });
        const body = await response.json().catch(() => ({}));
        if (!response.ok) throw new Error(body.error ?? `status ${response.status}`);
        saved.value = body;
    } catch (e) {
        error.value = `Could not save: ${e.message}`;
    } finally {
        saving.value = false;
    }
}
</script>

<template>
  <div class="dialog-backdrop" @click.self="emit('close')">
    <section id="saveDialog" class="float dialog" role="dialog" aria-modal="true" aria-label="Save to the homepage">
      <header>
        <h2>Save to the homepage</h2>
        <button class="close" aria-label="Close" @click="emit('close')">×</button>
      </header>
      <template v-if="saved">
        <p>Saved as <code>{{ saved.file }}</code>. It is now under <strong>Experimental maps</strong>, on this computer only.</p>
        <p><a class="button primary" href="index.html">Go to the homepage</a></p>
      </template>
      <form v-else @submit.prevent="save">
        <label class="row">Name <input id="saveName" ref="input" v-model="title" maxlength="100" required></label>
        <p class="muted">{{ map.size.toLocaleString() }} points<span v-if="origin">, from the published {{ origin.map }} map (distances stay available)</span>.</p>
        <p><button id="saveConfirm" class="primary" type="submit" :disabled="saving">{{ saving ? 'Saving…' : 'Save' }}</button></p>
        <p v-if="error" class="problem">{{ error }}</p>
      </form>
    </section>
  </div>
</template>

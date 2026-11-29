<script setup>
// Every key and gesture of the viewer; opened with Shift + ?.
import { onMounted, ref } from 'vue';

const emit = defineEmits(['close']);
const closeButton = ref(null);
onMounted(() => closeButton.value?.focus());

// Each entry: [keys, what they do]. A key group is a list; groups are alternatives.
const SECTIONS = [
    ['Move', [
        [[['W'], ['S']], 'Move the camera up and down'],
        [[['A'], ['D']], 'Move the camera left and right'],
        [[['E'], ['Q']], 'Zoom in and out'],
        [[['← ↑ → ↓']], 'Rotate the map'],
        [[['Ctrl', 'Alt', 'R']], 'Reset the camera'],
    ]],
    ['Find and show', [
        [[['/'], ['Ctrl', 'F']], 'Search'],
        [[['↑'], ['↓'], ['Enter']], 'Pick a search result'],
        [[['Ctrl', 'Alt', 'S']], 'Select on and off'],
        [[['Ctrl', 'Alt', 'M']], 'Settings'],
        [[['Ctrl', 'Alt', 'N']], 'Legend'],
        [[['Esc']], 'Clear the point and the selection, or close'],
        [[['?']], 'Show or hide this list'],
    ]],
    ['Mouse', [
        [[['Drag']], 'Rotate the map'],
        [[['Scroll']], 'Zoom'],
        [[['Click']], 'Keep a point’s details'],
    ]],
    ['While selecting', [
        [[['Drag']], 'Draw around points'],
        [[['Space']], 'Hold to rotate instead'],
        [[['Shift']], 'Add to the selection (drawing, or clicking a taxonomy name)'],
        [[['Alt']], 'Remove from the selection'],
    ]],
];
</script>

<template>
  <div class="dialog-backdrop" @click.self="emit('close')">
    <section id="shortcutsDialog" class="float dialog shortcuts" role="dialog" aria-modal="true" aria-label="Keyboard shortcuts">
      <header>
        <h2>Keyboard shortcuts</h2>
        <button ref="closeButton" class="close" aria-label="Close" @click="emit('close')">×</button>
      </header>
      <div class="columns">
        <div v-for="[heading, rows] in SECTIONS" :key="heading" class="group">
          <h3>{{ heading }}</h3>
          <dl>
            <template v-for="[keys, what] in rows" :key="what">
              <dt>
                <template v-for="(together, i) in keys" :key="i">
                  <span v-if="i" class="muted">or</span>
                  <span class="together"><kbd v-for="key in together" :key="key">{{ key }}</kbd></span>
                </template>
              </dt>
              <dd>{{ what }}</dd>
            </template>
          </dl>
        </div>
      </div>
      <p class="muted">On a Mac, Alt is the ⌥ Option key.</p>
    </section>
  </div>
</template>

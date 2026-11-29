<script setup>
import { CHOICES, choice, setTheme } from './theme.js';

const ICONS = { system: '◐', light: '☀', dark: '☾' };
</script>

<template>
  <div class="segmented" role="group" aria-label="Theme">
    <button v-for="value in CHOICES" :key="value" :class="{ active: choice === value }" :aria-pressed="choice === value"
      :title="`${value} theme`" :aria-label="`${value} theme`" @click="setTheme(value)">{{ ICONS[value] }}</button>
  </div>
</template>

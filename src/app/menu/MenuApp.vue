<script setup>
import { onBeforeUnmount, ref, watch } from 'vue';
import ExploreTab from './ExploreTab.vue';
import BuildTab from './BuildTab.vue';
import DistanceTab from './DistanceTab.vue';
import ThemeToggle from '../ThemeToggle.vue';
import HomeVideo from './HomeVideo.vue';
import { queryParams } from '../../io/mapStore.js';
import { trackTab } from '../analytics.js';

const TABS = [
    ['explore', 'Maps'],
    ['build', 'Build or extend'],
    ['distance', 'Distance'],
    ['about', 'About'],
];
// Each tab has an address (index.html#build), so that reloading, bookmarks and the
// back button work. The site is plain files, so a path such as /build would not.
const fromAddress = () => {
    const name = window.location.hash.slice(1);
    return TABS.some(([id]) => id === name) ? name : null;
};
const tab = ref(fromAddress() ?? (queryParams().dataset ? 'build' : 'explore'));
// The first one is counted by the page load itself.
watch(tab, (id) => trackTab(id, TABS.find(([name]) => name === id)[1]));

function open(id) {
    if (id === tab.value) return;
    tab.value = id;
    const { pathname, search } = window.location;
    window.history.pushState(null, '', `${pathname}${search}${id === 'explore' ? '' : `#${id}`}`);
}

const follow = () => (tab.value = fromAddress() ?? 'explore');
window.addEventListener('popstate', follow);
window.addEventListener('hashchange', follow);
onBeforeUnmount(() => {
    window.removeEventListener('popstate', follow);
    window.removeEventListener('hashchange', follow);
});
</script>

<template>
  <header class="navbar">
    <button class="brand" @click="open('explore')">MoDMaps3D</button>
    <nav class="tabs">
      <button v-for="[id, label] in TABS" :key="id" :class="{ active: tab === id }" @click="open(id)">{{ label }}</button>
    </nav>
    <div class="nav-end">
      <ThemeToggle />
    </div>
  </header>
  <main class="page">
    <!-- v-show keeps a running computation and typed input when switching tabs -->
    <section v-show="tab === 'explore'">
      <div class="hero">
        <h1>Molecular Distance Maps 3D</h1>
        <p class="muted">Each point is a DNA sequence. Sequences with similar k-mer composition sit close together.</p>
      </div>
      <HomeVideo :shown="tab === 'explore'" />
      <ExploreTab />
    </section>
    <section v-show="tab === 'build'"><BuildTab /></section>
    <section v-show="tab === 'distance'"><DistanceTab /></section>
    <section v-if="tab === 'about'">
      <h2>About</h2>
      <p>Built with <span role="img" aria-label="love">❤️</span> by Rallis Karamichalis in 2016. Upgraded in 2026.</p>
      <p>
        <a class="repo" href="https://github.com/rallis/MoDMaps3D/" target="_blank" rel="noopener">
          <!-- GitHub's mark -->
          <svg viewBox="0 0 16 16" width="18" height="18" aria-hidden="true"><path fill="currentColor" d="M8 0C3.58 0 0 3.58 0 8c0 3.54 2.29 6.53 5.47 7.59.4.07.55-.17.55-.38 0-.19-.01-.82-.01-1.49-2.01.37-2.53-.49-2.69-.94-.09-.23-.48-.94-.82-1.13-.28-.15-.68-.52-.01-.53.63-.01 1.08.58 1.23.82.72 1.21 1.87.87 2.33.66.07-.52.28-.87.51-1.07-1.78-.2-3.64-.89-3.64-3.95 0-.87.31-1.59.82-2.15-.08-.2-.36-1.02.08-2.12 0 0 .67-.21 2.2.82.64-.18 1.32-.27 2-.27.68 0 1.36.09 2 .27 1.53-1.04 2.2-.82 2.2-.82.44 1.1.16 1.92.08 2.12.51.56.82 1.27.82 2.15 0 3.07-1.87 3.75-3.65 3.95.29.25.54.73.54 1.48 0 1.07-.01 1.93-.01 2.2 0 .21.15.46.55.38A8.01 8.01 0 0 0 16 8c0-4.42-3.58-8-8-8z" /></svg>
          github.com/rallis/MoDMaps3D
        </a>
      </p>
    </section>
  </main>
</template>

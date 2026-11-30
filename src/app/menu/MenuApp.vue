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
      <a class="classic-link" href="classic/index.html" title="Open the classic MoDMaps3D">2016 version</a>
    </div>
  </header>
  <main class="page">
    <!-- v-show keeps a running computation and typed input when switching tabs -->
    <section v-show="tab === 'explore'">
      <div class="hero">
        <h1>Molecular Distance Maps 3D</h1>
        <p class="muted">Each point is a DNA sequence. Sequences with similar composition sit close together.</p>
      </div>
      <HomeVideo :shown="tab === 'explore'" />
      <ExploreTab />
    </section>
    <section v-show="tab === 'build'"><BuildTab /></section>
    <section v-show="tab === 'distance'"><DistanceTab /></section>
    <section v-if="tab === 'about'">
      <h2>About</h2>
      <p>Built with <span role="img" aria-label="love">❤️</span> by Rallis Karamichalis in 2016. Upgraded in 2026.</p>
      <p>Code: <a href="https://github.com/rallis/MoDMaps3D/" target="_blank" rel="noopener">github.com/rallis/MoDMaps3D</a></p>
      <h3>Viewer shortcuts</h3>
      <ul>
        <li>Drag to rotate, scroll or pinch to zoom, click a point to select it; on a touch screen, drag with two fingers to move</li>
        <li>A / D move the camera left and right, W / S up and down, E / Q zoom in and out</li>
        <li>Arrow keys rotate</li>
        <li>/ or Ctrl + F search, Ctrl + Alt + R reset the camera</li>
        <li>Ctrl + Alt + S select, Ctrl + Alt + M settings, Ctrl + Alt + N legend</li>
        <li>On a map, Shift + ? lists every shortcut</li>
      </ul>
    </section>
  </main>
</template>

<script setup>
import { ref } from 'vue';
import ExploreTab from './ExploreTab.vue';
import BuildTab from './BuildTab.vue';
import DistanceTab from './DistanceTab.vue';
import { queryParams } from '../../io/mapStore.js';

const TABS = [
    ['home', 'Home'],
    ['explore', 'Explore a Map'],
    ['build', 'Build or Extend a Map'],
    ['distance', 'Compute a distance'],
    ['about', 'About'],
];
const tab = ref(queryParams().dataset ? 'build' : 'home');
</script>

<template>
  <header class="masthead">
    <h1>MoDMaps3D</h1>
    <p>Three dimensional Molecular Distance Maps</p>
  </header>
  <nav class="tabs">
    <button v-for="[id, label] in TABS" :key="id" :class="{ active: tab === id }" @click="tab = id">{{ label }}</button>
  </nav>
  <main class="page">
    <section v-if="tab === 'home'">
      <h2>Welcome to MoDMaps3D!</h2>
      <div class="cards">
        <button class="card action" @click="tab = 'explore'"><strong>Explore a Map</strong>Browse the built-in maps, with information on every genomic sequence.</button>
        <button class="card action" @click="tab = 'build'"><strong>Build or Extend a Map</strong>Make a map from your own sequences, or add them to an existing one.</button>
        <button class="card action" @click="tab = 'distance'"><strong>Compute a distance</strong>Compare any two DNA sequences by NCBI accession number.</button>
      </div>
    </section>
    <!-- v-show keeps a running computation and typed input when switching tabs -->
    <section v-show="tab === 'explore'"><ExploreTab /></section>
    <section v-show="tab === 'build'"><BuildTab /></section>
    <section v-show="tab === 'distance'"><DistanceTab /></section>
    <section v-if="tab === 'about'">
      <h2>About</h2>
      <p>Coded by Rallis Karamichalis, 2016.</p>
      <p>Code: <a href="https://github.com/rallis/MoDMaps3D/" target="_blank" rel="noopener">github.com/rallis/MoDMaps3D</a></p>
      <h3>Viewer shortcuts</h3>
      <ul>
        <li>Drag to rotate, scroll or pinch to zoom, click a point to select it</li>
        <li>A / D move the camera left and right, W / S up and down, E / Q zoom in and out</li>
        <li>Ctrl + arrows rotate</li>
        <li>Ctrl + F search, Ctrl + Alt + R reset the camera</li>
        <li>Ctrl + Alt + M toggles the right panel, Ctrl + Alt + N the left one</li>
      </ul>
    </section>
  </main>
</template>

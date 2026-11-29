<script setup>
import { ref, watch } from 'vue';

const props = defineProps({ shown: Boolean });
const video = ref(null);
// Bound addresses, so that the build leaves them alone: img/ is served as it is.
const source = 'img/video/modmaps3d.mp4';
const poster = 'img/video/poster.jpg';

// The tab is only hidden, so the sound would go on.
watch(() => props.shown, (shown) => shown || video.value.pause());
</script>

<template>
  <!-- preload none: only the picture is downloaded until play is pressed -->
  <video ref="video" class="home-video" :src="source" :poster="poster" controls loop playsinline preload="none" aria-label="MoDMaps3D video" />
</template>

<script setup>
import { ref, watch } from 'vue';

const props = defineProps({ shown: Boolean });
const video = ref(null);
// Until the first play there is one large button over the whole picture.
const started = ref(false);
// Bound addresses, so that the build leaves them alone: img/ is served as it is.
const source = 'img/video/modmaps3d.mp4';
const poster = 'img/video/poster.jpg';

// The tab is only hidden, so the sound would go on.
watch(() => props.shown, (shown) => shown || video.value.pause());
</script>

<template>
  <div class="home-video-box">
    <!-- preload none: only the picture is downloaded until play is pressed -->
    <video ref="video" class="home-video" :src="source" :poster="poster" :controls="started" loop playsinline preload="none"
      aria-label="MoDMaps3D video" @play="started = true" />
    <button v-if="!started" class="home-play" aria-label="Play video" @click="video.play()">
      <span><svg viewBox="0 0 24 24" width="34" height="34" aria-hidden="true"><path fill="currentColor" d="M8 5v14l11-7z" /></svg></span>
    </button>
  </div>
</template>

<script setup>
import { nextTick, ref } from 'vue';

// The video element exists only while the dialog is open: nothing is downloaded
// before it is asked for, and closing it stops the sound.
// A bound address, so that the build leaves it alone: img/ is served as it is.
const source = 'img/video/modmaps3d.mp4';
const open = ref(false);
const dialog = ref(null);

async function show() {
    open.value = true;
    await nextTick();
    dialog.value.showModal();
}
</script>

<template>
  <button type="button" class="watch" @click="show">▶ Watch the video</button>
  <dialog v-if="open" ref="dialog" class="video-dialog" aria-label="MoDMaps3D video" @close="open = false" @click.self="dialog.close()">
    <button type="button" class="video-close" aria-label="Close the video" @click="dialog.close()">✕</button>
    <video :src="source" controls autoplay playsinline />
  </dialog>
</template>

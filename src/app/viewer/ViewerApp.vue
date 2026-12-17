<script setup>
import { computed, markRaw, nextTick, onBeforeUnmount, onMounted, reactive, ref, shallowRef, watch } from 'vue';
import { MapViewer } from '../../viewer/MapViewer.js';
import { cgrImage, distanceFolder, findMap, isDifferences } from '../../core/catalog.js';
import { differenceRows, loadDifferences } from '../../io/differences.js';
import { submatrixFiles } from '../../core/distances.js';
import { legendEntries } from '../../core/MoDMap.js';
import { hasMatrix, loadDistance, loadMap, loadTexts, queryParams, recoverOrigin } from '../../io/mapStore.js';
import { originOf, selectionId } from '../../core/subset.js';
import { getMap } from '../../io/selectionStore.js';
import { speciesPhoto } from '../../io/photo.js';
import { pointsWithTerm, taxonomyRows } from '../../core/taxonomy.js';
import { combine, pointInPolygon } from '../../core/selection.js';
import { centroid, childGroups, clouds, composition, hierarchy, pointsUnder, spanningTree, startPath } from '../../core/hulls.js';
import { contrastColor } from '../../core/colors.js';
import HullCard from './HullCard.vue';
import BuildPanel from './BuildPanel.vue';
import SaveDialog from './SaveDialog.vue';
import ShortcutsDialog from './ShortcutsDialog.vue';
import { takeScreenshot } from './screenshot.js';
import Highlight from '../Highlight.vue';
import ThemeToggle from '../ThemeToggle.vue';
import { keepPref, readPrefs } from '../prefs.js';
import { trackShared } from '../analytics.js';
import { decodePick, encodePick, query as queryString } from '../../core/viewState.js';
import { CHOICES, choice, dark, pointColor, setTheme } from '../theme.js';

const RESULTS = 50;
const params = queryParams();
// ?map=<short name> is the current form; ?mapid=<file> is kept for old links.
// ?from=<map>&of=<size>&rows=<bits> says how to rebuild a map made from a selection.
// With only that, the source map is shown and the selection built from it.
const rebuilding = !!(params.from && params.rows && !params.map && !params.mapid);
const requested = params.map ?? params.mapid ?? params.from ?? '';
const known = findMap(requested);
const mapid = known?.slug ?? requested;
const number = (value, fallback) => (Number.isFinite(parseFloat(value)) ? parseFloat(value) : fallback);
const dimension = (value, fallback) => ([1, 2, 3, 4, 5].includes(Number(value)) ? Number(value) : fallback);
const isLocal = /^(local\d*$|sel-)/.test(mapid);
const onward = window.location.search.slice(1).split('&').filter((p) => !/^(map|mapid)=/.test(p)).join('&');
// Where this map's published distances and images are, if anywhere.
const origin = shallowRef(null);
// Maps made by the Python pipeline name their own folder.
const matrixPresent = ref(false);
const folder = computed(() => {
    const name = origin.value ? origin.value.folder ?? distanceFolder(origin.value.map) : null;
    return name && matrixPresent.value && map.value?.distMatrixAvailable !== false ? name : null;
});
watch(origin, async (value) => {
    matrixPresent.value = false;
    const name = value ? value.folder ?? distanceFolder(value.map) : null;
    if (name) matrixPresent.value = await hasMatrix(name);
});
const phone = window.innerWidth <= 700;

/**
 * Where a map's distances are. Maps of differences find their points by
 * accession, whatever rows they may have recorded before.
 */
async function findOrigin(m, name) {
    const found = originOf(m, name);
    const distances = found && distanceFolder(found.map);
    if (!isDifferences(distances)) return found;
    const at = await differenceRows(m, distances).catch(() => null);
    return at && { map: found.map, ...at };
}
// Settled once the origin is known: what depends on it waits for this.
let originKnown = Promise.resolve();

let defaultColor = '';
const prefs = readPrefs();
// Settings and the note about points open by themselves only where there is room.
const wide = window.innerWidth >= 1100;
// A switch that is on unless the link, or else an earlier choice, turned it off.
function wanted(name) {
    return params[name] ? params[name] !== '0' : prefs[name] !== false;
}
const stage = ref(null);
const searchBox = ref(null);
// Point data stays out of Vue's change tracking.
const map = shallowRef(null);
let viewer = null;

const error = ref('');
const radius = number(params.radius, 0.04);
const settings = reactive({
    dims: [dimension(params.dim1, 1), dimension(params.dim2, 2), dimension(params.dim3, 3)],
    radius: radius > 0 && radius <= 0.1 ? radius : 0.04,
    // Chosen from the map's colours once it is loaded, unless the link says.
    color: /^[0-9a-f]{6}$/i.test(params.highlightcolor) ? `#${params.highlightcolor.toLowerCase()}` : '#ffe600',
    hover: wanted('hover'),
});
// A theme in a link applies to this visit without being stored.
if (CHOICES.includes(params.theme)) setTheme(params.theme, { keep: false });
// A clicked point stays; hovering does not replace it until it is closed.
const pinned = ref(false);

// How to deselect. Shown on every click on a point (and on the first hover of a
// visit), goes away by itself, and is never shown again once the user closes it.
const HINT_KEY = 'hint-esc-dismissed';
const hint = ref(false);
let hintTimer = null;
let hintShown = false;

function showHint({ hover }) {
    // Hovering selects again and again, so it only counts once.
    if (hover && hintShown) return;
    hintShown = true;
    try {
        if (localStorage.getItem(HINT_KEY)) return;
    } catch {
        // without storage the hint simply shows again next time
    }
    hint.value = true;
    clearTimeout(hintTimer);
    hintTimer = setTimeout(() => (hint.value = false), 7000);
}

function dismissHint() {
    hint.value = false;
    clearTimeout(hintTimer);
    try {
        localStorage.setItem(HINT_KEY, '1');
    } catch {
        // see showHint
    }
}
const open = reactive({ legend: prefs.legend ?? !phone, settings: wide && prefs.settings !== false, results: false });
const pointHelp = ref(wide && prefs.pointHelp !== false);

// Settings shrunk to its heading; opening it again always shows all of it.
const settingsFolded = ref(false);
watch(() => open.settings, () => (settingsFolded.value = false));

function togglePanel(name, value = !open[name]) {
    open[name] = value;
    keepPref(name, value);
}

function closePointHelp() {
    pointHelp.value = false;
    keepPref('pointHelp', false);
}
const query = ref('');
const hits = shallowRef([]);
const cursor = ref(0);
const selected = ref(null);
const measure = reactive({ from: null, to: null, value: '', error: '' });
const toast = ref('');
// Saving to the homepage needs the development server on this computer.
const canSave = import.meta.env.DEV && isLocal;
const saving = ref(false);
const shortcuts = ref(false);
const selection = shallowRef([]);
const selecting = ref(false);
const selectMode = ref('new');
const outline = shallowRef([]);
const building = shallowRef(null);
// Value, label, and what the next outline does.
const MODES = [
    ['new', 'Replace', 'Your outline becomes the selection.'],
    ['add', 'Add', 'Points inside your outline are added.'],
    ['remove', 'Remove', 'Points inside your outline are taken out.'],
    ['keep', 'Narrow down', 'Only selected points that are also inside your outline stay.'],
];
const modeHelp = computed(() => MODES.find(([value]) => value === selectMode.value)[2]);
// Holding Space rotates without leaving Draw.
const peeking = ref(false);

const title = computed(() => {
    if (known) return known.title;
    if (mapid.startsWith('sel-')) return map.value?.caption.split('#')[0] ?? 'Your selection';
    return isLocal ? 'Your map' : mapid;
});
// A name cut off by the narrow top bar: a tap shows all of it, the next tap anywhere hides it.
const fullTitle = ref(false);
function toggleTitle(e) {
    const heading = e.currentTarget;
    fullTitle.value = !fullTitle.value && (heading.scrollHeight > heading.clientHeight + 1 || heading.scrollWidth > heading.clientWidth);
}
const subtitle = computed(() => {
    const [, material, count, distance, average] = map.value?.caption.split('#') ?? [];
    return [material, count, distance, average && average !== 'NA' ? `average length ${average}` : '']
        .filter(Boolean).join(' · ');
});
const legend = computed(() => {
    if (!map.value) return [];
    const entries = legendEntries(map.value.legendLabels, map.value.legendColors);
    const nested = entries.some((e) => e.heading);
    // In maps with headings, the black entries under them are sub-groups without a colour.
    return entries.map((e) => ({ ...e, child: nested && !e.heading && e.color === 'black' }));
});

document.title = `${title.value} · MoDMaps3D`;

function marked() {
    if (selected.value !== null) return [selected.value];
    if (selection.value.length) return selection.value;
    return query.value.length >= 2 ? hits.value : [];
}

function setSelection(indices) {
    chosenTerm.value = '';
    selection.value = indices;
    selected.value = null;
    viewer.highlight(marked());
}

function setSelecting(value) {
    selecting.value = value;
    peeking.value = false;
    outline.value = [];
    open.results = false;
    if (value) selected.value = null;
    viewer.highlight(marked());
}

const toggleSelecting = () => setSelecting(!selecting.value);

function onSpace(e) {
    if (e.code !== 'Space' || !selecting.value || building.value || shortcuts.value || e.target.closest?.('input, select, textarea')) return;
    // Also stops Space from pressing the button that has focus.
    e.preventDefault();
    peeking.value = e.type === 'keydown';
    if (peeking.value) outline.value = [];
}

const stopPeeking = () => (peeking.value = false);

// Drawing an outline on the overlay.
function drawStart(e) {
    if (e.button !== 0) return;
    e.currentTarget.setPointerCapture(e.pointerId);
    outline.value = [[e.clientX, e.clientY]];
}

function drawMove(e) {
    if (outline.value.length) outline.value = [...outline.value, [e.clientX, e.clientY]];
}

function drawEnd(e) {
    const polygon = outline.value;
    outline.value = [];
    if (polygon.length < 3) return;
    const mode = e.shiftKey ? 'add' : e.altKey ? 'remove' : selectMode.value;
    setSelection(combine(selection.value, viewer.pointsInside(polygon, pointInPolygon), mode));
}

// The term last used to select, to mark it in the panel.
const chosenTerm = ref('');
let termOnly = false;

// Click a taxonomy name to select everything sharing it; Shift adds, Alt removes.
// The details stay open, so one can go on up or down the lineage.
function selectTerm(label, term, e) {
    const mode = e.shiftKey ? 'add' : e.altKey ? 'remove' : 'new';
    selection.value = combine(selection.value, pointsWithTerm(map.value, label, term), mode);
    chosenTerm.value = `${label}:${term}`;
    termOnly = mode === 'new';
    // The group is now marked in its own colour: mouseover carries on.
    pinned.value = false;
    // With hulls on, the name clicked also becomes the place they show.
    if (hulls.on && tree.value?.kind === 'taxonomy' && label === 'Taxonomy') {
        const path = tree.value.paths[selected.value] ?? [];
        const at = path.indexOf(term);
        if (at >= 0) {
            hulls.hover = -1;
            hulls.path = path.slice(0, at + 1);
        }
    }
    if (selected.value === null) viewer.highlight(selection.value);
    else lookAt(selected.value, selection.value);
}

const useMatches = () =>setSelection([...hits.value].sort((a, b) => a - b));

function build(indices) {
    open.results = false;
    open.settings = false;
    building.value = [...indices];
}

// Hulls: on by default on every map.
const HULL_COLORS = ['#e8590c', '#7048e8', '#0ca678', '#d6336c', '#1c7ed6', '#f59f00', '#5c940d', '#495057'];
// The side of the cubes that decide which points are one cluster; the map is 2 wide.
const CELL = 0.08;
const cellSize = (value) => Math.min(0.3, Math.max(0.03, number(value, CELL)));
// split: wrap clusters of nearby points rather than each group; mixed: clusters take no notice of the groups.
const hulls = reactive({ on: false, path: [], links: wanted('links'),
    split: params.split ? params.split !== '0' : prefs.split === true,
    mixed: params.mixed ? params.mixed === '1' : prefs.mixed === true, cell: cellSize(params.hullcell ?? prefs.clusterCell), near: params.near ? params.near === '1' : prefs.near === true, hover: -1 });
const cardFolded = ref(prefs.cardFolded ?? window.innerWidth <= 700);

// A switch the person set: applied now and kept.
function setHulls(name, value) {
    hulls[name] = value;
    // The default is not kept as a choice, so that a new default reaches everyone who never moved the slider.
    if (name === 'cell') keepPref('clusterCell', value === CELL ? undefined : value);
    else keepPref(name === 'on' ? 'hulls' : name, value);
}

function foldCard(value) {
    cardFolded.value = value;
    keepPref('cardFolded', value);
}
const tree = shallowRef(null);

const hullGroups = computed(() => {
    if (!hulls.on || !tree.value) return { groups: [], others: 0 };
    const { groups, others } = childGroups(tree.value, hulls.path);
    return { groups: groups.map((g, i) => ({ ...g, color: HULL_COLORS[i % HULL_COLORS.length] })), others };
});

// What is wrapped: shells for the scene, the points of each wrapped piece (in the shells' order),
// and, for clusters that ignore the groups, the list of them.
const hullShapes = computed(() => {
    const shapes = { shells: [], pieces: [], clusters: null };
    if (!hulls.on || !tree.value) return shapes;
    const m = map.value;
    const [x, y, z] = [0, 1, 2].map((axis) => settings.dims[axis]);
    const place = (i) => {
        const c = m.points[i].coords;
        return [c[x - 1] || 0, c[y - 1] || 0, c[z - 1] || 0];
    };
    shapes.place = place;
    const split = (indices) => {
        const at = new Map();
        const positions = indices.map((i) => {
            const position = place(i);
            at.set(position, i);
            return position;
        });
        return clouds(positions, hulls.cell).map((part) => ({ positions: part, indices: part.map((p) => at.get(p)) }));
    };
    const add = (color, parts) => {
        shapes.shells.push({ color, parts: parts.map((p) => p.positions) });
        shapes.pieces.push(...parts.map((p) => p.indices));
    };
    if (hulls.split && hulls.mixed) {
        const found = split(pointsUnder(tree.value, hulls.path)).sort((a, b) => b.indices.length - a.indices.length);
        shapes.clusters = found.map((cluster, i) => {
            const color = HULL_COLORS[i % HULL_COLORS.length];
            add(color, [cluster]);
            return { color, indices: cluster.indices, name: composition(tree.value, hulls.path, cluster.indices) };
        });
    } else {
        for (const g of hullGroups.value.groups) {
            add(g.color, hulls.split ? split(g.indices) : [{ positions: g.indices.map(place), indices: g.indices }]);
        }
    }
    return shapes;
});

function drawHulls() {
    if (!viewer) return;
    if (!hulls.on) {
        viewer.clearHulls();
        return;
    }
    const { shells, pieces } = hullShapes.value;
    const links = hulls.links ? spanningTree(pieces.map((indices) => centroid(map.value, indices))) : [];
    const { shapes, pairs } = closest.value;
    const bridges = hulls.near && shapes === hullShapes.value ? pairs.map((p) => [shapes.place(p.from), shapes.place(p.to)]) : [];
    const accent = getComputedStyle(document.documentElement).getPropertyValue('--accent').trim();
    viewer.setHulls(shells, links, hulls.hover, bridges, accent);
}

// Links by closest pair read the distances, only once asked for. A large view
// takes long, so it is worked out in a worker, and past this size not at all.
const NEAR_LIMIT = 10000;
const closest = shallowRef({ shapes: null, pairs: [] });
const nearNote = ref('');
let held = null; // the distances last read: { folder, at: point -> row of them, data }
let search = null; // the worker at work

async function distancesAmong(name, indices) {
    if (held?.folder === name && indices.length === held.at.size && indices.every((i) => held.at.has(i))) return held;
    const { rows: all, size } = origin.value;
    const rows = indices.map((i) => all[i]);
    const onProgress = (done, total) => (nearNote.value = `Loading distances… ${done}/${total}`);
    nearNote.value = 'Loading distances…';
    const data = isDifferences(name)
        ? { differences: await loadDifferences(name, rows, { onProgress }) }
        : { published: { folder: name, rows, size, texts: await loadTexts(submatrixFiles(name, rows, size).map((f) => f.url), { onProgress }) } };
    held = { folder: name, at: new Map(indices.map((i, k) => [i, k])), data };
    return held;
}

async function findClosest() {
    const shapes = hullShapes.value;
    const name = folder.value;
    search?.terminate();
    search = null;
    nearNote.value = '';
    if (!hulls.near || !name || shapes.pieces.length < 2) return;
    const stale = () => shapes !== hullShapes.value || !hulls.near; // something else is wanted by now
    try {
        const indices = shapes.pieces.flat();
        if (indices.length > NEAR_LIMIT) {
            nearNote.value = `Too many points (${indices.length.toLocaleString()}; the limit is ${NEAR_LIMIT.toLocaleString()}). Open a smaller group.`;
            return;
        }
        const { at, data } = await distancesAmong(name, indices);
        if (stale()) return;
        // The worker counts by row of the distances; links go back to points.
        const point = [...at.keys()];
        const worker = (search = new Worker(new URL('../../workers/closest.worker.js', import.meta.url), { type: 'module' }));
        const working = `Working out closest pairs among ${indices.length.toLocaleString()} points`;
        nearNote.value = `${working}…`;
        worker.onmessage = ({ data: message }) => {
            if (worker !== search || stale()) return;
            if (message.type === 'progress') {
                nearNote.value = `${working}… ${Math.floor(message.fraction * 100)}%`;
                return;
            }
            worker.terminate();
            search = null;
            if (message.type === 'error') {
                nearNote.value = message.message;
                return;
            }
            closest.value = { shapes, pairs: message.pairs.map((p) => ({ ...p, from: point[p.from], to: point[p.to] })) };
            nearNote.value = '';
            drawHulls();
        };
        worker.onerror = () => (nearNote.value = 'The browser could not finish this. Open a smaller group.');
        worker.postMessage({ pieces: shapes.pieces.map((p) => p.map((i) => at.get(i))), ...data });
    } catch (e) {
        if (!stale()) nearNote.value = e.message;
    }
}
watch(() => [hulls.near, hullShapes.value, folder.value], findClosest);

watch(() => hulls.on, (on) => {
    if (on && !tree.value) {
        tree.value = hierarchy(map.value);
        hulls.path = startPath(tree.value);
    }
    drawHulls();
});
watch(() => [hulls.path, hulls.links, hulls.split, hulls.mixed, hulls.cell, hulls.near, hulls.hover], drawHulls);

function goHulls(depth, name) {
    hulls.hover = -1;
    if (name !== undefined) hulls.path = [...hulls.path, name];
    // "Top" skips the levels every point shares.
    else hulls.path = depth ? hulls.path.slice(0, depth) : startPath(tree.value);
}

function paint() {
    if (!viewer) return;
    const style = getComputedStyle(document.documentElement);
    viewer.setScene(style.getPropertyValue('--scene').trim(), style.getPropertyValue('--scene-edge').trim());
    const m = map.value;
    const [x, y, z] = settings.dims;
    viewer.highlightColor = settings.color;
    viewer.setPoints(
        m.points.map((p) => [p.coords[x - 1] || 0, p.coords[y - 1] || 0, p.coords[z - 1] || 0]),
        m.pointColors().map((name) => pointColor(name, dark.value)),
        Math.max(0.005, Math.min(0.1, number(settings.radius, 0.04))));
    viewer.highlight(marked());
    drawHulls();
}

watch(dark, () => nextTick(paint));
watch(() => [...settings.dims, settings.radius], paint);
watch(() => settings.color, (color) => viewer?.setHighlightColor(color));
watch(() => settings.hover, (value) => {
    if (viewer) viewer.hoverSelect = value;
});

function select(index, { hover = false } = {}) {
    if (hover && (pinned.value || index === selected.value)) return;
    pinned.value = !hover;
    showHint({ hover });
    selected.value = index;
    if (!hover) open.results = false;
    // A drawn selection stays visible around the point being looked at. So do
    // search matches while only hovering, or they would vanish at the first move.
    const matches = hover && query.value.length >= 2 ? hits.value : [];
    lookAt(index, selection.value.length ? selection.value : matches);
}

// A point chosen from the search results: also shown where it is, for a moment.
function pick(index) {
    select(index);
    viewer.locate(index);
}

// With nothing else marked the point takes the highlight colour; otherwise it
// gets its own, so that it can be told apart from the others.
function lookAt(index, others) {
    if (!others.length) {
        viewer.highlight([index]);
        return;
    }
    viewer.highlight(others);
    viewer.focus(index, dark.value ? '#ffffff' : '#000000');
}

// Esc: nothing stays marked.
function clearAll() {
    viewer.stopLocating();
    clearTimeout(hintTimer);
    hint.value = false;
    pinned.value = false;
    selected.value = null;
    selection.value = [];
    chosenTerm.value = '';
    query.value = '';
    hits.value = [];
    open.results = false;
    viewer.highlight([]);
}

// A click anywhere else closes the search results; the matches stay marked.
// A button clicked or tapped does not keep the focus, whose outline the browser would show again later.
// Keys leave it alone (their clicks count no presses).
function dropFocus(e) {
    if (e.detail) e.target.closest?.('button')?.blur();
}

function closeResults(e) {
    if (!e.target.closest?.('.title h1, .full-title')) fullTitle.value = false;
    if (!e.target.closest?.('.shot')) shooting.value = false;
    if (e.target.closest?.('.search')) return;
    open.results = false;
    if (document.activeElement === searchBox.value) searchBox.value.blur();
}

const showResults = () => (open.results = query.value.length > 0);

function clearSelection() {
    viewer.stopLocating();
    hint.value = false;
    pinned.value = false;
    selected.value = null;
    viewer.highlight(marked());
}

function onSearch() {
    selected.value = null;
    cursor.value = 0;
    hits.value = query.value.length >= 2 ? map.value.search(query.value) : [];
    open.results = query.value.length > 0;
    // While typing, show the matches; a drawn selection returns afterwards.
    viewer.highlight(query.value.length >= 2 ? hits.value : marked());
}

function onSearchKey(e) {
    const last = Math.min(hits.value.length, RESULTS) - 1;
    if (e.key === 'ArrowDown') cursor.value = Math.min(last, cursor.value + 1);
    else if (e.key === 'ArrowUp') cursor.value = Math.max(0, cursor.value - 1);
    else if (e.key === 'Enter' && hits.value.length) pick(hits.value[cursor.value]);
    else if (e.key === 'Escape') open.results = false;
    else return;
    e.preventDefault();
}

const results = computed(() => hits.value.slice(0, RESULTS).map((index) => {
    const m = map.value;
    const row = { index, acc: m.label(index, 'Acc') ?? '', name: m.label(index, 'Name') ?? '', extra: '' };
    const needle = query.value.toLowerCase();
    if (!row.acc.toLowerCase().includes(needle) && !row.name.toLowerCase().includes(needle)) {
        // Show the part of the taxonomy that matched.
        const text = String(m.label(index, 'Taxa') ?? m.label(index, 'BioInfo') ?? '');
        const at = Math.max(0, text.toLowerCase().indexOf(needle) - 30);
        row.extra = `${at ? '…' : ''}${text.slice(at, at + 80)}`;
    }
    return row;
}));

// Settings that opened by themselves sit at the right edge, clear of the map,
// and give way to a point's details. Asked for by hand, they sit beside them.
const docked = ref(true);
const settingsShown = computed(() => open.settings && !(docked.value && (details.value || selecting.value)));

function toggleSettings() {
    const show = !settingsShown.value;
    docked.value = false;
    togglePanel('settings', show);
}

const details = computed(() => {
    const m = map.value;
    const i = selected.value;
    if (!m || i === null) return null;
    const acc = m.label(i, 'Acc') ?? m.label(i, 'AsmAcc') ?? '';
    // Maps built from sequences start their names with the accession, shown below anyway.
    let name = m.label(i, 'Name') ?? acc;
    if (acc && name.startsWith(acc)) name = name.slice(acc.length).replace(/^\.\d+/, '').trim() || name;
    const words = name.replace(/mitochondrion|complete genome|complete sequence/g, ' ').trim();
    return {
        name,
        acc,
        ncbi: acc ? `https://www.ncbi.nlm.nih.gov/${/^GC[AF]/.test(acc) ? 'assembly' : 'nuccore'}/${encodeURIComponent(acc)}` : null,
        images: m.googleImagesEnabled ? `https://www.google.com/search?tbm=isch&q=${encodeURIComponent(words)}` : null,
        color: pointColor(m.pointColors()[i], dark.value),
        rows: m.labelNames
            .map((label, column) => ({ label, value: String(m.points[i].labels[column]) }))
            .filter((row) => !['Acc', 'Name', 'Index'].includes(row.label) && row.value && row.value !== 'undefined')
            .flatMap((row) => (row.label === 'Taxa' ? taxonomyRows(row.value) : [row])),
        image: origin.value && m.cgrsAvailable !== false ? cgrImage(m, origin.value.map, i) : null,
    };
});

// Species photos are on unless switched off under Settings; the choice is kept.
const PHOTOS_KEY = 'species-photos';
const showPhotos = ref(true);
try {
    showPhotos.value = localStorage.getItem(PHOTOS_KEY) !== 'off';
} catch {
    // without storage the switch lasts for the visit
}
if (params.photos === '0') showPhotos.value = false; // not stored: only this visit
watch(showPhotos, (on) => {
    try {
        localStorage.setItem(PHOTOS_KEY, on ? 'on' : 'off');
    } catch {
        // see above
    }
});

// status: loading (frame with spinner), ready, or none (grey placeholder).
// Fetched once the selection rests for a moment, so that sweeping the mouse
// across the map does not ask for every point passed.
const photo = shallowRef({ status: 'loading' });
let photoTimer = null;

// A map can switch the photos off, whatever the viewer chose.
const photosOn = computed(() => showPhotos.value && map.value?.wikipediaImagesEnabled !== false);
watch(() => [details.value?.name, photosOn.value], ([name, on], [previousName, wasOn] = []) => {
    if (name === previousName && on === wasOn) return;
    clearTimeout(photoTimer);
    photo.value = { status: 'loading' };
    if (!name || !on) return;
    photoTimer = setTimeout(async () => {
        const found = await speciesPhoto(name);
        if (details.value?.name === name) photo.value = found ? { status: 'loading', ...found } : { status: 'none' };
    }, 250);
});

// The spinner stays until the picture itself has arrived.
function photoArrived(src, ok) {
    if (photo.value.src === src) photo.value = ok ? { ...photo.value, status: 'ready' } : { status: 'none' };
}

// The title always takes three lines, so that nothing below it moves while the
// mouse passes over points. A longer one can be opened.
const titleBox = ref(null);
const titleCut = ref(false);
const titleOpen = ref(false);

watch(() => details.value?.name, async () => {
    titleOpen.value = false;
    await nextTick();
    const box = titleBox.value;
    titleCut.value = !!box && box.scrollHeight > box.clientHeight + 1;
});

async function setEnd(end, index = selected.value) {
    if (index === null) return;
    measure[end] = { index, name: map.value.label(index, 'Acc'), row: origin.value.rows[index] };
    measure.value = '';
    measure.error = '';
    const { from, to } = measure;
    if (!from || !to) return;
    try {
        const value = await loadDistance(folder.value, from.row, to.row, origin.value.size);
        if (measure.from === from && measure.to === to) measure.value = value ?? '';
    } catch (e) {
        measure.error = e.message;
    }
}

const clearMeasure = () => Object.assign(measure, { from: null, to: null, value: '', error: '' });

// How to rebuild this map elsewhere, for maps made from a published map's distances.
const rebuildPairs = shallowRef(null);
watch(origin, async (value) => {
    rebuildPairs.value = null;
    const folder = value && findMap(value.map) && distanceFolder(value.map);
    // Matrices under local/ are not published, so nobody else could build from them.
    if (!isLocal || !folder || folder.startsWith('local/')) return;
    if (!value.rows.every((row) => row >= 1 && row <= value.size)) return;
    const rows = await encodePick(value.rows.map((row) => row - 1), value.size);
    rebuildPairs.value = [['from', value.map], ['of', value.size], ['rows', rows]];
});

/** Shows the source of a shared map with its points selected, ready to build. */
async function openRebuild() {
    try {
        await originKnown;
        const source = origin.value;
        if (!source || source.size !== Number(params.of)) throw new Error('it was made for a different version of the map');
        const wanted = new Set((await decodePick(params.rows, source.size)).map((i) => i + 1));
        const indices = source.rows.flatMap((row, i) => (wanted.has(row) ? [i] : []));
        if (indices.length !== wanted.size) throw new Error('some of its points are not in this map');
        const id = selectionId(source.map, indices.map((i) => source.rows[i]));
        if (await getMap(id).catch(() => null)) {
            window.location.replace(`load.html?mapid=${id}&${onward}`);
            return;
        }
        setSelection(indices);
        building.value = indices;
    } catch (e) {
        toast.value = `The shared map could not be rebuilt: ${e.message}.`;
    }
}

// Longer than this and a link stops being practical.
const LINK_LIMIT = 8000;
const HOME = { cameraX: 0, cameraY: 0, cameraZ: 15, meshesRotX: 0, meshesRotY: 0 };

/** Everything on screen that differs from how the map opens, as a query string. */
async function viewQuery({ forSharing = false } = {}) {
    // A built map exists only here, so a link for others says how to build it.
    const rebuild = rebuildPairs.value ?? [];
    const pairs = forSharing && rebuild.length ? [...rebuild] : [[known ? 'map' : 'mapid', mapid], ...rebuild];
    const add = (name, value) => pairs.push([name, value]);
    const [dim1, dim2, dim3] = settings.dims;
    if (dim1 !== 1 || dim2 !== 2 || dim3 !== 3) pairs.push(['dim1', dim1], ['dim2', dim2], ['dim3', dim3]);
    if (settings.radius !== 0.04) add('radius', settings.radius);
    const view = viewer.getView();
    if (Object.keys(HOME).some((k) => Math.abs(view[k] - HOME[k]) > 1e-3)) {
        for (const k of Object.keys(HOME)) add(k, +view[k].toFixed(3));
        if (forSharing) add('autonavigate', true); // the receiver sees it move there
    }
    if (settings.color !== defaultColor) add('highlightcolor', settings.color.slice(1));
    const stored = readPrefs();
    const flag = (name, on) => {
        if (!on) add(name, 0);
        else if (forSharing || stored[name] === false) add(name, 1);
    };
    flag('hover', settings.hover);
    if (!showPhotos.value) add('photos', 0);
    if (choice.value !== 'system') add('theme', choice.value);
    if (!open.legend && !phone) add('legend', 0);
    else if (open.legend && stored.legend === false) add('legend', 1);
    if (query.value.length >= 2) add('search', query.value);

    const kept = pinned.value && selected.value !== null ? selected.value : null;
    const { from, to } = measure;
    // Points are named by their place in the map, so say which size that was.
    if (selection.value.length || kept !== null || from || to) add('n', map.value.size);
    if (selection.value.length) {
        if (termOnly && chosenTerm.value) add('term', chosenTerm.value);
        else add('pick', await encodePick(selection.value, map.value.size));
    }
    if (kept !== null) add('point', kept);
    if (from || to) add('measure', `${from?.index ?? ''},${to?.index ?? ''}`);
    flag('hulls', hulls.on);
    if (hulls.on) {
        if (hulls.path.join('|') !== startPath(tree.value).join('|')) add('hullpath', hulls.path.join('|'));
        flag('links', hulls.links);
        if (hulls.near) add('near', 1);
        else if (stored.near === true) add('near', 0);
        // Off unless said: a shared link says it either way.
        if (hulls.split) add('split', 1);
        else if (forSharing || stored.split === true) add('split', 0);
        if (hulls.split && hulls.mixed) add('mixed', 1);
        else if (hulls.split && (forSharing || stored.mixed === true)) add('mixed', 0);
        // Said in a shared link too, so that the other person's own choice does not apply.
        if (hulls.cell !== CELL || (forSharing && hulls.split)) add('hullcell', hulls.cell);
    }
    return queryString(pairs);
}

// Keeps the address up to date, so that reloading or copying it brings this back.
let ready = false;
let rememberTimer = null;
let latest = 0;

function remember() {
    if (!ready) return;
    clearTimeout(rememberTimer);
    rememberTimer = setTimeout(async () => {
        const turn = ++latest;
        let text = await viewQuery();
        if (text.length > LINK_LIMIT) text = text.replace(/&pick=[^&]*/, '');
        if (text.length > LINK_LIMIT) text = text.replace(/&(from|of|rows)=[^&]*/g, '');
        // Browsers limit how often the address may change, so only real changes count.
        // Analytics wraps history.replaceState and would count each rewrite as a page view.
        if (turn === latest && window.location.search !== `?${text}`) History.prototype.replaceState.call(window.history, null, '', `load.html?${text}`);
    }, 250);
}

watch(() => [...settings.dims, settings.radius, settings.color, settings.hover, showPhotos.value, choice.value,
    open.legend, query.value, selection.value, chosenTerm.value, selected.value, pinned.value, measure.from, measure.to,
    hulls.on, hulls.path, hulls.links, hulls.split, hulls.mixed, hulls.cell, hulls.near, rebuildPairs.value], remember);

/** Applies the parts of a link that need the map to be loaded. */
async function restore() {
    const m = map.value;
    const index = (text) => (/^\d+$/.test(text) && Number(text) < m.size ? Number(text) : null);
    if (params.legend) open.legend = params.legend !== '0';
    if (params.search) {
        query.value = params.search;
        onSearch();
        open.results = false;
    }
    if (params.n && Number(params.n) !== m.size) {
        toast.value = 'This link was made for a different version of the map: its selection was left out.';
    } else {
        if (params.term) {
            const at = params.term.indexOf(':');
            const [label, term] = [params.term.slice(0, at), params.term.slice(at + 1)];
            const indices = pointsWithTerm(m, label, term);
            if (indices.length) {
                setSelection(indices);
                chosenTerm.value = params.term;
                termOnly = true;
            }
        } else if (params.pick) {
            try {
                setSelection(await decodePick(params.pick, m.size));
            } catch (e) {
                toast.value = `The selection in this link could not be read: ${e.message}`;
            }
        }
    }
    if (wanted('hulls')) {
        tree.value = hierarchy(m);
        hulls.path = params.hullpath ? params.hullpath.split('|') : startPath(tree.value);
        hulls.on = true;
    }
    if (params.n && Number(params.n) !== m.size) return;
    const kept = index(params.point);
    if (kept !== null) select(kept);
    if (params.measure) await originKnown;
    if (params.measure && origin.value && m.distMatrixAvailable !== false) {
        const [from, to] = params.measure.split(',').map(index);
        const name = origin.value.folder ?? distanceFolder(origin.value.map);
        if (name && (await hasMatrix(name))) {
            matrixPresent.value = true;
            if (from !== null) await setEnd('from', from);
            if (to !== null) await setEnd('to', to);
        }
    }
}

async function share() {
    let text = await viewQuery({ forSharing: true });
    let note = 'Link to this view copied';
    if (text.length > LINK_LIMIT) {
        text = text.replace(/&pick=[^&]*/, '');
        note = 'Link copied. The selection is too large to put in a link.';
    }
    if (text.length > LINK_LIMIT) {
        toast.value = 'This map has too many scattered points to put in a link.';
        return;
    }
    const link = `${window.location.origin}${window.location.pathname}?${text}`;
    try {
        await navigator.clipboard.writeText(link);
        trackShared();
        toast.value = note;
        setTimeout(() => (toast.value = ''), 2500);
    } catch {
        trackShared();
        window.prompt('Copy this link', link);
    }
}

// The camera button offers the map alone, or with the panels over it.
const shooting = ref(false);
const root = ref(null);

async function screenshot(panels) {
    shooting.value = false;
    try {
        await takeScreenshot({ viewer, root: root.value, panels, name: mapid });
    } catch (e) {
        toast.value = `The screenshot could not be saved: ${e.message}`;
        setTimeout(() => (toast.value = ''), 4000);
    }
}

const KEYS = { a: [0.2, 0], d: [-0.2, 0], w: [0, -0.2], s: [0, 0.2] };
const ARROWS = { ArrowLeft: [-0.1, 0], ArrowRight: [0.1, 0], ArrowUp: [0, -0.1], ArrowDown: [0, 0.1] };

function onKey(e) {
    if (!viewer) return;
    if (building.value || saving.value) {
        if (e.key === 'Escape') {
            building.value = null;
            saving.value = false;
        }
        return;
    }
    const typing = e.target.closest?.('input, select, textarea');
    if (e.key === 'Escape' && shooting.value) {
        shooting.value = false;
        return;
    }
    // While the list of shortcuts is open, the other keys do nothing.
    if (shortcuts.value) {
        if (e.key === 'Escape' || e.key === '?') {
            e.preventDefault();
            shortcuts.value = false;
        }
        return;
    }
    if (e.key === '?' && !typing && !e.ctrlKey && !e.metaKey) {
        e.preventDefault();
        shortcuts.value = true;
        return;
    }
    if (e.key === 'Escape' && selecting.value) {
        toggleSelecting();
        return;
    }
    const key = e.key.toLowerCase();
    // A tick box or colour well keeps the focus after a click but takes no letters or arrows; a slider takes arrows.
    const writing = e.target.closest?.('input:not([type="checkbox"]):not([type="color"]):not([type="range"]), select, textarea');
    if (e.ctrlKey && e.altKey && (e.code === 'KeyM' || e.code === 'KeyN')) {
        e.preventDefault();
        const panel = e.code === 'KeyM' ? 'settings' : 'legend';
        if (panel === 'settings') toggleSettings();
        else togglePanel(panel);
    } else if (e.ctrlKey && e.altKey && e.code === 'KeyS') {
        e.preventDefault();
        toggleSelecting();
    } else if (e.ctrlKey && e.altKey && e.code === 'KeyR') {
        e.preventDefault();
        viewer.resetCamera();
    } else if (((e.ctrlKey || e.metaKey) && (key === 'f' || key === 'k')) || (key === '/' && !typing)) {
        e.preventDefault();
        searchBox.value?.focus();
    } else if (ARROWS[e.key] && !e.metaKey && !e.altKey && (e.ctrlKey || (!writing && e.target.type !== 'range'))) {
        // Plain arrows too: a Mac keeps Ctrl + arrows for itself.
        e.preventDefault();
        viewer.rotate(...ARROWS[e.key]);
    } else if (key === 'escape' && !typing) {
        clearAll();
    } else if (!e.ctrlKey && !e.metaKey && !e.altKey && !writing) {
        if (KEYS[key]) viewer.pan(...KEYS[key]);
        else if (key === 'q') viewer.zoom(0.2);
        else if (key === 'e') viewer.zoom(-0.2);
    }
}

onMounted(async () => {
    if (!mapid) {
        error.value = 'Please choose a map to load from the main page.';
        return;
    }
    // A link to a built map that is not stored here: build it from its source.
    if (params.from && params.rows && /^sel-/.test(mapid) && !(await getMap(mapid).catch(() => null))) {
        window.location.replace(`load.html?${onward}`);
        return;
    }
    try {
        map.value = markRaw(await loadMap(mapid));
        defaultColor = contrastColor(map.value.colors);
        if (!/^[0-9a-f]{6}$/i.test(params.highlightcolor)) settings.color = defaultColor;
        // Not waited for here: the map is shown first.
        originKnown = findOrigin(map.value, mapid).then((found) => {
            origin.value = found;
            if (!found && mapid.startsWith('sel-')) {
                recoverOrigin(map.value).then((again) => (origin.value = again)).catch(() => {});
            }
        });
        // A click on empty space releases a kept point, so mouseover takes over again.
        viewer = new MapViewer(stage.value, { onSelect: select, onMiss: () => (pinned.value = false), onView: () => remember() });
        viewer.hoverSelect = settings.hover;
        paint();
    } catch (e) {
        error.value = `Cannot load the map "${requested}": ${e.message}`;
        return;
    }
    if (rebuilding) {
        // The rest of the link is about the map still to be built.
        await openRebuild();
    } else {
        await restore();
        const view = {
            cameraX: number(params.cameraX, 0),
            cameraY: number(params.cameraY, 0),
            cameraZ: number(params.cameraZ, 15),
            meshesRotX: number(params.meshesRotX, 0),
            meshesRotY: number(params.meshesRotY, 0),
        };
        if (params.autonavigate === 'true') {
            viewer.setView({ cameraX: 0, cameraY: 0, cameraZ: 10 });
            viewer.animateTo(view);
            setTimeout(() => {
                ready = true;
                remember();
            }, 2300);
        } else {
            viewer.setView(view);
            ready = true;
        }
        // A local map's address then says how to rebuild it; an old ?mapid= link or short name
        // becomes ?map=<id>.
        if (isLocal || params.mapid || (known && params.map !== mapid)) remember();
    }
    window.addEventListener('keydown', onKey);
    window.addEventListener('keydown', onSpace);
    window.addEventListener('keyup', onSpace);
    window.addEventListener('blur', stopPeeking);
    // Before the canvas sees it, which captures the pointer.
    document.addEventListener('pointerdown', closeResults, true);
    // For tests and for poking around in the console.
    window.modmaps = { map: map.value, viewer };
});

onBeforeUnmount(() => {
    window.removeEventListener('keydown', onKey);
    window.removeEventListener('keydown', onSpace);
    window.removeEventListener('keyup', onSpace);
    window.removeEventListener('blur', stopPeeking);
    document.removeEventListener('pointerdown', closeResults, true);
    viewer?.dispose();
});
</script>

<template>
  <div ref="root" class="viewer" @click="dropFocus">
    <div ref="stage" class="stage"></div>

    <p v-if="error" class="viewer-message viewer-error">{{ error }} <a href="index.html">All maps</a></p>
    <p v-else-if="!map" class="viewer-message">Loading map…</p>

    <template v-if="map && !error">
      <svg v-if="selecting && !peeking" class="lasso" @pointerdown="drawStart" @pointermove="drawMove" @pointerup="drawEnd"
        @pointercancel="outline = []" @wheel.prevent="viewer.zoom($event.deltaY * 0.01)">
        <polygon v-if="outline.length" :points="outline.map((p) => p.join(',')).join(' ')" />
      </svg>

      <header class="topbar">
        <div class="float title">
          <a href="index.html" class="back" aria-label="All maps" title="All maps">‹</a>
          <div>
            <h1 :title="title" @click="toggleTitle">{{ title }}</h1>
            <p :title="subtitle">{{ subtitle }}</p>
          </div>
        </div>

        <p v-if="fullTitle" class="float full-title" @click="fullTitle = false">{{ title }}</p>

        <div class="search">
          <input id="tosearch" ref="searchBox" v-model="query" class="float" type="search" autocomplete="off"
            placeholder="Search accession, name, taxonomy   ( / )" aria-label="Search"
            @input="onSearch" @keydown="onSearchKey" @focus="showResults" @click="showResults">
          <div v-show="open.results && query" id="searchstatus" class="float results">
            <p v-if="query.length < 2" class="muted">Type one more character…</p>
            <p v-else-if="!hits.length" class="muted">Nothing matches your search.</p>
            <template v-else>
              <p class="muted summary">
                {{ hits.length.toLocaleString() }} match{{ hits.length === 1 ? '' : 'es' }}, highlighted on the map
                <button class="link" @click="useMatches(); open.results = false">Select these</button>
                <button v-if="hits.length >= 5" class="link" @click="useMatches(); build(selection)">Build a map from these</button>
              </p>
              <ul>
                <li v-for="(row, i) in results" :key="row.index">
                  <button class="hit" :class="{ cursor: i === cursor }" @click="pick(row.index)">
                    <strong><Highlight :text="row.name" :query="query" /></strong>
                    <span class="muted"><Highlight :text="row.acc" :query="query" /></span>
                    <span v-if="row.extra" class="muted extra"><Highlight :text="row.extra" :query="query" /></span>
                  </button>
                </li>
              </ul>
              <p v-if="hits.length > results.length" class="muted summary">Showing the first {{ results.length }}.</p>
            </template>
          </div>
        </div>

        <div class="actions">
          <ThemeToggle class="float" />
          <button v-if="!isLocal || rebuildPairs" class="float with-icon share-button" aria-label="Share" title="Copy a link to this view" @click="share">
            <svg viewBox="0 0 24 24" width="17" height="17" aria-hidden="true" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round">
              <circle cx="18" cy="5" r="3" /><circle cx="6" cy="12" r="3" /><circle cx="18" cy="19" r="3" />
              <path d="M8.6 13.5l6.8 4M15.4 6.5l-6.8 4" />
            </svg>
            <span class="label">Share</span>
          </button>
          <div class="shot">
            <button id="screenshot" class="float" aria-label="Screenshot" title="Save a picture" :aria-expanded="shooting" @click="shooting = !shooting">📷</button>
            <div v-if="shooting" class="float shot-menu" role="group" aria-label="Save a picture">
              <button @click="screenshot(false)">Map only</button>
              <button @click="screenshot(true)">Map and panels</button>
            </div>
          </div>
          <button class="float" :class="{ active: selecting }" :aria-pressed="selecting" title="Draw on the map to select points (Ctrl + Alt + S)" @click="toggleSelecting">Select</button>
          <button class="float with-icon settings-button" :class="{ active: settingsShown }" :aria-expanded="settingsShown" aria-label="Settings" title="Settings" @click="toggleSettings">
            <!-- Drawn rather than typed: the text gear is much smaller than the letters. -->
            <svg viewBox="0 0 24 24" width="17" height="17" aria-hidden="true" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round">
              <circle cx="12" cy="12" r="3" />
              <path d="M19.4 15a1.65 1.65 0 0 0 .33 1.82l.06.06a2 2 0 1 1-2.83 2.83l-.06-.06a1.65 1.65 0 0 0-1.82-.33 1.65 1.65 0 0 0-1 1.51V21a2 2 0 1 1-4 0v-.09A1.65 1.65 0 0 0 9 19.4a1.65 1.65 0 0 0-1.82.33l-.06.06a2 2 0 1 1-2.83-2.83l.06-.06a1.65 1.65 0 0 0 .33-1.82 1.65 1.65 0 0 0-1.51-1H3a2 2 0 1 1 0-4h.09A1.65 1.65 0 0 0 4.6 9a1.65 1.65 0 0 0-.33-1.82l-.06-.06a2 2 0 1 1 2.83-2.83l.06.06a1.65 1.65 0 0 0 1.82.33H9a1.65 1.65 0 0 0 1-1.51V3a2 2 0 1 1 4 0v.09a1.65 1.65 0 0 0 1 1.51 1.65 1.65 0 0 0 1.82-.33l.06-.06a2 2 0 1 1 2.83 2.83l-.06.06a1.65 1.65 0 0 0-.33 1.82V9a1.65 1.65 0 0 0 1.51 1H21a2 2 0 1 1 0 4h-.09a1.65 1.65 0 0 0-1.51 1z" />
            </svg>
            <span class="label">Settings</span>
          </button>
        </div>
      </header>

      <section v-show="settingsShown" class="float settings" :class="{ beside: !docked && details }" aria-label="View settings">
        <header>
          <button class="fold-toggle" :aria-expanded="!settingsFolded" :aria-label="settingsFolded ? 'Expand this panel' : 'Minimize this panel'"
            @click="settingsFolded = !settingsFolded">
            Settings <span aria-hidden="true">{{ settingsFolded ? '▸' : '▾' }}</span>
          </button>
          <button class="close" aria-label="Close settings" @click="togglePanel('settings', false)">×</button>
        </header>
        <div v-show="!settingsFolded">
          <label v-for="(_, axis) in settings.dims" :key="axis" class="row between">
            {{ ['X', 'Y', 'Z'][axis] }} axis
            <select :id="`dim${axis + 1}`" v-model.number="settings.dims[axis]">
              <option v-for="d in 5" :key="d" :value="d">Dimension {{ d }}</option>
            </select>
          </label>
          <label class="row between">Point size
            <input id="radius" v-model.number="settings.radius" type="range" min="0.005" max="0.1" step="0.005">
          </label>
          <label class="row between">Highlight colour <input v-model="settings.color" type="color"></label>
          <label class="check"><input v-model="settings.hover" type="checkbox" @change="keepPref('hover', settings.hover)"> Select on mouseover</label>
          <label class="check"><input v-model="hulls.on" type="checkbox" @change="keepPref('hulls', hulls.on)"> Convex hulls around sub-groups</label>
          <label v-if="map?.wikipediaImagesEnabled !== false" class="check"><input v-model="showPhotos" type="checkbox"> Species photos (from Wikipedia)</label>
          <div class="row between narrow-only">Theme <ThemeToggle /></div>
          <button @click="viewer.resetCamera()">Reset camera</button>
          <p class="muted help">Drag to rotate, scroll or pinch to zoom.<br><span class="keys-only">A D W S move, Q E zoom, arrows rotate.</span><span class="touch-only">Drag with two fingers to move.</span></p>
          <button id="showShortcuts" class="link help keys-only" @click="shortcuts = true">All shortcuts: press <kbd>Shift</kbd> + <kbd>?</kbd></button>
        </div>
      </section>

      <div class="left-column">
      <HullCard v-if="hulls.on && tree" v-show="!selecting" :kind="tree.kind" :path="hulls.path" :groups="hullGroups.groups"
        :others="hullGroups.others" :links="hulls.links" :split="hulls.split" :mixed="hulls.mixed"
        :clusters="hullShapes.clusters" :cell="hulls.cell"
        :matrix="!!folder" :near="hulls.near" :near-note="nearNote" @near="setHulls('near', $event)"
        :default-cell="CELL" :folded="cardFolded" @cell="setHulls('cell', $event)" @go="goHulls"
        @fold="foldCard" @links="setHulls('links', $event)" @split="setHulls('split', $event)" @mixed="setHulls('mixed', $event)"
        @hover="hulls.hover = $event" @select="setSelection($event.indices)" @close="setHulls('on', false)" />

      <section class="float legend-card">
        <button class="legend-toggle" :aria-expanded="open.legend" @click="togglePanel('legend')">
          Legend <span>{{ open.legend ? '▾' : '▸' }}</span>
        </button>
        <ul v-show="open.legend" class="legend">
          <li v-for="(item, i) in legend" :key="i" :class="{ heading: item.heading, child: item.child }">
            <span v-if="!item.child" class="swatch" :style="{ background: pointColor(item.color, dark) }"></span>{{ item.text }}
          </li>
        </ul>
      </section>
      </div>

      <aside v-if="details" id="pointInfoDiv" class="float details">
        <header>
          <span class="swatch" :style="{ background: details.color }"></span>
          <div class="title-slot">
            <h2 ref="titleBox" :class="{ open: titleOpen }" :title="details.name">{{ details.name }}</h2>
            <button v-if="titleCut" class="link more" :aria-expanded="titleOpen" @click="titleOpen = !titleOpen">{{ titleOpen ? 'less' : '… more' }}</button>
          </div>
          <button class="close" aria-label="Close" @click="clearSelection">×</button>
        </header>
        <p class="links">
          <span class="muted">{{ details.acc }}</span>
          <a v-if="details.ncbi" :href="details.ncbi" target="_blank" rel="noopener">NCBI ↗</a>
          <a v-if="details.images" :href="details.images" target="_blank" rel="noopener">Images ↗</a>
        </p>
        <figure v-if="photosOn" id="speciesPhoto" class="photo" :data-status="photo.status">
          <div class="photo-frame" :aria-busy="photo.status === 'loading'">
            <img v-if="photo.src" v-show="photo.status === 'ready'" :key="photo.src" :src="photo.src" :alt="photo.title"
              @load="photoArrived(photo.src, true)" @error="photoArrived(photo.src, false)">
            <span v-if="photo.status === 'loading'" class="spinner" role="status" aria-label="Loading photo"></span>
            <span v-else-if="photo.status === 'none'" class="no-photo">
              <svg viewBox="0 0 24 24" width="36" height="36" aria-hidden="true">
                <path fill="none" stroke="currentColor" stroke-width="1.5" d="M3 5h18v14H3zM3 16l5-5 4 4 3-3 6 6M15.5 9.5h.01" />
              </svg>
              No photo available
            </span>
          </div>
          <figcaption>
            <template v-if="photo.status === 'ready'">{{ photo.title }} · <a :href="photo.page" target="_blank" rel="noopener">Wikipedia ↗</a></template>
            <template v-else>&nbsp;</template>
          </figcaption>
        </figure>
        <!-- A fixed height, so that the buttons and image below stay where they are. -->
        <dl class="fields">
          <template v-for="row in details.rows" :key="row.label">
            <dt>{{ row.label }}</dt>
            <dd v-if="row.terms" class="terms">
              <template v-for="(term, i) in row.terms" :key="i">
                <span v-if="i" class="muted" aria-hidden="true">›</span>
                <button class="term" :class="{ chosen: chosenTerm === `${row.label}:${term}` && selection.length }"
                  :title="`Select all points with ${row.label.toLowerCase()} ${term} (Shift adds, Alt removes)`"
                  @click="selectTerm(row.label, term, $event)">{{ term }}</button>
              </template>
            </dd>
            <dd v-else>{{ row.value }}</dd>
          </template>
        </dl>
        <template v-if="folder">
          <div class="row">
            <button id="addFrom" @click="setEnd('from')">Measure from here</button>
            <button id="addTo" @click="setEnd('to')">Measure to here</button>
          </div>
        </template>
        <figure v-if="details.image">
          <figcaption>Chaos game representation</figcaption>
          <a :href="details.image" target="_blank" rel="noopener"><img :key="details.image" :src="details.image" alt="CGR image not available"></a>
        </figure>
      </aside>
      <aside v-else-if="pointHelp && !selecting" id="pointHelp" class="float point-help">
        <header>
          <strong>Point details</strong>
          <button class="close" aria-label="Close point details" @click="closePointHelp">×</button>
        </header>
        <p class="muted">{{ settings.hover ? 'Move the mouse over a point to see it here; click to keep it.' : 'Click a point to see it here.' }}</p>
      </aside>

      <section v-if="measure.from || measure.to" id="distPointsDiv" class="float measure">
        <span>{{ measure.from?.name ?? 'pick a start' }}</span>
        <span class="muted">→</span>
        <span>{{ measure.to?.name ?? 'pick an end' }}</span>
        <input id="outputDist" :value="measure.value" readonly size="10" aria-label="Distance" placeholder="distance">
        <span v-if="measure.error" class="problem">{{ measure.error }}</span>
        <button class="close" aria-label="Clear measurement" @click="clearMeasure">×</button>
      </section>

      <section v-if="selecting || selection.length" id="selectionBar" class="float selection-bar" :class="{ raised: measure.from || measure.to }" aria-label="Selection">
        <div class="segmented" role="group" aria-label="What dragging does">
          <button :class="{ active: !selecting || peeking }" :aria-pressed="!selecting || peeking" @click="setSelecting(false)">⟳ Rotate</button>
          <button :class="{ active: selecting && !peeking }" :aria-pressed="selecting && !peeking" @click="setSelecting(true)">✎ Draw</button>
        </div>
        <strong>{{ selection.length.toLocaleString() }} selected</strong>
        <div v-if="selecting" class="segmented" role="group" aria-label="What the next outline does">
          <button v-for="[value, label] in MODES" :key="value" :class="{ active: selectMode === value }" :aria-pressed="selectMode === value" @click="selectMode = value">{{ label }}</button>
        </div>
        <button id="buildSelection" class="primary" :disabled="selection.length < 5" @click="build(selection)">Build map</button>
        <button :disabled="!selection.length" @click="setSelection([])">Clear</button>
        <p v-if="selecting" class="muted">{{ modeHelp }} Hold Space to rotate. Points behind your outline are included.</p>
      </section>

      <BuildPanel v-if="building" :map="map" :map-name="mapid" :origin="folder || rebuilding ? origin : null" :indices="building" :then="rebuilding ? onward : null" @close="building = null" />

      <div v-if="hint && selected !== null" id="escHint" class="float hint" role="status">
        <span>To clear the selection, press <kbd>Esc</kbd>.</span>
        <button class="close" aria-label="Dismiss and do not show again" @click="dismissHint">×</button>
      </div>

      <button v-if="canSave && !details" id="saveToHome" class="float save-home" :class="{ raised: pointHelp }" @click="saving = true">★ Save to homepage</button>
      <SaveDialog v-if="saving" :map="map" :origin="origin" @close="saving = false" />
      <ShortcutsDialog v-if="shortcuts" @close="shortcuts = false" />

      <p v-if="toast" class="float toast" role="status">{{ toast }}</p>
    </template>
  </div>
</template>

// The 3D scene: draws points, rotates, zooms and picks. Knows nothing about Vue.
import * as THREE from 'three';
import { ConvexGeometry } from 'three/addons/geometries/ConvexGeometry.js';
import { LineMaterial } from 'three/addons/lines/LineMaterial.js';
import { LineSegments2 } from 'three/addons/lines/LineSegments2.js';
import { LineSegmentsGeometry } from 'three/addons/lines/LineSegmentsGeometry.js';

// Coordinates are -1..1; the box around them is -3.5..3.5.
export const SCALE = 3;
const BOX = 3.5;
const EDGE_WIDTH = 2; // of the cube's edges, in screen pixels
const HOME_Z = 15;
const wrap = (angle) => angle % (2 * Math.PI);
const clamp = (v, limit) => Math.max(-limit, Math.min(limit, v));

export class MapViewer {
    constructor(container, { onSelect = () => {}, onMiss = () => {}, onView = () => {} } = {}) {
        this.container = container;
        this.onSelect = onSelect;
        this.onMiss = onMiss; // a click on empty space
        this.onView = onView; // the user turned, moved or zoomed
        this.hoverSelect = false;
        this.highlightColor = '#28ee2f';
        this.positions = [];
        this.radius = 0.04;

        this.renderer = new THREE.WebGLRenderer({ antialias: true });
        this.renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
        this.renderer.setClearColor(0xffffff, 1);
        container.appendChild(this.renderer.domElement);

        this.scene = new THREE.Scene();
        this.camera = new THREE.PerspectiveCamera(45, 1, 0.1, 1000);
        this.camera.position.set(0, 0, HOME_Z);
        this.scene.add(new THREE.AmbientLight(0x666666, Math.PI));
        const light = new THREE.DirectionalLight(0xffffff, 2.2);
        light.position.set(1, 1, 1);
        this.scene.add(light);

        this.group = new THREE.Group();
        this.scene.add(this.group);
        const box = new THREE.BoxGeometry(2 * BOX, 2 * BOX, 2 * BOX);
        // WebGL draws plain lines one pixel wide whatever is asked, hence these.
        this.edges = new LineMaterial({ color: 0x000000, linewidth: EDGE_WIDTH });
        const outline = new THREE.EdgesGeometry(box);
        this.group.add(new LineSegments2(new LineSegmentsGeometry().fromEdgesGeometry(outline), this.edges));
        outline.dispose();
        box.dispose();

        this.raycaster = new THREE.Raycaster();
        this.dirty = true;
        this.bindPointer();
        this.observer = new ResizeObserver(() => this.resize());
        this.observer.observe(container);
        this.resize();
        this.renderer.setAnimationLoop(() => this.frame());
    }

    resize() {
        const { clientWidth: width, clientHeight: height } = this.container;
        if (!width || !height) return;
        this.renderer.setSize(width, height);
        this.camera.aspect = width / height;
        // Keep the whole box visible on a narrow (portrait) screen.
        this.camera.zoom = Math.min(1, (width / height) * 1.1);
        this.camera.updateProjectionMatrix();
        this.dirty = true;
    }

    setScene(background, edges) {
        this.renderer.setClearColor(new THREE.Color().setStyle(background), 1);
        this.edges.color.setStyle(edges);
        this.dirty = true;
    }

    /** points: [[x, y, z]] in -1..1; colors: one CSS colour per point. */
    setPoints(points, colors, radius) {
        this.remove('mesh');
        this.positions = points.map(([x, y, z]) => new THREE.Vector3(x * SCALE, y * SCALE, z * SCALE));
        this.radius = radius;
        this.mesh = this.spheres(this.positions, radius, new THREE.MeshLambertMaterial());
        const color = new THREE.Color();
        colors.forEach((name, i) => this.mesh.setColorAt(i, color.setStyle(name)));
        this.group.add(this.mesh);
        this.dirty = true;
    }

    spheres(positions, radius, material) {
        // Fewer triangles for very large maps.
        const geometry = positions.length > 30000
            ? new THREE.IcosahedronGeometry(radius, 0)
            : new THREE.SphereGeometry(radius, 8, 6);
        const mesh = new THREE.InstancedMesh(geometry, material, positions.length);
        const matrix = new THREE.Matrix4();
        positions.forEach((p, i) => mesh.setMatrixAt(i, matrix.makeTranslation(p.x, p.y, p.z)));
        return mesh;
    }

    remove(name) {
        const mesh = this[name];
        if (!mesh) return;
        this.group.remove(mesh);
        mesh.geometry.dispose();
        mesh.material.dispose();
        mesh.dispose();
        this[name] = null;
    }

    /** Draws the given points larger, in the highlight colour. */
    highlight(indices) {
        this.stopLocating(); // whatever changes what is marked, the rings are for the old point
        this.focus(-1);
        this.highlighted = indices;
        this.remove('marks');
        if (indices.length) {
            this.marks = this.spheres(indices.map((i) => this.positions[i]), 1.7 * this.radius,
                new THREE.MeshLambertMaterial({ color: new THREE.Color().setStyle(this.highlightColor) }));
            this.group.add(this.marks);
        }
        this.dirty = true;
    }

    /**
     * Marks the point being looked at differently from the highlighted ones:
     * larger, in its own colour. -1 for none.
     */
    focus(index, color) {
        this.remove('focused');
        this.focusedIndex = index;
        if (index >= 0) {
            this.focused = this.spheres([this.positions[index]], 2.4 * this.radius,
                new THREE.MeshBasicMaterial({ color: new THREE.Color().setStyle(color) }));
            this.group.add(this.focused);
        }
        this.dirty = true;
    }

    /**
     * Shows where a point is: rings that shrink onto it for a few seconds, drawn over the map so that a
     * point hidden behind others is found too. They follow the point while the map is turned or moved.
     */
    locate(index, duration = 3000) {
        this.stopLocating();
        if (!(index >= 0) || !this.positions[index]) return;
        const el = document.createElement('div');
        el.className = 'locator';
        el.setAttribute('aria-hidden', 'true');
        el.innerHTML = '<i></i><i></i><i></i>';
        this.container.appendChild(el);
        this.locating = { index, el, start: performance.now(), duration };
        this.placeLocator();
    }

    stopLocating() {
        this.locating?.el.remove();
        this.locating = null;
    }

    placeLocator() {
        const l = this.locating;
        if (!l) return;
        if (performance.now() - l.start > l.duration) {
            this.stopLocating();
            return;
        }
        this.scene.updateMatrixWorld();
        this.camera.updateMatrixWorld();
        const p = this.positions[l.index].clone().applyMatrix4(this.group.matrixWorld).project(this.camera);
        const { clientWidth: width, clientHeight: height } = this.container;
        l.el.style.transform = `translate(${((p.x + 1) / 2) * width}px, ${((1 - p.y) / 2) * height}px)`;
        l.el.style.visibility = p.z > 1 ? 'hidden' : 'visible';
    }

    setHighlightColor(color) {
        this.highlightColor = color;
        this.highlight(this.highlighted ?? []);
    }

    getView() {
        const { x, y, z } = this.camera.position;
        return { cameraX: x, cameraY: y, cameraZ: z, meshesRotX: this.group.rotation.x, meshesRotY: this.group.rotation.y };
    }

    setView(view) {
        const current = this.getView();
        const next = { ...current, ...view };
        this.camera.position.set(next.cameraX, next.cameraY, next.cameraZ);
        this.group.rotation.set(next.meshesRotX, next.meshesRotY, 0);
        this.dirty = true;
    }

    /** Moves smoothly to a shared view. */
    animateTo(view, duration = 2000) {
        const from = this.getView();
        const start = performance.now();
        this.animation = () => {
            const t = Math.min(1, (performance.now() - start) / duration);
            const eased = t * t * (3 - 2 * t);
            this.setView(Object.fromEntries(Object.keys(from).map((k) => [k, from[k] + (view[k] - from[k]) * eased])));
            if (t === 1) this.animation = null;
        };
    }

    rotate(dx, dy) {
        this.group.rotation.y = wrap(this.group.rotation.y + dx);
        this.group.rotation.x = clamp(this.group.rotation.x + dy, Math.PI / 2);
        this.dirty = true;
        this.onView();
    }

    pan(dx, dy) {
        this.camera.position.x += dx;
        this.camera.position.y += dy;
        this.dirty = true;
        this.onView();
    }

    zoom(dz) {
        this.camera.position.z = Math.max(0.5, Math.min(100, this.camera.position.z + dz));
        this.dirty = true;
        this.onView();
    }

    /** How much of the map one screen pixel covers, at the distance of its centre. */
    unitsPerPixel() {
        const height = 2 * this.camera.position.z * Math.tan((this.camera.fov * Math.PI) / 360) / this.camera.zoom;
        return height / this.renderer.domElement.clientHeight;
    }

    resetCamera() {
        this.camera.position.set(0, 0, HOME_Z);
        this.dirty = true;
        this.onView();
    }

    /** Index of the point under the pointer, or -1. */
    pick(clientX, clientY) {
        if (!this.mesh) return -1;
        const rect = this.renderer.domElement.getBoundingClientRect();
        const pointer = new THREE.Vector2(
            ((clientX - rect.left) / rect.width) * 2 - 1,
            -((clientY - rect.top) / rect.height) * 2 + 1);
        this.scene.updateMatrixWorld();
        this.camera.updateMatrixWorld();
        this.raycaster.setFromCamera(pointer, this.camera);
        const hit = this.raycaster.intersectObject(this.mesh)[0];
        return hit ? hit.instanceId : -1;
    }

    /**
     * Translucent shells around groups of points, with lines between them.
     * hulls: [{ color, parts }], each part a list of positions in -1..1 to wrap.
     * links: [[a, b]] between parts, counted through all hulls in order. strong: the hull to emphasise.
     */
    setHulls(hulls, links = [], strong = -1, bridges = [], accent = '#3b5bdb') {
        this.clearHulls();
        this.hulls = new THREE.Group();
        const vector = ([x, y, z]) => new THREE.Vector3(x * SCALE, y * SCALE, z * SCALE);
        const middle = (points) => points.reduce((sum, p) => sum.add(p), new THREE.Vector3()).divideScalar(points.length);
        const centres = hulls.flatMap(({ parts }) => parts.map((part) => middle(part.map(vector))));
        hulls.flatMap(({ color, parts }, n) => parts.map((part) => ({ color, part, n }))).forEach(({ color, part, n }) => {
            const points = part.map(vector);
            const centre = middle(points);
            let geometry = null;
            if (points.length >= 4) {
                try {
                    geometry = new ConvexGeometry(points);
                    if (!geometry.attributes.position?.count) geometry = null;
                } catch {
                    geometry = null; // all in one plane
                }
            }
            if (!geometry) {
                const reach = points.reduce((max, p) => Math.max(max, p.distanceTo(centre)), 0);
                geometry = new THREE.SphereGeometry(Math.max(reach, 3 * this.radius), 24, 16);
                geometry.translate(centre.x, centre.y, centre.z);
            }
            const emphasis = n === strong;
            const shell = new THREE.Mesh(geometry, new THREE.MeshBasicMaterial({
                color, transparent: true, opacity: emphasis ? 0.34 : 0.14, depthWrite: false, side: THREE.DoubleSide,
            }));
            const edges = new THREE.LineSegments(new THREE.EdgesGeometry(geometry, 15),
                new THREE.LineBasicMaterial({ color, transparent: true, opacity: emphasis ? 0.9 : 0.35 }));
            this.hulls.add(shell, edges);
        });
        if (links.length) {
            const ends = links.flatMap(([a, b]) => [centres[a], centres[b]]);
            this.hulls.add(new THREE.LineSegments(new THREE.BufferGeometry().setFromPoints(ends),
                new THREE.LineBasicMaterial({ color: this.edges.color, depthTest: false })));
        }
        // Thick, with a ball on each end, so that even a very short one shows.
        const paint = new THREE.MeshBasicMaterial({ color: accent, depthTest: false, transparent: true });
        for (const [a, b] of bridges.map((pair) => pair.map(vector))) {
            const along = b.clone().sub(a);
            const bar = new THREE.Mesh(new THREE.CylinderGeometry(this.radius / 3, this.radius / 3, along.length(), 8), paint);
            bar.position.copy(a).addScaledVector(along, 0.5);
            bar.quaternion.setFromUnitVectors(new THREE.Vector3(0, 1, 0), along.normalize());
            const ends = [a, b].map((at) => {
                const ball = new THREE.Mesh(new THREE.SphereGeometry(this.radius * 1.4, 12, 8), paint);
                ball.position.copy(at);
                return ball;
            });
            this.hulls.add(bar, ...ends);
        }
        this.bridgeCount = bridges.length;
        this.hullCount = hulls.length;
        this.group.add(this.hulls);
        this.dirty = true;
    }

    clearHulls() {
        if (!this.hulls) return;
        this.group.remove(this.hulls);
        this.hulls.traverse((object) => {
            object.geometry?.dispose();
            object.material?.dispose();
        });
        this.hulls = null;
        this.hullCount = 0;
        this.dirty = true;
    }

    /** Indices of the points drawn inside a polygon given in page coordinates. */
    pointsInside(polygon, contains) {
        const rect = this.renderer.domElement.getBoundingClientRect();
        this.scene.updateMatrixWorld();
        this.camera.updateMatrixWorld();
        const p = new THREE.Vector3();
        const inside = [];
        this.positions.forEach((position, i) => {
            p.copy(position).applyMatrix4(this.group.matrixWorld).project(this.camera);
            if (p.z > 1) return;
            const at = [rect.left + ((p.x + 1) / 2) * rect.width, rect.top + ((1 - p.y) / 2) * rect.height];
            if (contains(at, polygon)) inside.push(i);
        });
        return inside;
    }

    bindPointer() {
        const canvas = this.renderer.domElement;
        canvas.style.touchAction = 'none';
        const pointers = new Map();
        let moved = false;
        // Two fingers: how far apart they are, and the point between them.
        const spread = () => {
            const [a, b] = [...pointers.values()];
            return { size: Math.hypot(a.x - b.x, a.y - b.y), x: (a.x + b.x) / 2, y: (a.y + b.y) / 2 };
        };
        canvas.addEventListener('pointerdown', (e) => {
            if (e.button !== 0) return;
            canvas.setPointerCapture(e.pointerId);
            if (!pointers.size) moved = false;
            pointers.set(e.pointerId, { x: e.clientX, y: e.clientY });
        });
        canvas.addEventListener('pointermove', (e) => {
            const last = pointers.get(e.pointerId);
            if (!last) {
                if (this.hoverSelect) {
                    // Looked up once per frame, not on every mouse event.
                    this.hoverAt = [e.clientX, e.clientY];
                }
                return;
            }
            const dx = e.clientX - last.x;
            const dy = e.clientY - last.y;
            if (Math.abs(dx) + Math.abs(dy) > 2) moved = true;
            if (pointers.size === 2) {
                const before = spread();
                pointers.set(e.pointerId, { x: e.clientX, y: e.clientY });
                const after = spread();
                this.zoom((before.size - after.size) * 0.03);
                // Moving both together moves the map with them.
                const unit = this.unitsPerPixel();
                this.pan((before.x - after.x) * unit, (after.y - before.y) * unit);
                moved = true;
                return;
            }
            if (!moved) return;
            pointers.set(e.pointerId, { x: e.clientX, y: e.clientY });
            this.rotate(0.005 * dx, 0.005 * dy);
        });
        const end = (e) => {
            const tracked = pointers.delete(e.pointerId);
            if (tracked && e.type === 'pointerup' && !moved) {
                const index = this.pick(e.clientX, e.clientY);
                if (index >= 0) this.onSelect(index);
                else this.onMiss();
            }
        };
        canvas.addEventListener('pointerup', end);
        canvas.addEventListener('pointercancel', end);
        canvas.addEventListener('wheel', (e) => {
            e.preventDefault();
            this.zoom(e.deltaY * 0.01);
        }, { passive: false });
    }

    frame() {
        this.animation?.();
        this.placeLocator();
        if (this.hoverAt) {
            const index = this.pick(...this.hoverAt);
            this.hoverAt = null;
            if (index >= 0) this.onSelect(index, { hover: true });
        }
        if (!this.dirty) return;
        this.dirty = false;
        this.renderer.render(this.scene, this.camera);
    }

    /** The map as it is drawn now, on a new canvas. */
    snapshot() {
        // The drawing can be read only right after it is made.
        this.renderer.render(this.scene, this.camera);
        const { width, height } = this.renderer.domElement;
        const copy = document.createElement('canvas');
        copy.width = width;
        copy.height = height;
        copy.getContext('2d').drawImage(this.renderer.domElement, 0, 0);
        return copy;
    }

    stats() {
        return { points: this.mesh?.count ?? 0, triangles: this.renderer.info.render.triangles };
    }

    dispose() {
        this.renderer.setAnimationLoop(null);
        this.observer.disconnect();
        this.remove('mesh');
        this.remove('marks');
        this.remove('focused');
        this.stopLocating();
        this.renderer.dispose();
        this.renderer.domElement.remove();
    }
}

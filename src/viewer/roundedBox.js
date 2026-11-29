import * as THREE from 'three';

/**
 * The outline of a cube with rounded edges, as pairs of line ends: twelve edges
 * running along the middle of each rounded edge, curving together at the corners.
 * `half` is half the side, `radius` that of the rounding.
 */
export function roundedBoxLines(half, radius, steps = 10) {
    const core = half - radius;
    const out = core + radius * Math.SQRT1_2;
    const ends = [];

    for (let axis = 0; axis < 3; axis++) {
        const [u, v] = [(axis + 1) % 3, (axis + 2) % 3];
        for (const su of [-1, 1]) {
            for (const sv of [-1, 1]) {
                for (const along of [-core, core]) {
                    const point = [0, 0, 0];
                    point[axis] = along;
                    point[u] = su * out;
                    point[v] = sv * out;
                    ends.push(new THREE.Vector3(...point));
                }
            }
        }
    }

    for (let corner = 0; corner < 8; corner++) {
        const sign = [0, 1, 2].map((axis) => (corner & (1 << axis) ? 1 : -1));
        const centre = new THREE.Vector3(...sign).multiplyScalar(core);
        const middle = new THREE.Vector3(...sign).normalize();
        // From where the edge along each axis arrives, to one meeting point.
        for (let axis = 0; axis < 3; axis++) {
            const from = new THREE.Vector3(...sign.map((s, i) => (i === axis ? 0 : s))).normalize();
            const angle = from.angleTo(middle);
            let last = null;
            for (let i = 0; i <= steps; i++) {
                const t = i / steps;
                const direction = from.clone().multiplyScalar(Math.sin((1 - t) * angle))
                    .addScaledVector(middle, Math.sin(t * angle)).divideScalar(Math.sin(angle));
                const point = centre.clone().addScaledVector(direction, radius);
                if (last) ends.push(last, point);
                last = point;
            }
        }
    }
    return ends;
}

// Groups for "bubbles": the sub-groups under a place in a hierarchy, and how
// they are linked. No drawing here.
import { sourceQualifiers } from './genbank.js';
import { lineage } from './taxonomy.js';

export const MAX_BUBBLES = 8;

/**
 * The path of every point from the top of its hierarchy:
 * - a taxonomic lineage, e.g. ['Eukaryota', 'Metazoa', ...]
 * - a haplogroup by its parts, e.g. L2a1 -> ['L', 'L2', 'L2a', 'L2a1']
 * - otherwise the map's own colour group.
 */
export function hierarchy(map) {
    const column = map.labelNames.indexOf('Taxa');
    let kind = 'group';
    let paths = null;
    if (column >= 0 && map.size) {
        const first = map.points.find((p) => sourceQualifiers(p.labels[column]) || lineage(p.labels[column]).length > 1);
        if (first && sourceQualifiers(first.labels[column])) {
            kind = 'haplogroup';
            paths = map.points.map((p) => {
                const name = sourceQualifiers(p.labels[column])?.find((r) => r.label === 'Haplogroup')?.value ?? '';
                const parts = /^[A-Z]/.test(name) ? name.match(/[A-Z]+|[a-z]+|\d+/g) : [];
                return parts.map((_, i) => parts.slice(0, i + 1).join(''));
            });
        } else if (first) {
            kind = 'taxonomy';
            paths = map.points.map((p) => lineage(p.labels[column]));
        }
    }
    if (!paths) {
        const names = [];
        map.groupSizes.forEach((size, group) => {
            const at = map.legendColors.indexOf(map.colors[group]);
            const name = at < 0 ? map.colors[group] : map.legendLabels[at].replace(/<\/?u>|\s*\(\d[\d,]*\)/g, '');
            for (let i = 0; i < size; i++) names.push([name]);
        });
        paths = names;
    }
    return { kind, paths };
}

const under = (path, prefix) => prefix.every((name, i) => path[i] === name);

/** The part all points share, which would otherwise be a single bubble. */
export function startPath({ paths }, prefix = []) {
    const path = [...prefix];
    for (;;) {
        let next = null;
        for (const p of paths) {
            if (!under(p, path)) continue;
            if (p.length <= path.length) return path;
            if (next === null) next = p[path.length];
            else if (p[path.length] !== next) return path;
        }
        if (next === null) return path;
        path.push(next);
    }
}

/**
 * The sub-groups directly under `prefix`, largest first:
 * { groups: [{ name, indices }], others: number of points in smaller groups }
 */
export function childGroups({ paths }, prefix, limit = MAX_BUBBLES) {
    const found = new Map();
    paths.forEach((path, i) => {
        if (path.length <= prefix.length || !under(path, prefix)) return;
        const name = path[prefix.length];
        if (!found.has(name)) found.set(name, []);
        found.get(name).push(i);
    });
    const all = [...found].map(([name, indices]) => ({ name, indices })).sort((a, b) => b.indices.length - a.indices.length);
    return { groups: all.slice(0, limit), others: all.slice(limit).reduce((sum, g) => sum + g.indices.length, 0) };
}

export function centroid(map, indices) {
    const dimensions = map.points[indices[0]].coords.length;
    const sum = new Array(dimensions).fill(0);
    for (const i of indices) map.points[i].coords.forEach((c, d) => (sum[d] += c || 0));
    return sum.map((s) => s / indices.length);
}

/**
 * The points without the farthest few, so that one stray does not inflate a
 * bubble. Small groups are kept whole.
 */
export function trimmed(positions, fraction = 0.02) {
    if (positions.length < 50) return positions;
    const centre = [0, 1, 2].map((d) => positions.reduce((sum, p) => sum + p[d], 0) / positions.length);
    const away = (p) => (p[0] - centre[0]) ** 2 + (p[1] - centre[1]) ** 2 + (p[2] - centre[2]) ** 2;
    return [...positions].sort((a, b) => away(a) - away(b)).slice(0, positions.length - Math.floor(positions.length * fraction));
}

/**
 * Splits points into separate clouds: points are put in cubes of side `cell`,
 * and touching cubes belong together. Strays (clouds under 1% of the group,
 * or under 3 points) are left out unless nothing else remains.
 */
export function clouds(positions, cell = 0.1) {
    const cubes = new Map();
    for (const p of positions) {
        const key = p.map((v) => Math.floor(v / cell)).join();
        if (!cubes.has(key)) cubes.set(key, []);
        cubes.get(key).push(p);
    }
    const seen = new Set();
    const found = [];
    for (const start of cubes.keys()) {
        if (seen.has(start)) continue;
        seen.add(start);
        const queue = [start];
        const members = [];
        while (queue.length) {
            const key = queue.pop();
            members.push(...cubes.get(key));
            const [x, y, z] = key.split(',').map(Number);
            for (let dx = -1; dx <= 1; dx++) {
                for (let dy = -1; dy <= 1; dy++) {
                    for (let dz = -1; dz <= 1; dz++) {
                        const near = [x + dx, y + dy, z + dz].join();
                        if (cubes.has(near) && !seen.has(near)) {
                            seen.add(near);
                            queue.push(near);
                        }
                    }
                }
            }
        }
        found.push(members);
    }
    const large = found.filter((c) => c.length >= Math.max(3, positions.length / 100));
    return large.length ? large : [positions];
}

/** Minimum spanning tree (Prim) of points given by coordinates: [[a, b], ...]. */
export function spanningTree(centres) {
    const distance = (a, b) => Math.hypot(...centres[a].map((v, d) => v - centres[b][d]));
    const joined = new Set(centres.length ? [0] : []);
    const links = [];
    while (joined.size < centres.length) {
        let best = null;
        for (const a of joined) {
            for (let b = 0; b < centres.length; b++) {
                if (!joined.has(b) && (!best || distance(a, b) < best.length)) best = { a, b, length: distance(a, b) };
            }
        }
        links.push([best.a, best.b]);
        joined.add(best.b);
    }
    return links;
}

// Groups for convex hulls: the sub-groups under a place in a hierarchy, and how
// they are linked. No drawing here.
import { sourceQualifiers } from './genbank.js';
import { lineage } from './taxonomy.js';

export const MAX_HULLS = 8;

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

/** The part all points share, which would otherwise be a single hull. */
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

/** Every point under `prefix`. */
export const pointsUnder = ({ paths }, prefix) => paths.flatMap((path, i) => (under(path, prefix) ? [i] : []));

/** What a cluster is made of at the level below `prefix`, largest first: "Mammalia 80%, Amphibia 20%". */
export function composition({ paths }, prefix, indices, most = 3) {
    const found = new Map();
    for (const i of indices) {
        const name = paths[i][prefix.length] ?? paths[i].at(-1) ?? 'unnamed';
        found.set(name, (found.get(name) ?? 0) + 1);
    }
    const all = [...found].sort((a, b) => b[1] - a[1]);
    // Of one group: the deepest name all of them share says more.
    if (all.length === 1) return startPath({ paths: indices.map((i) => paths[i]) }, prefix).at(-1) ?? all[0][0];
    const named = all.slice(0, most).map(([name, n]) => `${name} ${Math.max(1, Math.round((100 * n) / indices.length))}%`);
    return named.join(', ') + (all.length > most ? ', …' : '');
}

/**
 * The sub-groups directly under `prefix`, largest first:
 * { groups: [{ name, indices }], others: number of points in smaller groups }
 */
export function childGroups({ paths }, prefix, limit = MAX_HULLS) {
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
 * Splits points into separate clouds: points are put in cubes of side `cell`,
 * and touching cubes belong together. Every point is in one cloud, so the
 * hulls leave nothing out.
 */
export function clouds(positions, cell = 0.08) {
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
    return found;
}

/** Minimum spanning tree (Prim) of points given by coordinates: [[a, b], ...]. */
export function spanningTree(centres) {
    const distance = (a, b) => Math.hypot(...centres[a].map((v, d) => v - centres[b][d]));
    // For each point not yet joined, its nearest joined one; quick enough for thousands of clusters.
    const nearest = centres.map((_, b) => ({ a: 0, b, length: b ? distance(0, b) : 0 }));
    const waiting = new Set(nearest.slice(1));
    const links = [];
    while (waiting.size) {
        let best = null;
        for (const next of waiting) if (!best || next.length < best.length) best = next;
        waiting.delete(best);
        links.push([best.a, best.b]);
        for (const other of waiting) {
            const length = distance(best.b, other.b);
            if (length < other.length) Object.assign(other, { a: best.b, length });
        }
    }
    return links;
}

/**
 * Joins all the pieces by their closest pairs of points: the pair across two
 * pieces with the smallest distance, and so on until every piece is linked.
 * distance(i, j) between two points. Returns [{ from, to, length }].
 */
export function closestLinks(pieces, distance) {
    const waiting = new Map(); // point not yet linked -> its piece and nearest linked point
    pieces.forEach((indices, piece) => {
        if (piece) for (const i of indices) waiting.set(i, { piece, from: -1, length: Infinity });
    });
    const links = [];
    let joined = pieces[0] ?? [];
    while (waiting.size) {
        let best = null;
        for (const [to, near] of waiting) {
            for (const from of joined) {
                const length = distance(from, to);
                if (length < near.length) Object.assign(near, { from, length });
            }
            if (!best || near.length < best.length) best = { to, ...near };
        }
        links.push({ from: best.from, to: best.to, length: best.length });
        joined = pieces[best.piece];
        for (const i of joined) waiting.delete(i);
    }
    return links;
}

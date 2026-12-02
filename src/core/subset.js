// A new map from some of the points of another one.
import { MoDMap } from './MoDMap.js';
import { findMap } from './catalog.js';
import { matrixRows } from './distances.js';

const withoutCounts = (label) => label.replace(/<\/?u>/g, '').replace(/\s*\(\d[\d,]*\)/g, '').trim();

/**
 * Where a map's published distances and images are: {map, size, rows}, rows
 * being the matrix row of each point. Null if it has no published origin.
 */
export function originOf(map, name) {
    if (map.source) return map.source;
    const known = findMap(name);
    return known ? { map: known.slug, size: map.size, rows: matrixRows(map) } : null;
}

/** indices: ascending. points: new coordinates. origin: of the source, if any. */
export function subsetMap(source, indices, points, origin = null) {
    const groupOf = [];
    source.groupSizes.forEach((size, group) => {
        for (let i = 0; i < size; i++) groupOf.push(group);
    });
    const counts = source.groupSizes.map(() => 0);
    indices.forEach((i) => counts[groupOf[i]]++);
    const used = counts.map((count, group) => ({ count, color: source.colors[group] })).filter((g) => g.count);

    const colors = [...new Set(used.map((g) => g.color))];
    const legend = colors.map((color) => {
        const at = source.legendColors.indexOf(color);
        const name = at < 0 ? color : withoutCounts(source.legendLabels[at]);
        const total = used.filter((g) => g.color === color).reduce((sum, g) => sum + g.count, 0);
        return `${name} (${total})`;
    });

    const [title = '', material = '', , distance = ''] = source.caption.split('#');
    return new MoDMap({
        groupSizes: used.map((g) => g.count),
        colors: used.map((g) => g.color),
        labelNames: source.labelNames,
        legendColors: colors,
        legendLabels: legend,
        caption: `${title.replace(/ \(selection\)$/, '')} (selection)#${material}#${indices.length} sequences#${distance}#NA`,
        points: indices.map((index, i) => ({ coords: points[i], labels: source.points[index].labels })),
        source: origin && { ...origin, rows: indices.map((i) => origin.rows[i]) },
        cgrsAvailable: source.cgrsAvailable,
        distMatrixAvailable: source.distMatrixAvailable,
        wikipediaImagesEnabled: source.wikipediaImagesEnabled,
        googleImagesEnabled: source.googleImagesEnabled,
    });
}

/** A stable name for a set of matrix rows, so that a computed map can be found again. */
export function selectionId(mapName, rows) {
    let a = 2166136261;
    let b = 5381;
    // v2: stored maps record their origin.
    const text = `v2:${mapName}:${rows.join(',')}`;
    for (let i = 0; i < text.length; i++) {
        const code = text.charCodeAt(i);
        a = Math.imul(a ^ code, 16777619) >>> 0;
        b = (Math.imul(b, 33) + code) >>> 0;
    }
    return `sel-${a.toString(36)}-${b.toString(36)}`;
}

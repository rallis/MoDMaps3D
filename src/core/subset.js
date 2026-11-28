// A new map from some of the points of another one.
import { MoDMap } from './MoDMap.js';

const withoutCounts = (label) => label.replace(/<\/?u>/g, '').replace(/\s*\(\d[\d,]*\)/g, '').trim();

/** indices: ascending. points: new coordinates, in the same order. */
export function subsetMap(source, indices, points) {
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
        caption: `${title} (selection)#${material}#${indices.length} sequences#${distance}#NA`,
        points: indices.map((index, i) => ({ coords: points[i], labels: source.points[index].labels })),
    });
}

/** A stable name for a selection, so that a computed map can be found again. */
export function selectionId(mapName, indices) {
    let a = 2166136261;
    let b = 5381;
    const text = `${mapName}:${indices.join(',')}`;
    for (let i = 0; i < text.length; i++) {
        const code = text.charCodeAt(i);
        a = Math.imul(a ^ code, 16777619) >>> 0;
        b = (Math.imul(b, 33) + code) >>> 0;
    }
    return `sel-${a.toString(36)}-${b.toString(36)}`;
}

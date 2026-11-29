// Selecting points by drawing, and combining selections.

/** Is [x, y] inside the polygon [[x, y], ...]? */
export function pointInPolygon([x, y], polygon) {
    let inside = false;
    for (let i = 0, j = polygon.length - 1; i < polygon.length; j = i++) {
        const [xi, yi] = polygon[i];
        const [xj, yj] = polygon[j];
        if ((yi > y) !== (yj > y) && x < ((xj - xi) * (y - yi)) / (yj - yi) + xi) inside = !inside;
    }
    return inside;
}

/** mode: new | add | remove | keep (only what is in both). Result is ascending. */
export function combine(current, drawn, mode) {
    const next = new Set(drawn);
    let result;
    if (mode === 'add') result = new Set([...current, ...drawn]);
    else if (mode === 'remove') result = new Set(current.filter((i) => !next.has(i)));
    else if (mode === 'keep') result = new Set(current.filter((i) => next.has(i)));
    else result = next;
    return [...result].sort((a, b) => a - b);
}

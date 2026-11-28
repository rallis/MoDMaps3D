// A highlight colour that stands out from the colours a map already uses.

// The colour names used in map files.
const NAMED = {
    black: '#000000', blue: '#0000ff', brown: '#a52a2a', cyan: '#00ffff', gray: '#808080', green: '#008000',
    lime: '#00ff00', magenta: '#ff00ff', olive: '#808000', orange: '#ffa500', pink: '#ffc0cb', purple: '#800080',
    red: '#ff0000', seagreen: '#2e8b57', silver: '#c0c0c0', yellow: '#ffff00',
};

// Bright colours, in order of preference.
export const HIGHLIGHTS = ['#ffe600', '#ff1fd1', '#00e5ff', '#28ee2f', '#ff8c00'];
// Far enough apart to tell at a glance (CIE76 difference).
const ENOUGH = 60;

function lab(hex) {
    const [r, g, b] = [1, 3, 5].map((at) => {
        const v = parseInt(hex.slice(at, at + 2), 16) / 255;
        return v <= 0.04045 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4;
    });
    const f = (t) => (t > 0.008856 ? Math.cbrt(t) : 7.787 * t + 16 / 116);
    const x = f((0.4124 * r + 0.3576 * g + 0.1805 * b) / 0.95047);
    const y = f(0.2126 * r + 0.7152 * g + 0.0722 * b);
    const z = f((0.0193 * r + 0.1192 * g + 0.9505 * b) / 1.08883);
    return [116 * y - 16, 500 * (x - y), 200 * (y - z)];
}

export const difference = (a, b) => Math.hypot(...lab(a).map((v, i) => v - lab(b)[i]));

/**
 * The first preferred colour that is clearly unlike every colour of the map,
 * or else the one farthest from them. `used`: colour names or #rrggbb.
 */
export function contrastColor(used) {
    const taken = [...new Set(used)]
        .map((name) => (/^#[0-9a-f]{6}$/i.test(name) ? name : NAMED[String(name).toLowerCase()]))
        .filter(Boolean);
    const nearest = (candidate) => Math.min(...taken.map((color) => difference(candidate, color)));
    return HIGHLIGHTS.find((c) => nearest(c) >= ENOUGH)
        ?? HIGHLIGHTS.reduce((best, c) => (nearest(c) > nearest(best) ? c : best));
}

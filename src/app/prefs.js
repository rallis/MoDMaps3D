// What the person has closed or switched off, kept for the next map.
// Only their own clicks are stored: what a link asks for applies to that visit.
const KEY = 'viewer-prefs';

export function readPrefs() {
    try {
        return JSON.parse(localStorage.getItem(KEY)) ?? {};
    } catch {
        return {}; // no storage, or something else under the key
    }
}

export function keepPref(name, value) {
    try {
        localStorage.setItem(KEY, JSON.stringify({ ...readPrefs(), [name]: value }));
    } catch {
        // without storage the choice lasts for the visit
    }
}

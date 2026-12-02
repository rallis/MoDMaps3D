// The haplogroup maps store a GenBank "source" feature where others have taxonomy.

const NAMES = {
    haplogroup: 'Haplogroup',
    submitted_haplogroup: 'Submitted haplogroup',
    haplogrep_haplogroup: 'Haplogrep haplogroup',
    haplogrep_quality: 'Haplogrep quality',
    isolate: 'Isolate',
    pop_variant: 'Population',
    country: 'Country',
    isolation_source: 'Isolation source',
    sub_species: 'Subspecies',
    ethnicity: 'Ethnicity',
    origin_locality: 'Origin',
    origin_coordinates: 'Coordinates',
};
// The same for every point of these maps.
const SKIP = ['organism', 'organelle', 'mol_type', 'db_xref'];

/** [{label, value}] from /key="value" qualifiers, or null if the text has none. */
export function sourceQualifiers(text) {
    const flat = String(text ?? '').replace(/[{}]/g, ' ').replace(/\s+/g, ' ');
    const found = [...flat.matchAll(/\/(\w+)="([^"]*)"/g)];
    if (!found.length) return null;
    const rows = [];
    const add = (key, value) => {
        if (value && !SKIP.includes(key)) rows.push({ label: NAMES[key] ?? key.replace(/_/g, ' '), value });
    };
    for (const [, key, value] of found) {
        if (key !== 'note') {
            add(key, value.trim());
            continue;
        }
        // Notes often hold several "name: value" parts.
        for (const part of value.split(';')) {
            const [, name, rest] = /^\s*(\w+):\s*(.*)$/.exec(part) ?? [];
            if (name && NAMES[name]) add(name, rest.trim());
            else add('note', part.trim());
        }
    }
    return rows;
}

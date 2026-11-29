// The descriptive labels of a point as separate terms, and the points sharing one.
import { sourceQualifiers } from './genbank.js';

/** "{Eukaryota  Metazoa}" or "Eukaryota; Metazoa" as a list of names. */
export const lineage = (text) =>
    String(text ?? '').replace(/[{}]/g, '').split(/\s{2,}|;\s*/).map((t) => t.trim()).filter(Boolean);

/**
 * Rows for a point's Taxa label: [{label, terms}]. Haplogroup maps hold named
 * fields there instead of a lineage.
 */
export function taxonomyRows(text) {
    const fields = sourceQualifiers(text);
    if (fields) return fields.map(({ label, value }) => ({ label, terms: [value] }));
    const terms = lineage(text);
    return terms.length && terms[0] !== 'undefined' ? [{ label: 'Taxonomy', terms }] : [];
}

/** Indices of the points having exactly this term in the row of that name. */
export function pointsWithTerm(map, label, term) {
    const column = map.labelNames.indexOf('Taxa');
    const hits = [];
    if (column < 0) return hits;
    map.points.forEach((point, i) => {
        if (taxonomyRows(point.labels[column]).some((row) => row.label === label && row.terms.includes(term))) hits.push(i);
    });
    return hits;
}

// A Molecular Distance Map: points in 5 dimensions, in coloured groups,
// each with labels. It holds data and rules and does not draw anything.

/** Published legends mark heading entries with <u>…</u>. */
export function legendEntries(labels, colors) {
    return labels.map((label, i) => {
        const text = label.replace(/<\/?u>/g, '');
        return { text: text.charAt(0).toUpperCase() + text.slice(1), color: colors[i], heading: label.includes('<u>') };
    });
}

export class MoDMap {
    constructor({ groupSizes, colors, labelNames, legendColors, legendLabels, caption, points }) {
        this.groupSizes = groupSizes;
        this.colors = colors;
        this.labelNames = labelNames;
        this.legendColors = legendColors;
        this.legendLabels = legendLabels;
        this.caption = caption;
        /** [{ coords: number[], labels: string[] }] in group order */
        this.points = points;
    }

    get size() {
        return this.points.length;
    }

    label(i, name) {
        const column = this.labelNames.indexOf(name);
        return column < 0 ? undefined : this.points[i].labels[column];
    }

    /** Colour of every point, from its group. */
    pointColors() {
        const out = [];
        this.groupSizes.forEach((size, group) => {
            for (let i = 0; i < size; i++) out.push(this.colors[group]);
        });
        return out;
    }

    /** Indices of points whose accession, name or taxonomy contains the text. */
    search(query) {
        const needle = query.toLowerCase();
        const columns = ['Acc', 'Name', 'Taxa', 'BioInfo']
            .map((name) => this.labelNames.indexOf(name))
            .filter((column) => column >= 0);
        const hits = [];
        this.points.forEach((point, i) => {
            if (columns.some((c) => String(point.labels[c]).toLowerCase().includes(needle))) hits.push(i);
        });
        return hits;
    }

    /** A list of problems; empty when the map is consistent. */
    validate() {
        const problems = [];
        if (!this.groupSizes.every((n) => Number.isInteger(n) && n >= 0)) {
            problems.push('group sizes must be whole numbers');
        } else if (this.groupSizes.reduce((a, b) => a + b, 0) !== this.points.length) {
            problems.push('group sizes do not add up to the number of points');
        }
        if (this.colors.length !== this.groupSizes.length) problems.push('each group needs one colour');
        if (this.legendColors.length !== this.legendLabels.length) problems.push('legend colours and names differ');
        this.points.forEach((point, i) => {
            if (!point.coords.every(Number.isFinite)) problems.push(`point ${i} has a bad coordinate`);
            if (point.labels.length !== this.labelNames.length) problems.push(`point ${i} has missing labels`);
        });
        return problems;
    }
}

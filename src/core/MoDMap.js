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
    constructor({ groupSizes, colors, labelNames, legendColors, legendLabels, caption, points, source, cgrsAvailable, distMatrixAvailable,
        wikipediaImagesEnabled, googleImagesEnabled }) {
        // For a map made from part of a published one:
        // { map: short name, size: its number of points, rows: matrix row of each point here }
        if (source) this.source = source;
        // Settings of this map, in every map file we publish or write. false switches the
        // feature off. Older input (.txt maps, maps already stored in a browser) has no
        // settings and counts as true: the feature shows where there is a folder for it.
        this.cgrsAvailable = cgrsAvailable !== false;
        this.distMatrixAvailable = distMatrixAvailable !== false;
        this.wikipediaImagesEnabled = wikipediaImagesEnabled !== false;
        this.googleImagesEnabled = googleImagesEnabled !== false;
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

    /**
     * Indices of points whose accession, name or taxonomy contains the text,
     * best first: a word in the name or accession starting with it, then any
     * other match there, then the taxonomy only.
     */
    search(query) {
        const needle = query.toLowerCase();
        const columns = ['Acc', 'Name', 'Taxa', 'BioInfo']
            .map((name) => this.labelNames.indexOf(name))
            .filter((column) => column >= 0);
        const main = ['Acc', 'Name'].map((name) => this.labelNames.indexOf(name)).filter((column) => column >= 0);
        const startsWord = (text) => {
            for (let at = text.indexOf(needle); at >= 0; at = text.indexOf(needle, at + 1)) {
                if (at === 0 || !/[a-z0-9]/.test(text[at - 1])) return true;
            }
            return false;
        };
        const ranked = [[], [], []];
        this.points.forEach((point, i) => {
            const text = (c) => String(point.labels[c]).toLowerCase();
            if (main.some((c) => startsWord(text(c)))) ranked[0].push(i);
            else if (main.some((c) => text(c).includes(needle))) ranked[1].push(i);
            else if (columns.some((c) => text(c).includes(needle))) ranked[2].push(i);
        });
        return ranked.flat();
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

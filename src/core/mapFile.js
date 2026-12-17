// The only reader and writer of the map file formats.
import { MoDMap } from './MoDMap.js';

const list = (line) => line.split(',').map((item) => item.trim());

export function parseMapText(text) {
    const lines = text.replace(/^﻿/, '').trim().split('\n').map((line) => line.replace(/\r$/, ''));
    if (lines.length < 7) throw new Error('not a map file');
    const labelCount = Number(lines[2]);
    let dimensions = 5;
    let start = 7;
    if (lines[7]?.trim() === 'pointDimensions') {
        dimensions = Number(lines[8]);
        start = 9;
    }
    if (!Number.isInteger(labelCount) || !Number.isInteger(dimensions)) throw new Error('not a map file');
    const points = [];
    for (let i = start; i + dimensions <= lines.length; i += dimensions + labelCount) {
        const labels = lines.slice(i + dimensions, i + dimensions + labelCount);
        while (labels.length < labelCount) labels.push('');
        points.push({ coords: lines.slice(i, i + dimensions).map(Number), labels });
    }
    return new MoDMap({
        groupSizes: list(lines[0]).map(Number),
        colors: list(lines[1]),
        labelNames: list(lines[3]),
        legendColors: list(lines[4]),
        legendLabels: list(lines[5]),
        caption: lines[6].trim(),
        points,
    });
}

export function serializeMapText(map) {
    const lines = [
        map.groupSizes.join(','),
        map.colors.join(','),
        String(map.labelNames.length),
        map.labelNames.join(','),
        map.legendColors.join(','),
        map.legendLabels.join(','),
        map.caption,
    ];
    for (const point of map.points) lines.push(...point.coords.map(String), ...point.labels);
    return lines.join('\n');
}

const FORMAT = 'modmap';

/** The JSON format, one point per line so that changes stay readable. */
export function serializeMapJson(map) {
    const [title = '', description = '', sequences = '', distance = '', averageLength = ''] = map.caption.split('#');
    const head = {
        format: FORMAT,
        version: 1,
        title,
        description,
        sequences,
        distance,
        averageLength,
        groups: map.groupSizes.map((size, i) => ({ size, color: map.colors[i] })),
        legend: map.legendLabels.map((label, i) => ({ label, color: map.legendColors[i] })),
        labels: map.labelNames,
        source: map.source, // left out when there is none
        cgrsAvailable: map.cgrsAvailable,
        distMatrixAvailable: map.distMatrixAvailable,
        wikipediaImagesEnabled: map.wikipediaImagesEnabled,
        googleImagesEnabled: map.googleImagesEnabled,
    };
    const points = map.points.map((p) => JSON.stringify([p.coords, p.labels])).join(',\n');
    return `${JSON.stringify(head).slice(0, -1)},"caption":${JSON.stringify(map.caption)},"points":[\n${points}\n]}\n`;
}

/**
 * The same JSON laid out for reading: one setting per line, and one line per
 * group, legend entry and point.
 */
export function readableMapJson(text) {
    const spaced = (value) => JSON.stringify(value, null, 1).replace(/\n\s*/g, ' ');
    const entries = Object.entries(JSON.parse(text)).map(([key, value]) => {
        const nested = Array.isArray(value) && value.some((item) => typeof item === 'object');
        const shown = nested ? `[\n${value.map((item) => `    ${spaced(item)}`).join(',\n')}\n  ]` : spaced(value);
        return `  ${JSON.stringify(key)}: ${shown}`;
    });
    return `{\n${entries.join(',\n')}\n}`;
}

export function parseMapJson(text) {
    const data = JSON.parse(text);
    if (data.format !== FORMAT || data.version !== 1) throw new Error('not a map file');
    return new MoDMap({
        groupSizes: data.groups.map((g) => g.size),
        colors: data.groups.map((g) => g.color),
        labelNames: data.labels,
        legendColors: data.legend.map((entry) => entry.color),
        legendLabels: data.legend.map((entry) => entry.label),
        caption: data.caption,
        points: data.points.map(([coords, labels]) => ({ coords, labels })),
        source: data.source,
        cgrsAvailable: data.cgrsAvailable,
        distMatrixAvailable: data.distMatrixAvailable,
        wikipediaImagesEnabled: data.wikipediaImagesEnabled,
        googleImagesEnabled: data.googleImagesEnabled,
    });
}

// Colours go into the page's styles: names and plain values only, nothing that could load an address.
const COLOUR = /^(#[0-9a-f]{3,8}|[a-z]+|(rgb|hsl)a?\([\d.,%\s/]+\))$/i;

/** parseMapJson for a file a person chose: says what is wrong with it rather than drawing it badly. */
export function checkMapJson(text) {
    const wrong = (what) => new Error(`This is not a map file: ${what}.`);
    let data;
    try {
        data = JSON.parse(text.replace(/^\uFEFF/, ''));
    } catch (e) {
        throw wrong(`it is not valid JSON (${e.message})`);
    }
    if (data?.format !== FORMAT || data.version !== 1) throw wrong(`it has no "format": "${FORMAT}", "version": 1`);
    for (const key of ['groups', 'legend', 'labels', 'points']) {
        if (!Array.isArray(data[key])) throw wrong(`"${key}" is missing or not a list`);
    }
    if (typeof data.caption !== 'string') throw wrong('"caption" is missing');
    if (!data.points.length) throw wrong('it has no points');
    for (const entry of [...data.groups, ...data.legend]) {
        if (!COLOUR.test(entry?.color)) throw wrong('a group or legend entry has no usable colour');
    }
    const sizes = data.groups.reduce((sum, g) => sum + (Number.isInteger(g.size) && g.size >= 0 ? g.size : NaN), 0);
    if (sizes !== data.points.length) throw wrong('the group sizes do not add up to the number of points');
    data.points.forEach((point, i) => {
        const [coords, labels] = Array.isArray(point) ? point : [];
        if (!Array.isArray(coords) || !coords.length || !coords.every(Number.isFinite)) throw wrong(`point ${i + 1} has no coordinates`);
        if (!Array.isArray(labels) || labels.length !== data.labels.length) throw wrong(`point ${i + 1} does not have ${data.labels.length} labels`);
    });
    return parseMapJson(text.replace(/^\uFEFF/, ''));
}

/** Either format. */
export const parseMap = (text) => (text.trimStart().startsWith('{') ? parseMapJson(text) : parseMapText(text));

// Characters that have a meaning in the text format.
const safe = (value) => String(value ?? '').replace(/[,#\r\n]+/g, ' ').trim();
const line = (value) => String(value ?? '').replace(/[\r\n]+/g, ' ').trim();

/**
 * A map from computed data:
 * { description, groups: [{name, color, accession_numbers}], points, all_sequences_info }
 * This is also the JSON that the 2016 offline MDS script wrote.
 */
export function mapFromDataset(data) {
    const groups = data.groups;
    const sizes = groups.map((g) => g.accession_numbers.length);
    const total = sizes.reduce((a, b) => a + b, 0);
    if (data.points.length !== total || data.all_sequences_info.length !== total) {
        throw new Error('the number of points does not match the groups');
    }
    const names = groups.map((g) => safe(g.name));
    // Where a fragment or a file's sequence came from; maps of whole NCBI records have no such column.
    const sourced = data.all_sequences_info.some((info) => info.source);
    // Names taken from the user's own files are not looked up on other sites.
    const local = data.all_sequences_info.some((info) => info.local);
    return new MoDMap({
        groupSizes: sizes,
        colors: groups.map((g) => safe(g.color)),
        labelNames: ['Index', 'Acc', 'Name', 'Length', 'Taxa', ...(sourced ? ['Source'] : [])],
        wikipediaImagesEnabled: !local,
        googleImagesEnabled: !local,
        cgrsAvailable: false,
        distMatrixAvailable: false,
        legendColors: groups.map((g) => safe(g.color)),
        legendLabels: names.map((name, i) => `${name} (${sizes[i]})`),
        caption: `${names.join(', ')}#${safe(data.description)}#${total}#Approx.Inf.Dist#NA`,
        points: data.points.map((coords, i) => {
            const info = data.all_sequences_info[i];
            return {
                coords: coords.map(Number),
                labels: [
                    String(i),
                    line(info.accession_number),
                    line(String(info.header ?? '').replace(/^>/, '').split('|').pop()),
                    String(info.sequence_length),
                    line(info.taxa_info),
                    ...(sourced ? [line(info.source)] : []),
                ],
            };
        }),
    });
}

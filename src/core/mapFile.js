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

// Characters that have a meaning in the text format.
const safe = (value) => String(value ?? '').replace(/[,#\r\n]+/g, ' ').trim();
const line = (value) => String(value ?? '').replace(/[\r\n]+/g, ' ').trim();

/**
 * A map from computed data:
 * { description, groups: [{name, color, accession_numbers}], points, all_sequences_info }
 * This is also the JSON that extra/mds.py writes.
 */
export function mapFromDataset(data) {
    const groups = data.groups;
    const sizes = groups.map((g) => g.accession_numbers.length);
    const total = sizes.reduce((a, b) => a + b, 0);
    if (data.points.length !== total || data.all_sequences_info.length !== total) {
        throw new Error('the number of points does not match the groups');
    }
    const names = groups.map((g) => safe(g.name));
    return new MoDMap({
        groupSizes: sizes,
        colors: groups.map((g) => safe(g.color)),
        labelNames: ['Index', 'Acc', 'Name', 'Length', 'Taxa'],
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
                ],
            };
        }),
    });
}

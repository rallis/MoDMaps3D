// FASTA parsing and cleaning.

/** Header (without '>') and sequence of a FASTA text. Handles CRLF and lowercase. */
export function parseFasta(text) {
    let header = '';
    const parts = [];
    for (const raw of String(text).split(/\r\n|\n|\r/)) {
        const line = raw.trim();
        if (line.startsWith('>')) {
            if (parts.length) break; // only the first record
            header = header || line.slice(1).trim();
        } else if (line) {
            parts.push(line.replace(/\s+/g, ''));
        }
    }
    return { header, sequence: parts.join('').toUpperCase() };
}

/** Every record of a FASTA text that has a sequence. */
export function parseFastaRecords(text) {
    const records = [];
    let parts = null;
    const close = () => {
        if (parts) records.at(-1).sequence = parts.join('').toUpperCase();
    };
    for (const raw of String(text).replace(/^﻿/, '').split(/\r\n|\n|\r/)) {
        const line = raw.trim();
        if (!line || line.startsWith(';')) continue;
        if (line.startsWith('>')) {
            close();
            records.push({ header: line.slice(1).trim(), sequence: '' });
            parts = [];
        } else if (!parts) {
            throw new Error('not a FASTA file: it does not start with ">"');
        } else {
            parts.push(line.replace(/\s+/g, ''));
        }
    }
    close();
    return records.filter((r) => r.sequence);
}

/** Keeps A, C, G and T only; ambiguous bases are removed. */
export function cleanSequence(sequence) {
    return sequence.toUpperCase().replace(/[^ACGT]/g, '');
}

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

/** Keeps A, C, G and T only; ambiguous bases are removed. */
export function cleanSequence(sequence) {
    return sequence.toUpperCase().replace(/[^ACGT]/g, '');
}

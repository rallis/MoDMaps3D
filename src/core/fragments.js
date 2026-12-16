// Cutting a sequence into consecutive pieces of one size.

export const MIN_FRAGMENT = 100;
/** What to do with a last piece shorter than the size. */
export const LEFTOVERS = ['drop', 'keep', 'merge'];

/**
 * [{ start, end }] with 1-based, inclusive positions in the sequence as given.
 * A sequence no longer than `size` stays whole, whatever `leftover` says.
 */
export function fragmentRanges(length, size, leftover = 'drop') {
    if (!Number.isInteger(size) || size < MIN_FRAGMENT) {
        throw new Error(`The fragment size must be a whole number of at least ${MIN_FRAGMENT} bp`);
    }
    if (!LEFTOVERS.includes(leftover)) throw new Error('unknown choice for the last piece');
    if (length <= size) return [{ start: 1, end: length }];
    const full = Math.floor(length / size);
    const ranges = Array.from({ length: full }, (_, i) => ({ start: i * size + 1, end: (i + 1) * size }));
    const done = full * size;
    if (done < length) {
        if (leftover === 'keep') ranges.push({ start: done + 1, end: length });
        else if (leftover === 'merge') ranges.at(-1).end = length;
    }
    return ranges;
}

/**
 * Roughly the memory a map of `count` points needs in the browser, in GB: two
 * matrices of numbers for MDS, and, when starting from sequences, two copies of
 * one bit per possible k-mer for each of them.
 */
export const memoryNeeded = (count, k = 0) => (16 * count * count + (k ? (2 * count * 4 ** k) / 8 : 0)) / 1e9;

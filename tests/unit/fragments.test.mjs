import test from 'node:test';
import assert from 'node:assert/strict';
import { fragmentRanges } from '../../src/core/fragments.js';
import { parseFastaRecords } from '../../src/core/sequence.js';

const spans = (...args) => fragmentRanges(...args).map((r) => [r.start, r.end]);

test('a sequence is cut into pieces of one size', () => {
    assert.deepEqual(spans(300, 100), [[1, 100], [101, 200], [201, 300]]);
    assert.deepEqual(spans(250, 100), [[1, 100], [101, 200]]);
    assert.deepEqual(spans(250, 100, 'keep'), [[1, 100], [101, 200], [201, 250]]);
    assert.deepEqual(spans(250, 100, 'merge'), [[1, 100], [101, 250]]);
});

test('a sequence no longer than the size stays whole', () => {
    for (const leftover of ['drop', 'keep', 'merge']) assert.deepEqual(spans(60, 100, leftover), [[1, 60]]);
});

test('sizes that make no sense are refused', () => {
    for (const size of [0, -5, 99, 150.5, NaN]) assert.throws(() => fragmentRanges(1000, size), /at least 100/);
});

test('every record of a FASTA file is read', () => {
    assert.deepEqual(parseFastaRecords('﻿>a x\r\nac gt\r\nAC\r\n\r\n>empty\n>b\nTTT\n'), [
        { header: 'a x', sequence: 'ACGTAC' },
        { header: 'b', sequence: 'TTT' },
    ]);
    assert.throws(() => parseFastaRecords('ACGT\n'), /not a FASTA file/);
});

import { test } from 'node:test';
import assert from 'node:assert';
import { createRequire } from 'node:module';
import { parseFasta } from '../../src/core/sequence.js';
import { kmerSignature } from '../../src/core/kmer.js';
import { aidDistance, distanceMatrix } from '../../src/core/distance.js';
import { mds } from '../../src/core/mds.js';
import { parseMapText, serializeMapText, mapFromDataset } from '../../src/core/mapFile.js';
import { NcbiClient } from '../../src/io/ncbi.js';

const require = createRequire(import.meta.url);
const { read, publishedMaps, loadApp } = require('../helpers');

const SEQ = 'ACGTTGCAAGGTCCATGACA';

test('FASTA: CRLF, lowercase and header', () => {
    const parsed = parseFasta('>my header\r\nacgttgcaag\r\nGTCCATGACA\r\n');
    assert.deepStrictEqual(parsed, { header: 'my header', sequence: SEQ });
    assert.strictEqual(parseFasta('>a\nAC\n>b\nGT\n').sequence, 'AC');
});

test('k-mers: same sets as the old code', () => {
    const old = loadApp();
    const map = new old.MoDMap3D({ kmer: 3, groups: [] });
    for (const sequence of [SEQ, 'AANAACCRGGTTACGT', 'ACGT'.repeat(50)]) {
        for (const k of [2, 3, 5]) {
            const expected = Array.from(map._buildFCGR(sequence, k).flatFCGR);
            const signature = kmerSignature(sequence, k);
            const actual = expected.map((_, i) => (signature.bits[i >>> 5] >>> (i & 31)) & 1);
            assert.deepStrictEqual(actual, expected);
            assert.strictEqual(signature.size, expected.filter(Boolean).length);
        }
    }
    assert.throws(() => kmerSignature(SEQ, 13), /k-mer size/);
});

test('AID distance and matrix', () => {
    const a = kmerSignature('AAAC', 2);
    const b = kmerSignature('AACG', 2);
    assert.strictEqual(aidDistance(a, a), 0);
    assert.ok(Math.abs(aidDistance(a, b) - 1 / 3) < 1e-12);
    const matrix = distanceMatrix([a, b, a]);
    assert.strictEqual(matrix[1][0], matrix[0][1]);
    assert.strictEqual(matrix[0][2], 0);
});

test('MDS: few points get zeros in unused dimensions, identical points an error', () => {
    const points = mds([[0, 1, 1], [1, 0, 1], [1, 1, 0]]);
    assert.strictEqual(points.length, 3);
    assert.ok(points.every((p) => p.length === 5 && p.slice(2).every((x) => x === 0)));
    assert.throws(() => mds([[0, 0], [0, 0]]), /too similar/);
});

for (const name of publishedMaps()) {
    test(`reads and writes ${name} without loss`, () => {
        const map = parseMapText(read(`maps/${name}`));
        assert.deepStrictEqual(map.validate(), []);
        assert.deepStrictEqual(parseMapText(serializeMapText(map)), map);
    });
}

test('a computed dataset keeps its taxonomy', () => {
    const map = mapFromDataset({
        description: 'test #1',
        groups: [{ name: 'a,b', color: 'red', accession_numbers: ['x'] }],
        points: [[0, 0, 0, 0, 0]],
        all_sequences_info: [{ accession_number: 'x', header: 'gb|x| Some species', sequence_length: 4, taxa_info: 'Eukaryota' }],
    });
    assert.deepStrictEqual(map.validate(), []);
    assert.strictEqual(map.label(0, 'Taxa'), 'Eukaryota');
    assert.strictEqual(map.label(0, 'Name'), 'Some species');
    assert.strictEqual(parseMapText(serializeMapText(map)).caption, 'a b#test  1#1#Approx.Inf.Dist#NA');
});

test('search is plain text, not a regular expression', () => {
    const map = parseMapText(read('maps/Animalia_mtDNA_OrderPrimates.txt'));
    assert.strictEqual(map.search('((((').length, 0);
    assert.strictEqual(map.search('slow loris').length >= 1, true);
});

test('NCBI client retries when throttled and reports failures', async () => {
    const responses = [{ ok: false, status: 429 }, { ok: true, text: async () => '>x\nacgt\n' }];
    const client = new NcbiClient({ interval: 0, fetch: async () => responses.shift() });
    assert.strictEqual((await client.fasta('x')).sequence, 'ACGT');
    const missing = new NcbiClient({ interval: 0, fetch: async () => ({ ok: false, status: 400 }) });
    await assert.rejects(() => missing.fasta('nope'), /status 400/);
});

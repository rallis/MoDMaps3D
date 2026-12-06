import { test } from 'node:test';
import assert from 'node:assert';
import { createRequire } from 'node:module';
import { parseFasta } from '../../src/core/sequence.js';
import { kmerSignature } from '../../src/core/kmer.js';
import { aidDistance, distanceMatrix } from '../../src/core/distance.js';
import { mds } from '../../src/core/mds.js';
import { parseMapText, parseMapJson, serializeMapText, mapFromDataset } from '../../src/core/mapFile.js';
import { NcbiClient } from '../../src/io/ncbi.js';

const require = createRequire(import.meta.url);
const { read, publishedMaps, publishedMap } = require('../helpers');

const SEQ = 'ACGTTGCAAGGTCCATGACA';

test('FASTA: CRLF, lowercase and header', () => {
    const parsed = parseFasta('>my header\r\nacgttgcaag\r\nGTCCATGACA\r\n');
    assert.deepStrictEqual(parsed, { header: 'my header', sequence: SEQ });
    assert.strictEqual(parseFasta('>a\nAC\n>b\nGT\n').sequence, 'AC');
});

test('k-mers: ambiguous bases are removed, then every window is marked', () => {
    for (const sequence of [SEQ, 'AANAACCRGGTTACGT', 'ACGT'.repeat(50)]) {
        for (const k of [2, 3, 5]) {
            // The obvious way, as a reference.
            const clean = sequence.replace(/[^ACGT]/g, '');
            const expected = new Set();
            for (let i = 0; i + k <= clean.length; i++) {
                expected.add([...clean.slice(i, i + k)].reduce((code, base) => 4 * code + 'ACGT'.indexOf(base), 0));
            }
            const signature = kmerSignature(sequence, k);
            const actual = new Set();
            for (let i = 0; i < 4 ** k; i++) {
                if ((signature.bits[i >>> 5] >>> (i & 31)) & 1) actual.add(i);
            }
            assert.deepStrictEqual(actual, expected);
            assert.strictEqual(signature.size, expected.size);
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
    test(`writes ${name} as text and reads it back without loss`, async () => {
        // The text format has no settings: read back, they are the default, true.
        const map = Object.assign(await publishedMap(name), {
            cgrsAvailable: true, distMatrixAvailable: true, wikipediaImagesEnabled: true, googleImagesEnabled: true,
        });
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
    const map = parseMapJson(read('maps/json/primates-2016-148.json'));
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

test('distances of the 2026 Vertebrata and Viruses maps are read from CloudFront, the others from dists/', async () => {
    const { distanceFolder, distanceLocation } = await import('../../src/core/catalog.js');
    assert.match(distanceLocation('vertebrata-2026-7745', 1, 150, 7745).url, /^https:\/\/[a-z0-9]+\.cloudfront\.net\/vertebrata-2026-7745\/dSubMat_1_100_101_200\.txt$/);
    assert.strictEqual(distanceFolder('vertebrata-2026-7745'), 'vertebrata-2026-7745-strand-fix');
    assert.match(distanceLocation('vertebrata-2026-7745-strand-fix', 1, 150, 7745).url, /^https:\/\/[a-z0-9]+\.cloudfront\.net\/vertebrata-2026-7745-strand-fix\/dSubMat_1_100_101_200\.txt$/);
    assert.strictEqual(distanceLocation('primates', 1, 150, 300).url, 'dists/primates/dSubMat_1_100_101_200.txt');
});

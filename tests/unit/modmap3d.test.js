// Records how js/modmap3d.js behaves today. Tests marked `todo` describe known
// bugs: they run and report, but do not fail the suite until the bug is fixed.
const { test } = require('node:test');
const assert = require('node:assert');
const { loadApp } = require('../helpers');

const app = loadApp();
const SEQ = 'ACGTTGCAAGGTCCATGACA';

function newMap(accessions = ['a', 'b'], kmer = 3) {
    return new app.MoDMap3D({
        kmer,
        description: 'test',
        enable_taxa_info: false,
        groups: [{ name: 'g', color: 'red', accession_numbers: accessions }],
    });
}

async function fasta(text) {
    return newMap()._fetch_fasta_from_file('x', text);
}

test('constructor flattens the groups', () => {
    const map = new app.MoDMap3D({
        groups: [
            { name: 'one', color: 'red', accession_numbers: ['a', 'b'] },
            { name: 'two', color: 'blue', accession_numbers: ['c'] },
        ],
    });
    assert.deepStrictEqual(Array.from(map.accession_numbers), ['a', 'b', 'c']);
    assert.deepStrictEqual(Array.from(map.group_sizes), [2, 1]);
});

test('k-mer vector marks the k-mers that occur', () => {
    const signature = newMap()._buildFCGR('AAAAC', 2);
    assert.strictEqual(signature.size, 2); // AA and AC
    assert.strictEqual(signature.flatFCGR.length, 16);
    assert.strictEqual(signature.flatFCGR[0], 1);
    assert.strictEqual(signature.flatFCGR[1], 1);
    assert.strictEqual(newMap()._buildFCGR(SEQ, 3).size, 18);
});

test('k-mer vector drops ambiguous bases', () => {
    assert.strictEqual(newMap()._buildFCGR('AANAA', 2).size, 1);
});

test('AID is one minus shared k-mers over all k-mers', () => {
    const map = newMap();
    const a = map._buildFCGR('AAAC', 2); // AA, AC
    const b = map._buildFCGR('AACG', 2); // AA, AC, CG
    assert.strictEqual(map._compute_AID_distance(a, a, 2), 0);
    assert.ok(Math.abs(map._compute_AID_distance(a, b, 2) - 1 / 3) < 1e-12);
});

test('FASTA file: header and sequence are separated', async () => {
    const info = await fasta('>my header\nACGTTGCAAG\nGTCCATGACA\n');
    assert.strictEqual(info.header, '>my header');
    assert.strictEqual(info.sequence_length, 20);
    assert.strictEqual(info.fcgr, SEQ);
});

test('FASTA with Windows line endings', { todo: 'queue step 5' }, async () => {
    const info = await fasta('>h\r\nACGTTGCAAG\r\nGTCCATGACA\r\n');
    assert.strictEqual(info.sequence_length, 20);
});

test('lowercase sequences give the same k-mers', { todo: 'queue step 5' }, () => {
    assert.strictEqual(newMap()._buildFCGR(SEQ.toLowerCase(), 3).size, 18);
});

function builtMap() {
    const map = newMap(['a']);
    map.finalPoints = [[0.1, 0.2, 0.3, 0.4, 0.5]];
    map.all_sequences_info = [{
        accession_number: 'a',
        header: 'gb|a| Some species',
        sequence_length: 20,
        taxa_info: 'Eukaryota; Primates',
    }];
    return map;
}

test('text export of a built map keeps its layout', () => {
    const lines = builtMap().toTextFile().split('\n');
    assert.deepStrictEqual(lines.slice(0, 7), [
        '1', 'red', '5', 'Index,Acc,Name,Length,Taxa', 'red', 'g (1)', 'g#test#1#Approx.Inf.Dist#NA',
    ]);
    assert.deepStrictEqual(lines.slice(7, 16), [
        '0.1', '0.2', '0.3', '0.4', '0.5', '0', 'a', 'Some species', '20',
    ]);
    assert.strictEqual(lines.length, 17);
});

test('text export keeps the taxonomy', { todo: 'queue step 18' }, () => {
    assert.strictEqual(builtMap().toTextFile().split('\n').pop(), 'Eukaryota; Primates');
});

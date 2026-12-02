import { test } from 'node:test';
import assert from 'node:assert';
import { decodePick, encodePick, query } from '../../src/core/viewState.js';

test('a selection survives a trip through a link', async () => {
    const size = 7430;
    const indices = [0, 1, 2, 63, 64, 500, 501, 502, 7429];
    const text = await encodePick(indices, size);
    assert.match(text, /^[A-Za-z0-9_-]+$/);
    assert.deepStrictEqual(await decodePick(text, size), indices);
});

test('a block of neighbouring points stays short', async () => {
    const text = await encodePick(Array.from({ length: 4000 }, (_, i) => 1000 + i), 73107);
    assert.ok(text.length < 100, `${text.length} characters`);
});

test('a selection made on a map of another size is refused', async () => {
    const text = await encodePick([1, 2], 100);
    await assert.rejects(decodePick(text, 1000), /different version/);
});

test('map names keep their plus signs and other text is escaped', () => {
    assert.strictEqual(query([['mapid', 'A+B.txt'], ['search', 'a&b=c d']]), 'mapid=A+B.txt&search=a%26b%3Dc%20d');
});

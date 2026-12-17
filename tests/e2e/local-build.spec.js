// Building from FASTA files on this computer, whole or cut into fragments.
const fs = require('fs');
const path = require('path');
const zlib = require('zlib');
const { test, expect, fakeSequence } = require('./fixtures');

const fasta = (name, length = 2000) => `>${name} test\n${fakeSequence(name, length).match(/.{1,70}/g).join('\n')}\n`;

/** A folder with a sub-folder, a gzipped file, a two-record file and files to be ignored. */
function makeFolder(dir) {
    const root = path.join(dir, 'genomes');
    fs.mkdirSync(path.join(root, 'more'), { recursive: true });
    fs.writeFileSync(path.join(root, 'one.fasta'), fasta('one', 5500));
    fs.writeFileSync(path.join(root, 'two.fa'), fasta('two-a') + fasta('two-b'));
    fs.writeFileSync(path.join(root, 'more', 'three.fna.gz'), zlib.gzipSync(fasta('three')));
    fs.writeFileSync(path.join(root, 'notes.txt'), 'not a sequence');
    fs.writeFileSync(path.join(root, '.hidden.fasta'), 'junk');
    return root;
}

async function buildPage(page) {
    await page.goto('/index.html#build');
    await page.locator('#mode-build').check();
    await page.locator('#moresettings summary').click();
    await page.locator('#kmerslen').selectOption('6');
}

async function builtMap(page) {
    await page.locator('#buildmap').click();
    await expect(page.locator('#stepstatus')).toContainText('Show MoDMap');
    const href = await page.locator('#stepstatus a').getAttribute('href');
    const id = new URL(href, page.url()).searchParams.get('mapid');
    const map = JSON.parse(await page.evaluate((key) => localStorage.getItem(key), id));
    const column = (name) => map.points.map((p) => p[1][map.labels.indexOf(name)]);
    return { href, map, column };
}

test('a chosen folder, with one file split and an NCBI record split', async ({ page }, info) => {
    await buildPage(page);
    await page.locator('#folder0').setInputFiles(makeFolder(info.outputDir));
    await page.locator('#set0').fill('NC_1,NC_2');
    await expect(page.locator('.sequences li')).toHaveCount(5); // 2 accessions, 3 FASTA files
    await page.getByLabel('Split genomes/one.fasta').check();
    await page.getByLabel('Fragment size for genomes/one.fasta').fill('1000');
    await page.getByLabel('Split NC_2').check();
    await page.locator('#fragsize').fill('800');
    await page.locator('#leftover').selectOption('keep');

    const { href, map, column } = await builtMap(page);
    // NC_1; NC_2 in 800+800+400; one.fasta in 5x1000+500; two.fa as 2; three as 1.
    expect(map.points.length).toBe(1 + 3 + 6 + 2 + 1);
    expect(column('Length').map(Number)).toEqual([2000, 800, 800, 400, 2000, 1000, 1000, 1000, 1000, 1000, 500, 2000, 2000]);
    expect(column('Acc').slice(0, 5)).toEqual(['NC_1', 'NC_2', 'NC_2', 'NC_2', '']);
    expect(column('Source')).toContain('NC_2, bp 801-1,600');
    expect(column('Source')).toContain('genomes/one.fasta, bp 5,001-5,500');
    expect(column('Source')).toContain('genomes/more/three.fna.gz');
    expect(map.wikipediaImagesEnabled).toBe(false);
    for (const [coords] of map.points) expect(coords.every(Number.isFinite)).toBe(true);

    await page.goto(`/${href}`);
    await page.waitForFunction(() => window.modmaps);
    expect(await page.evaluate(() => window.modmaps.viewer.stats().points)).toBe(13);
});

test('a folder dropped on a group, split all, the last piece left out', async ({ page, context }, info) => {
    await buildPage(page);
    const root = makeFolder(info.outputDir);
    await page.locator('#drop0').scrollIntoViewIfNeeded();
    const box = await page.locator('#drop0').boundingBox();
    const cdp = await context.newCDPSession(page);
    const data = { items: [], files: [root], dragOperationsMask: 1 };
    for (const type of ['dragEnter', 'dragOver', 'drop']) {
        await cdp.send('Input.dispatchDragEvent', { type, x: box.x + 20, y: box.y + 10, data });
    }
    await expect(page.locator('.sequences li')).toHaveCount(3);
    await expect(page.locator('#drop0 [role="status"]')).toContainText('2 files that are not FASTA left out');
    await page.locator('#splitall0').check();
    await page.locator('#fragsize').fill('500');
    const { map } = await builtMap(page);
    expect(map.points.length).toBe(11 + 4 + 4 + 4);
});

test('two groups, several records joined; a bad file and a bad size are reported', async ({ page }) => {
    await buildPage(page);
    await page.locator('#addgroup').click();
    const file = (name, text) => ({ name, mimeType: 'text/plain', buffer: Buffer.from(text) });
    await page.locator('#files0').setInputFiles([file('j.fa', fasta('j1') + fasta('j2')), file('b.fa', fasta('b'))]);
    await page.locator('#files1').setInputFiles(['c', 'd', 'e'].map((n) => file(`${n}.fa`, fasta(n))));
    await page.locator('#records').selectOption('join');
    const { map, column } = await builtMap(page);
    expect(map.groups.map((g) => g.size)).toEqual([2, 3]);
    expect(column('Name')).toContain('j.fa (2 records joined)');
    expect(column('Length')).toContain('4000');

    await page.locator('#splitall1').check();
    await page.locator('#fragsize').fill('50');
    await page.locator('#buildmap').click();
    await expect(page.locator('#stepstatus')).toContainText('at least 100');

    await page.locator('#fragsize').fill('1000');
    await page.locator('#files1').setInputFiles(file('bad.fa', '<img src=x onerror=alert(1)>'));
    await page.locator('#buildmap').click();
    await expect(page.locator('#stepstatus')).toContainText('Could not read bad.fa: not a FASTA file');
});

const fs = require('fs');
const path = require('path');
const { test, expect, fakeSequence } = require('./fixtures');
const { read } = require('../helpers');

// Built maps are stored as JSON; use the app's own reader.
const parseMap = async (text) => (await import('../../src/core/mapFile.js')).parseMap(text);

// Coordinates the pre-rewrite code computed for the same faked input.
const BASELINE = path.join(__dirname, '..', 'baseline', 'build-sample1.json');

async function openTab(page, name) {
    await page.goto('/index.html');
    await page.locator('.tabs').getByRole('button', { name }).click();
}

const storedMap = (page) => page.evaluate(() => {
    const key = Object.keys(localStorage).find((k) => /^local\d+$/.test(k));
    return { key, text: localStorage.getItem(key) };
});

test('the map gallery opens a map', async ({ page }) => {
    await page.goto('/index.html');
    await page.getByLabel('Filter maps').fill('primates');
    await page.getByRole('link', { name: /Primates/ }).click();
    await expect(page).toHaveURL(/load\.html\?map=primates/);
    await page.waitForFunction(() => window.modmaps);
    expect(await page.evaluate(() => window.modmaps.map.size)).toBe(148);
});

test('compute a distance', async ({ page }) => {
    const kmers = (id) => {
        const sequence = fakeSequence(id);
        const set = new Set();
        for (let i = 0; i + 9 <= sequence.length; i++) set.add(sequence.slice(i, i + 9));
        return set;
    };
    const a = kmers('NC_012920');
    const b = kmers('NC_001643');
    const shared = [...a].filter((k) => b.has(k)).length;
    const expected = 1 - shared / (a.size + b.size - shared);

    await openTab(page, 'Distance');
    await page.locator('#aid1').click();
    await expect(page.locator('#aidinfo')).toContainText(`AID (k=9): ${expected.toFixed(5)}`);
});

test('build a map, store it and view it', async ({ page }) => {
    const sample = JSON.parse(read('maps/samplemaps/sample1.json'));
    const count = sample.groups.reduce((sum, g) => sum + g.accession_numbers.length, 0);

    await openTab(page, 'Build or extend');
    await page.locator('#mode-build').check();
    await page.locator('#dataset1').click();
    await page.locator('#getTaxa').selectOption('Yes (slow)');
    await page.getByRole('button', { name: 'Compute MoDMap' }).click();
    await expect(page.locator('#stepstatus')).toContainText('Show MoDMap');

    const { key, text } = await storedMap(page);
    const map = await parseMap(text);
    expect(map.groupSizes).toEqual(sample.groups.map((g) => g.accession_numbers.length));
    expect(map.points[0].labels[4]).toBe('Eukaryota; Fake');

    const baseline = JSON.parse(fs.readFileSync(BASELINE, 'utf8'));
    expect(map.points.length).toBe(baseline.length);
    for (let axis = 0; axis < 5; axis++) {
        // An axis may come out mirrored, which is the same map.
        const worst = (sign) => Math.max(...map.points.map((p, i) => Math.abs(p.coords[axis] - sign * baseline[i][axis])));
        // The made-up sequences are almost equally far apart, so eigenvalues nearly
        // coincide and the two solvers differ by rounding (about 1e-4 at most).
        expect(Math.min(worst(1), worst(-1)), `axis ${axis + 1}`).toBeLessThan(5e-4);
    }

    await page.goto(`/load.html?mapid=${key}`);
    await page.waitForFunction(() => window.modmaps);
    expect(await page.evaluate(() => window.modmaps.viewer.stats().points)).toBe(count);
});

test('extend a reference map with an uploaded FASTA file', async ({ page }) => {
    await openTab(page, 'Build or extend');
    await page.locator('#mode-extend').check();
    await page.locator('#extendmapid').selectOption('Animalia_mtDNA_OrderPrimates');
    await page.getByLabel('FASTA files').check();
    await page.locator('#fastafiles').setInputFiles({
        name: 'mine.fasta',
        mimeType: 'text/plain',
        buffer: Buffer.from(`>my own sequence\r\n${fakeSequence('mine').toLowerCase()}\r\n`),
    });
    await page.locator('#loadrefmap').click();
    await expect(page.locator('#nameset2')).toHaveValue('NEW_points');
    await page.locator('#kmerslen').selectOption('6'); // quicker than 9
    await page.getByRole('button', { name: 'Compute MoDMap' }).click();
    await expect(page.locator('#stepstatus')).toContainText('Show MoDMap');
    const map = await parseMap((await storedMap(page)).text);
    expect(map.groupSizes).toEqual([33, 115, 1]);
    expect(map.points.at(-1).labels.slice(1, 4)).toEqual(['fastaFile1', 'my own sequence', '2000']);
});

test('too few sequences gives a message', async ({ page }) => {
    await openTab(page, 'Build or extend');
    await page.locator('#mode-build').check();
    await page.locator('#numofsets').selectOption('2');
    // The first group is empty on purpose.
    await page.locator('#set1').fill('a,b');
    await page.getByRole('button', { name: 'Compute MoDMap' }).click();
    await expect(page.locator('#stepstatus')).toContainText('at least 5');
});

test('a running build can be stopped', async ({ page }) => {
    let requests = 0;
    // A slow NCBI, so that there is something to interrupt.
    await page.route(/eutils\.ncbi\.nlm\.nih\.gov/, async (route) => {
        requests++;
        await new Promise((resolve) => setTimeout(resolve, 300));
        const id = new URL(route.request().url()).searchParams.get('id');
        await route.fulfill({ headers: { 'Access-Control-Allow-Origin': '*' }, body: `>${id} fake\n${fakeSequence(id)}\n` })
            .catch(() => {}); // the page may have given up on it
    });
    await openTab(page, 'Build or extend');
    await page.locator('#mode-build').check();
    await page.locator('#dataset1').click();
    await page.locator('#buildmap').click();
    await expect(page.locator('#stepstatus')).toContainText('2 of 62');
    await expect(page.locator('#mode-extend')).toBeDisabled();
    await expect(page.locator('#set0')).toBeDisabled();
    await page.locator('#stopbuild').click();
    await expect(page.locator('#stepstatus')).toContainText('Stopped');
    await expect(page.locator('#buildmap')).toBeEnabled();
    await expect(page.locator('#mode-extend')).toBeEnabled();
    const asked = requests;
    await page.waitForTimeout(1500);
    expect(requests).toBe(asked);
    expect(await page.evaluate(() => Object.keys(localStorage).filter((k) => /^local\d+$/.test(k)))).toEqual([]);
});

test('a large build says how long it will take', async ({ page }) => {
    await openTab(page, 'Build or extend');
    await page.locator('#mode-build').check();
    await page.locator('#numofsets').selectOption('1');
    await page.locator('#set0').fill(Array.from({ length: 2500 }, (_, i) => `X${i}`).join(','));
    await expect(page.locator('.note')).toContainText('takes about 30 minutes');
    // No limit: it only says what it will cost.
    await page.locator('#set0').fill(Array.from({ length: 12000 }, (_, i) => `X${i}`).join(','));
    await expect(page.locator('.note')).toContainText('GB of memory');
    await expect(page.locator('#buildmap')).toBeEnabled();
});

test('each tab has an address that survives a reload and the back button', async ({ page }) => {
    await openTab(page, 'Build or extend');
    await expect(page).toHaveURL(/index\.html#build$/);
    await page.reload();
    await expect(page.locator('#mode-build')).toBeVisible();
    await page.locator('.tabs').getByRole('button', { name: 'Distance' }).click();
    await expect(page).toHaveURL(/#distance$/);
    await page.goBack();
    await expect(page.locator('#mode-build')).toBeVisible();
    await page.locator('.tabs').getByRole('button', { name: 'Maps' }).click();
    await expect(page).toHaveURL(/index\.html$/);
    await page.goto('/index.html#distance');
    await expect(page.locator('#seq0')).toBeVisible();
});

test('the 2026 maps are listed in their sections, and their links work', async ({ page }) => {
    await page.goto('/index.html');
    await expect(page.locator('.map-card .year.new')).toHaveCount(21);
    await page.getByRole('link', { name: /^Vertebrata, updated 2026/ }).click();
    await page.waitForFunction(() => window.modmaps);
});

test('"Haplogrep 3.3.2" on a card has a tooltip naming PhyloTree 17', async ({ page }) => {
    await page.goto('/index.html');
    const tips = page.locator('.map-card abbr.tip');
    await expect(tips.first()).toHaveAttribute('title', /PhyloTree 17, forensic update 1\.3/);
    expect(await tips.count()).toBeGreaterThanOrEqual(3);
});

test('the other layouts of four 2016 maps are listed only with ?dev=true, in lines of four, with a score table', async ({ page }) => {
    await page.goto('/index.html');
    await expect(page.locator('.map-card .year.new')).toHaveCount(21);
    await expect(page.getByRole('link', { name: /layout/ })).toHaveCount(0);
    await expect(page.locator('.scores')).toHaveCount(0);
    await page.goto('/index.html?dev=true');
    await expect(page.locator('.map-card .year.new')).toHaveCount(46);
    for (const method of ['t-SNE', 'SMACOF', 'UMAP', 'Sammon', 'Hyperbolic']) {
        await expect(page.locator('#experimental .map-card', { hasText: `${method} layout` })).toHaveCount(4);
    }
    // PaCMAP has the four, and one human map: on a line of its own after the score table, last in the section.
    await expect(page.locator('#experimental .map-card', { hasText: 'PaCMAP layout' })).toHaveCount(5);
    await expect(page.locator('#experimental .cards.four')).toHaveCount(6);
    await expect(page.locator('#experimental .scores tbody tr')).toHaveCount(7);
    await expect(page.locator('#experimental .scores ~ .cards .map-card')).toHaveCount(1);
    await expect(page.locator('#experimental .scores ~ .cards .map-card', { hasText: 'African, L0 to L6, PaCMAP layout' })).toHaveCount(1);
    await page.getByRole('link', { name: /^Primates 2016, Hyperbolic layout/ }).click();
    await page.waitForFunction(() => window.modmaps);
});

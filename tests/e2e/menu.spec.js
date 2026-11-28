const fs = require('fs');
const path = require('path');
const { test, expect, fakeSequence } = require('./fixtures');
const { read } = require('../helpers');

const BASELINE = path.join(__dirname, '..', 'baseline', 'build-sample1.json');

async function openTab(page, name) {
    await page.goto('/index.html');
    await page.locator('#guide-tabs').getByRole('link', { name }).click();
}

const storedMap = (page) => page.evaluate(() => {
    const key = Object.keys(localStorage).find((k) => k.startsWith('local'));
    return { key, text: localStorage.getItem(key) };
});

test('explore tab previews a map and links to the viewer', async ({ page }) => {
    await openTab(page, 'Explore a Map');
    await page.getByRole('link', { name: /Kingdoms/ }).click();
    await page.getByRole('link', { name: 'Animalia_mtDNA_OrderPrimates.txt' }).click();
    await expect(page.locator('#filecontent')).toContainText('148 sequences');
    await expect(page.locator('#filecontent a')).toHaveAttribute('href', 'load.html?mapid=Animalia_mtDNA_OrderPrimates.txt');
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

    await openTab(page, 'Compute a distance');
    await page.locator('#aid1').click();
    await expect(page.locator('#aidinfo')).toContainText(`AID (k=9): ${expected.toFixed(5)}`);
});

// Records the coordinates today's code computes for a fixed (faked) input.
// To record again on purpose: UPDATE_BASELINE=1 npm run test:e2e
test('build a map, store it and view it', async ({ page }) => {
    const sample = JSON.parse(read('maps/samplemaps/sample1.json'));
    const count = sample.groups.reduce((sum, g) => sum + g.accession_numbers.length, 0);

    await openTab(page, 'Build or Extend a Map');
    await page.locator('#buildmapmenuheader').check();
    await page.locator('#dataset1').click();
    await page.getByRole('button', { name: 'Compute MoDMap' }).click();
    await expect(page.locator('#stepstatus')).toContainText('Show MoDMap');

    const { key, text } = await storedMap(page);
    const lines = text.split('\n');
    expect(lines[0].split(',').map(Number)).toEqual(sample.groups.map((g) => g.accession_numbers.length));
    const labels = lines[3].split(',').length;
    const points = Array.from({ length: count }, (_, i) =>
        lines.slice(7 + i * (5 + labels), 7 + i * (5 + labels) + 5).map(Number));

    if (process.env.UPDATE_BASELINE) {
        fs.mkdirSync(path.dirname(BASELINE), { recursive: true });
        fs.writeFileSync(BASELINE, JSON.stringify(points) + '\n');
    }
    const baseline = JSON.parse(fs.readFileSync(BASELINE, 'utf8'));
    expect(points.length).toBe(baseline.length);
    for (let axis = 0; axis < 5; axis++) {
        // An axis may come out mirrored, which is the same map.
        const worst = (sign) => Math.max(...points.map((p, i) => Math.abs(p[axis] - sign * baseline[i][axis])));
        expect(Math.min(worst(1), worst(-1)), `axis ${axis + 1}`).toBeLessThan(1e-6);
    }

    await page.goto(`/load.html?mapid=${key}`);
    await page.waitForSelector('canvas');
    expect(await page.evaluate(() => offsets.length)).toBe(count);
});

test('extend a reference map with one sequence', async ({ page }) => {
    await openTab(page, 'Build or Extend a Map');
    await page.locator('#extendmapmenuheader').check();
    await page.locator('#extendmapid').selectOption('Animalia_mtDNA_OrderPrimates');
    await page.locator('#extrancbi').fill('NC_999999');
    await page.locator('#loadrefmap').click();
    await expect(page.locator('#nameset2')).toHaveValue('NEW_points');
    // Quicker than the default 9. Much lower and these sequences would all look
    // identical, which MDS cannot handle (queue step 25).
    await page.locator('#kmerslen').selectOption('6');
    await page.getByRole('button', { name: 'Compute MoDMap' }).click();
    await expect(page.locator('#stepstatus')).toContainText('Show MoDMap');
    expect((await storedMap(page)).text.split('\n')[0]).toBe('33,115,1');
});

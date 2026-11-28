const { test, expect } = require('./fixtures');
const { read, publishedMaps, parseMap } = require('../helpers');

const PRIMATES = 'Animalia_mtDNA_OrderPrimates.txt';
// Known bugs: expected to fail until fixed, then the marker must be removed.
const KNOWN_BAD = { 'Vir4_subsetOf_Vir3.txt': 'queue step 17' };

async function open(page, query) {
    await page.goto(`/load.html?${query}`);
    await page.waitForSelector('canvas');
    await expect(page.locator('#tosearch')).toBeVisible();
}

const drawn = (page) => page.evaluate(() => ({
    points: offsets.length,
    labelled: globalPointsLabels.length,
    vertices: renderer.info.render.vertices,
}));

async function selectBySearch(page, accession) {
    await page.locator('#tosearch').fill('');
    await page.locator('#tosearch').pressSequentially(accession);
    // The radio is removed from the page as soon as it is clicked.
    await page.locator('input[name="pointFoundFromSearch"]').first().click();
}

for (const name of publishedMaps()) {
    test(`draws every point of ${name}`, async ({ page }) => {
        test.fail(!!KNOWN_BAD[name], KNOWN_BAD[name]);
        const expected = parseMap(read(`maps/${name}`)).points.length;
        await open(page, `mapid=${name}`);
        const result = await drawn(page);
        expect(result.labelled).toBe(expected);
        expect(result.points).toBe(expected);
        await expect.poll(async () => (await drawn(page)).vertices).toBeGreaterThan(0);
    });
}

test('search finds a point and shows its details', async ({ page }) => {
    await open(page, `mapid=${PRIMATES}`);
    await selectBySearch(page, 'NC_002765');
    await expect(page.locator('#searchstatus')).toContainText('selected and highlighted');
    await expect(page.locator('#pointInfoDiv')).toContainText('NC_002765.1');
    await expect(page.locator('#pointInfoDiv')).toContainText('slow loris');
});

test('search reports short and unmatched input', async ({ page }) => {
    await open(page, `mapid=${PRIMATES}`);
    await page.locator('#tosearch').pressSequentially('abc');
    await expect(page.locator('#searchstatus')).toContainText('1 more character');
    await page.locator('#tosearch').pressSequentially('zzz');
    await expect(page.locator('#searchstatus')).toContainText('Nothing matches');
});

test('distance panel shows the published distance', async ({ page }) => {
    await open(page, `mapid=${PRIMATES}`);
    const map = parseMap(read(`maps/${PRIMATES}`));
    const [first, second] = map.points.filter((p) => Number(p.labels[0]) >= 1 && Number(p.labels[0]) <= 100);
    const [low, high] = [Number(first.labels[0]), Number(second.labels[0])].sort((a, b) => a - b);
    const block = read('dists/primates/dSubMat_1_100_1_100.txt').trim().split('\n');

    await page.getByRole('row', { name: 'Show distances:' }).getByRole('checkbox').check();
    await selectBySearch(page, first.labels[1]);
    await page.locator('#distPointsDiv input[onclick*="from"]').click();
    await selectBySearch(page, second.labels[1]);
    await page.locator('#distPointsDiv input[onclick*="to"]').click();
    await expect(page.locator('#outputDist')).toHaveValue(block[100 * (low - 1) + high - 1].trim());
});

test('redraw with another dimension keeps all points', async ({ page }) => {
    await open(page, `mapid=${PRIMATES}`);
    const before = await page.evaluate(() => offsets[0].x);
    await page.locator('#dim1').selectOption('4');
    await page.getByRole('button', { name: 'Re-Draw!' }).click();
    await page.waitForURL(/dim1=4/);
    await page.waitForSelector('canvas');
    expect((await drawn(page)).points).toBe(148);
    expect(await page.evaluate(() => offsets[0].x)).not.toBe(before);
});

test('a link with view parameters still works', async ({ page }) => {
    await open(page, `mapid=${PRIMATES}&dim1=1&dim2=2&dim3=3&radius=0.05&cameraX=0&cameraY=0&cameraZ=12`
        + '&meshesRotX=0.2&meshesRotY=0.3&autonavigate=true&highlightcolor=28EE2F&search=NC_002765');
    await expect(page.locator('#radius')).toHaveValue('0.05');
    await expect(page.locator('#tosearch')).toHaveValue('NC_002765');
});

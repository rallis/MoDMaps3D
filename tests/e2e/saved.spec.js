// A build saved as a zip is made again without asking NCBI.
const { test, expect } = require('./fixtures');

test('sequences downloaded after a build are loaded and built again offline', async ({ page }, info) => {
    await page.goto('/index.html#build');
    await page.locator('#mode-build').check();
    await page.locator('#set0').fill('NC_1,NC_2,NC_3,NC_4,NC_5');
    await page.locator('#buildmap').click();
    await expect(page.locator('#stepstatus')).toContainText('Show MoDMap');
    const [download] = await Promise.all([page.waitForEvent('download'), page.locator('#savezip').click()]);
    const zip = info.outputPath('saved.zip');
    await download.saveAs(zip);

    await page.reload();
    const asked = [];
    page.on('request', (r) => r.url().includes('ncbi.nlm.nih.gov') && asked.push(r.url()));
    await page.locator('#loadzip').setInputFiles(zip);
    await expect(page.locator('#alreadyhere')).toContainText('5 already here');
    await page.locator('#buildmap').click();
    await expect(page.locator('#stepstatus')).toContainText('Show MoDMap');
    expect(asked).toEqual([]);
});

test('a map downloaded after a build is opened again; a broken file is refused', async ({ page }, info) => {
    await page.goto('/index.html#build');
    await page.locator('#set0').fill('NC_1,NC_2,NC_3,NC_4,NC_5');
    await page.locator('#buildmap').click();
    await expect(page.locator('#stepstatus')).toContainText('Show MoDMap');
    const [download] = await Promise.all([page.waitForEvent('download'), page.locator('#savemap').click()]);
    const file = info.outputPath('map.json');
    await download.saveAs(file);

    await page.locator('#mode-visualize').check();
    await page.locator('#mapfile').setInputFiles({ name: 'bad.json', mimeType: 'application/json', buffer: Buffer.from('{"format":') });
    await expect(page.locator('#stepstatus')).toContainText('not valid JSON');
    await page.locator('#mapfile').setInputFiles(file);
    await expect(page.locator('#openedmap')).toContainText('5 points');
    await page.goto(`/${await page.locator('#openedmap a').getAttribute('href')}`);
    await page.waitForFunction(() => window.modmaps);
    expect(await page.evaluate(() => window.modmaps.viewer.stats().points)).toBe(5);
});

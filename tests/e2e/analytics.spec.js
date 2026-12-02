const { test, expect } = require('./fixtures');

// Analytics is blocked in tests, so the page's own gtag only fills dataLayer.
const events = (page) => page.evaluate(() => (window.dataLayer ?? [])
    .filter((entry) => entry[0] === 'event')
    .map((entry) => [entry[1], { ...entry[2] }]));

test('homepage tabs are counted as page views', async ({ page }) => {
    await page.goto('/index.html');
    await page.getByRole('button', { name: 'Distance' }).click();
    await expect.poll(async () => (await events(page)).length).toBe(1);
    const [name, details] = (await events(page))[0];
    expect(name).toBe('page_view');
    expect(details.page_location).toMatch(/index\.html#distance$/);
    expect(details.page_title).toBe('MoDMaps3D - Distance');
});

test('sharing a view is counted, without what is in it', async ({ page, context }) => {
    await context.grantPermissions(['clipboard-read', 'clipboard-write']);
    await page.goto('/load.html?map=primates&search=lemur');
    await page.waitForFunction(() => window.modmaps);
    await page.getByRole('button', { name: 'Share' }).click();
    await expect.poll(async () => await events(page)).toEqual([['view_shared', {}]]);
});

test('building from a selection is counted with its size only', async ({ page }) => {
    await page.goto('/load.html?map=primates');
    await page.waitForFunction(() => window.modmaps);
    await page.locator('#tosearch').fill('lemur');
    await page.getByRole('button', { name: 'Build a map from these' }).click();
    await page.locator('#startBuild').click();
    await expect(page.locator('#openBuilt')).toBeVisible({ timeout: 60000 });
    const [[name, details]] = await events(page);
    expect(name).toBe('map_built');
    expect(Object.keys(details).sort()).toEqual(['built_from', 'points']);
    expect(details.built_from).toBe('selection');
});

const { test, expect } = require('./fixtures');

test('a human map measures distances and builds from a selection', async ({ page }) => {
    // Human maps have measuring switched off for now; switch it on for this one.
    await page.route(/maps\/json\/haplogroups-african-2016-1954\.json/, async (route) => {
        const response = await route.fetch();
        const body = (await response.text()).replace(/("distMatrixAvailable": ?)false/, '$1true');
        await route.fulfill({ response, body });
    });
    await page.goto('/load.html?map=haplogroups-african&hulls=0');
    await page.waitForFunction(() => window.modmaps);
    const [first, second] = await page.evaluate(() => [0, 1].map((i) => window.modmaps.map.label(i, 'Acc')));
    const choose = async (accession) => {
        await page.locator('#tosearch').fill(accession);
        await page.locator('.hit').first().click();
    };
    await choose(first);
    await page.locator('#addFrom').click();
    await choose(second);
    await page.locator('#addTo').click();
    await expect(page.locator('#outputDist')).toHaveValue(/^0\.\d{7}$/);

    await page.goto('/load.html?map=haplogroups-african&hulls=0');
    await page.waitForFunction(() => window.modmaps);
    await page.locator('#tosearch').fill('L5');
    await page.getByRole('button', { name: /Build a map from these/ }).click();
    await page.locator('#startBuild').click();
    await page.locator('#openBuilt').click();
    await page.waitForFunction(() => /mapid=sel-/.test(window.location.search) && window.modmaps);
    expect(await page.evaluate(() => window.modmaps.map.size)).toBeGreaterThan(4);
    await expect(page).toHaveURL(/from=haplogroups-african/);
});

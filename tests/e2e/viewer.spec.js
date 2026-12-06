const { test, expect } = require('./fixtures');
const { read, publishedMaps, publishedMap } = require('../helpers');

const PRIMATES = 'Animalia_mtDNA_OrderPrimates.txt';

async function open(page, query) {
    await page.goto(`/load.html?${query}`);
    await page.waitForFunction(() => window.modmaps);
}

const drawn = (page) => page.evaluate(() => ({
    ...window.modmaps.viewer.stats(),
    loaded: window.modmaps.map.size,
}));

async function selectBySearch(page, accession) {
    await page.locator('#tosearch').fill(accession);
    await page.locator('.hit').first().click();
}

for (const name of publishedMaps()) {
    test(`draws every point of ${name}`, async ({ page }) => {
        const expected = (await publishedMap(name)).size;
        await open(page, `mapid=${name}`);
        await expect.poll(async () => (await drawn(page)).triangles).toBeGreaterThan(0);
        const result = await drawn(page);
        expect(result.loaded).toBe(expected);
        expect(result.points).toBe(expected);
    });
}

test('search finds a point and shows its details', async ({ page }) => {
    await open(page, `mapid=${PRIMATES}`);
    await selectBySearch(page, 'NC_002765');
    await expect(page.locator('#pointInfoDiv')).toContainText('NC_002765.1');
    await expect(page.locator('#pointInfoDiv')).toContainText('slow loris');
});

test('a point chosen from the search results is shown with rings for a few seconds, and Esc removes them', async ({ page }) => {
    await open(page, `mapid=${PRIMATES}`);
    await expect(page.locator('.locator')).toHaveCount(0);
    await selectBySearch(page, 'NC_002765');
    await expect(page.locator('.locator')).toHaveCount(1);
    const at = await page.locator('.locator').evaluate((el) => el.style.transform);
    expect(at).toMatch(/translate\(/);
    await page.keyboard.press('Escape');
    await expect(page.locator('.locator')).toHaveCount(0);
    await selectBySearch(page, 'NC_002765');
    await expect(page.locator('.locator')).toHaveCount(1);
    await expect(page.locator('.locator')).toHaveCount(0, { timeout: 6000 });
});

test('a single result picked from several gets rings; a new search removes them', async ({ page }) => {
    await open(page, `mapid=${PRIMATES}`);
    await page.locator('#tosearch').fill('lemur');
    await page.locator('.hit').first().click();
    await expect(page.locator('.locator')).toHaveCount(1);
    await page.locator('#tosearch').fill('lorise');
    await expect(page.locator('.locator')).toHaveCount(0);
    await selectBySearch(page, 'NC_002765');
    await expect(page.locator('.locator')).toHaveCount(1);
    await page.locator('#tosearch').fill('lemur');
    await expect(page.locator('.locator')).toHaveCount(0);
});

test('search reports short, unmatched and unusual input', async ({ page }) => {
    await open(page, `mapid=${PRIMATES}`);
    await page.locator('#tosearch').fill('a');
    await expect(page.locator('#searchstatus')).toContainText('one more character');
    await page.locator('#tosearch').fill('((((');
    await expect(page.locator('#searchstatus')).toContainText('Nothing matches');
});

test('clicking a point selects it', async ({ page }) => {
    await open(page, `mapid=${PRIMATES}`);
    // Where the first point is on screen.
    const at = await page.evaluate(() => {
        const { viewer } = window.modmaps;
        viewer.camera.updateMatrixWorld();
        const p = viewer.positions[0].clone().project(viewer.camera);
        return { x: ((p.x + 1) / 2) * window.innerWidth, y: ((1 - p.y) / 2) * window.innerHeight };
    });
    await page.mouse.click(at.x, at.y);
    await expect(page.locator('#pointInfoDiv')).toContainText('NCBI');
});

test('hovering shows a point, and a click keeps it', async ({ page }) => {
    await open(page, 'map=primates');
    const at = (i) => page.evaluate((index) => {
        const { viewer } = window.modmaps;
        viewer.camera.updateMatrixWorld();
        const p = viewer.positions[index].clone().project(viewer.camera);
        return { x: ((p.x + 1) / 2) * window.innerWidth, y: ((1 - p.y) / 2) * window.innerHeight };
    }, i);
    const first = await at(0);
    await page.mouse.move(first.x, first.y);
    await expect(page.locator('#pointInfoDiv')).toBeVisible();
    await expect(page.locator('#escHint')).toContainText('Esc');
    await page.mouse.click(first.x, first.y);
    const kept = await page.locator('#pointInfoDiv h2').innerText();
    const other = await at(147);
    await page.mouse.move(other.x, other.y);
    await page.waitForTimeout(300);
    await expect(page.locator('#pointInfoDiv h2')).toHaveText(kept);
});

test('the Esc hint shows until it is closed', async ({ page }) => {
    await open(page, 'map=primates');
    await selectBySearch(page, 'NC_002765');
    await expect(page.locator('#escHint')).toBeVisible();
    await page.locator('#tosearch').blur();
    await page.keyboard.press('Escape');
    await expect(page.locator('#pointInfoDiv')).toHaveCount(0);
    // Deselecting is not dismissing: it comes back with the next selection.
    await selectBySearch(page, 'NC_002765');
    await expect(page.locator('#escHint')).toBeVisible();
    await page.locator('#escHint button').click();
    await expect(page.locator('#escHint')).toHaveCount(0);
    await page.reload();
    await page.waitForFunction(() => window.modmaps);
    await selectBySearch(page, 'NC_002765');
    await expect(page.locator('#pointInfoDiv')).toBeVisible();
    await expect(page.locator('#escHint')).toHaveCount(0);
});

test('a selected point shows a photo of its species', async ({ page }) => {
    await page.route(/en\.wikipedia\.org/, (route) => route.fulfill({
        headers: { 'Access-Control-Allow-Origin': '*' },
        json: {
            type: 'standard',
            title: 'Slow loris',
            thumbnail: { source: 'https://thumb.wikimedia.org/loris.jpg' },
            content_urls: { desktop: { page: 'https://en.wikipedia.org/wiki/Slow_loris' } },
        },
    }));
    // The picture itself, held back so that the spinner can be seen.
    let release;
    const held = new Promise((resolve) => (release = resolve));
    await page.route(/thumb\.wikimedia\.org/, async (route) => {
        await held;
        await route.fulfill({
            contentType: 'image/svg+xml',
            body: '<svg xmlns="http://www.w3.org/2000/svg" width="4" height="4"/>',
        });
    });
    await open(page, 'map=primates');
    await selectBySearch(page, 'NC_002765');
    await expect(page.locator('#speciesPhoto .spinner')).toBeVisible();
    release();
    await expect(page.locator('#speciesPhoto')).toHaveAttribute('data-status', 'ready');
    await expect(page.locator('#speciesPhoto')).toContainText('Slow loris');
    await expect(page.locator('#speciesPhoto img')).toHaveAttribute('src', 'https://thumb.wikimedia.org/loris.jpg');
});

test('without a photo the frame says so, and photos can be switched off', async ({ page }) => {
    await open(page, 'map=primates'); // the shared setup answers 404
    await selectBySearch(page, 'NC_002765');
    await expect(page.locator('#speciesPhoto')).toHaveAttribute('data-status', 'none');
    await expect(page.locator('#speciesPhoto')).toContainText('No photo available');
    await page.getByRole('button', { name: 'Settings', exact: true }).click();
    await page.getByLabel('Species photos').uncheck();
    await expect(page.locator('#speciesPhoto')).toHaveCount(0);
    await page.reload();
    await page.waitForFunction(() => window.modmaps);
    await selectBySearch(page, 'NC_002765');
    await expect(page.locator('#pointInfoDiv')).toBeVisible();
    await expect(page.locator('#speciesPhoto')).toHaveCount(0);
});

test('a taxonomy name selects the points that share it', async ({ page }) => {
    await open(page, 'map=primates');
    await selectBySearch(page, 'NC_002765');
    await page.locator('.term', { hasText: /^Strepsirrhini$/ }).click();
    await expect(page.locator('#selectionBar')).toContainText('33 selected');
    // The details stay, so the next level up can be tried at once.
    await page.locator('.term', { hasText: /^Primates$/ }).click();
    await expect(page.locator('#selectionBar')).toContainText('148 selected');
    await page.locator('.term', { hasText: /^Strepsirrhini$/ }).click({ modifiers: ['Alt'] });
    await expect(page.locator('#selectionBar')).toContainText('115 selected');
});

test('distance panel shows the published distance', async ({ page }) => {
    await open(page, `mapid=${PRIMATES}`);
    const map = await publishedMap(PRIMATES);
    const [first, second] = map.points.filter((p) => Number(p.labels[0]) >= 1 && Number(p.labels[0]) <= 100);
    const [low, high] = [Number(first.labels[0]), Number(second.labels[0])].sort((a, b) => a - b);
    const block = read('dists/primates/dSubMat_1_100_1_100.txt').trim().split('\n');

    await selectBySearch(page, first.labels[1]);
    await page.locator('#addFrom').click();
    await selectBySearch(page, second.labels[1]);
    await page.locator('#addTo').click();
    await expect(page.locator('#outputDist')).toHaveValue(block[100 * (low - 1) + high - 1].trim());
});

test('redraw with another dimension keeps all points', async ({ page }) => {
    await open(page, `mapid=${PRIMATES}`);
    const before = await page.evaluate(() => window.modmaps.viewer.positions[0].x);
    await page.locator('#dim1').selectOption('4');
    await expect(page).toHaveURL(/dim1=4/);
    expect((await drawn(page)).points).toBe(148);
    expect(await page.evaluate(() => window.modmaps.viewer.positions[0].x)).not.toBe(before);
});

test('a link with view parameters still works', async ({ page }) => {
    await open(page, `mapid=${PRIMATES}&dim1=1&dim2=2&dim3=3&radius=0.05&cameraX=0&cameraY=0&cameraZ=12`
        + '&meshesRotX=0.2&meshesRotY=0.3&autonavigate=true&highlightcolor=28EE2F&search=NC_002765');
    await expect(page.locator('#radius')).toHaveValue('0.05');
    await expect(page.locator('#tosearch')).toHaveValue('NC_002765');
    await expect.poll(() => page.evaluate(() => window.modmaps.viewer.getView().cameraZ)).toBeCloseTo(12, 5);
});

test('the address brings back the point, the group, the hulls and the settings', async ({ page }) => {
    await open(page, 'map=primates');
    await selectBySearch(page, 'NC_002765');
    await page.locator('.term', { hasText: /^Strepsirrhini$/ }).click();
    await selectBySearch(page, 'NC_002765');
    await page.getByLabel('Link nearest groups (centres)').uncheck();
    await expect(page).toHaveURL(/term=Taxonomy%3AStrepsirrhini/);
    await expect(page).toHaveURL(/point=\d+/);
    await expect(page).toHaveURL(/links=0/);

    await page.reload();
    await page.waitForFunction(() => window.modmaps);
    await expect(page.locator('#selectionBar')).toContainText('33 selected');
    await expect(page.locator('#pointInfoDiv')).toContainText('NC_002765.1');
    await expect(page.locator('#hullCard')).toBeVisible();
    await expect.poll(() => page.evaluate(() => window.modmaps.viewer.hullCount)).toBeGreaterThan(0);
    await expect(page).toHaveURL(/term=.*point=\d+.*links=0/);
});

test('a drawn selection, the camera and the colour travel in the address', async ({ page }) => {
    await open(page, 'map=primates&highlightcolor=28ee2f&hover=0&photos=0&theme=dark');
    await expect(page.locator('html')).toHaveAttribute('data-theme', 'dark');
    await page.locator('#tosearch').fill('lemur');
    await page.getByRole('button', { name: /Select (all|these)/ }).click();
    await page.evaluate(() => window.modmaps.viewer.zoom(-3));
    await expect(page).toHaveURL(/cameraZ=12/);
    await expect(page).toHaveURL(/pick=[\w-]+/);
    await expect(page).toHaveURL(/highlightcolor=28ee2f.*hover=0.*photos=0.*theme=dark/);
    const bar = await page.locator('#selectionBar strong, #selectionBar').first().innerText();

    await page.reload();
    await page.waitForFunction(() => window.modmaps);
    await expect(page.locator('#selectionBar')).toContainText(bar.match(/\d+ selected/)[0]);
    await expect.poll(() => page.evaluate(() => window.modmaps.viewer.getView().cameraZ)).toBeCloseTo(12, 2);
    // A theme or switch that came with a link is not kept for later visits.
    expect(await page.evaluate(() => [localStorage.getItem('theme'), localStorage.getItem('species-photos')]))
        .not.toContain('dark');
});

test('panels start open, and what is closed stays closed on the next map', async ({ page }) => {
    await open(page, 'map=primates');
    await expect(page.locator('.settings')).toBeVisible();
    await expect(page.locator('#pointHelp')).toBeVisible();
    await expect(page.locator('#hullCard')).toBeVisible();
    await page.getByRole('button', { name: 'Close settings' }).click();
    await page.getByRole('button', { name: 'Close point details' }).click();
    await page.getByRole('button', { name: 'Turn convex hulls off' }).click();
    await page.locator('.legend-toggle').click();

    await open(page, 'map=mammals');
    await expect(page.locator('.settings')).toBeHidden();
    await expect(page.locator('#pointHelp')).toHaveCount(0);
    await expect(page.locator('#hullCard')).toHaveCount(0);
    await expect(page.locator('.legend-toggle')).toHaveAttribute('aria-expanded', 'false');
    // A link can still ask for them, for this visit only.
    await open(page, 'map=primates&hulls=1&legend=1');
    await expect(page.locator('#hullCard')).toBeVisible();
    await expect(page.locator('.legend-toggle')).toHaveAttribute('aria-expanded', 'true');
    await open(page, 'map=primates');
    await expect(page.locator('#hullCard')).toHaveCount(0);
});

test('a link to a built map rebuilds it in another browser', async ({ page, context, browser }) => {
    await context.grantPermissions(['clipboard-read', 'clipboard-write']);
    await open(page, 'map=primates');
    await page.locator('#tosearch').fill('lemur');
    await page.getByRole('button', { name: /Build a map from these/ }).click();
    await page.locator('#startBuild').click();
    await page.locator('#openBuilt').click();
    await page.waitForFunction(() => window.modmaps);
    const built = () => ({
        id: new URLSearchParams(window.location.search).get('mapid'),
        points: window.modmaps.map.points.map((p) => [p.labels[1], ...p.coords]),
    });
    await expect(page).toHaveURL(/mapid=sel-.*from=primates-2016-148&of=148&rows=/);
    const here = await page.evaluate(built);
    await page.getByRole('button', { name: 'Share', exact: true }).click();
    await expect(page.getByRole('status').filter({ hasText: 'copied' })).toBeVisible();
    const link = await page.evaluate(() => navigator.clipboard.readText());
    expect(link).toMatch(/load\.html\?from=primates-2016-148&of=148&rows=[\w-]+/);
    expect(link).not.toContain('mapid=');

    // Someone else: nothing stored. Both the shared link and the address bar work.
    for (const address of [link, page.url()]) {
        const other = await browser.newContext();
        const theirs = await other.newPage();
        await theirs.route(/wikipedia|wikimedia/, (route) => route.fulfill({ status: 404, body: '' }));
        await theirs.goto(address);
        // The source map comes first; wait for the built one that replaces it.
        await theirs.waitForFunction((size) => /mapid=sel-/.test(window.location.search)
            && window.modmaps?.map.size === size, here.points.length);
        expect(await theirs.evaluate(built)).toEqual(here);
        await other.close();
    }
});

for (const [name, points] of [
    ['haplogroups-all-haplogrep-2026-73107', 73107], ['haplogroups-all-max2unknown-haplogrep-2026-66515', 66515],
    ['vertebrata-2026', 7745], ['viruses-2026', 8036]]) {
    test(`${name} draws all its points`, async ({ page }) => {
        await open(page, `map=${name}`);
        expect((await drawn(page)).points).toBe(points);
    });
}

test('hulls are on from the start, follow the taxonomy and can be turned off', async ({ page }) => {
    await open(page, 'map=primates');
    const shells = () => page.evaluate(() => window.modmaps.viewer.hullCount ?? 0);
    await expect(page.locator('#hullCard')).toContainText('Haplorrhini');
    expect(await shells()).toBe(2);
    await page.locator('#hullCard .hull-name', { hasText: 'Strepsirrhini' }).click();
    await expect(page.locator('#hullCard .crumbs')).toContainText('Strepsirrhini');
    await page.locator('#hullCard').getByRole('button', { name: /^Select / }).first().click();
    await expect(page.locator('#selectionBar')).toContainText('selected');
    await page.getByRole('button', { name: 'Turn convex hulls off' }).click();
    expect(await shells()).toBe(0);
    await expect(page).toHaveURL(/hulls=0/);
    await page.reload();
    await page.waitForFunction(() => window.modmaps);
    await expect(page.locator('#hullCard')).toHaveCount(0);
});

test('search results close on a click elsewhere and come back', async ({ page }) => {
    await open(page, 'map=primates');
    await page.locator('#tosearch').fill('lemur');
    await expect(page.locator('#searchstatus')).toBeVisible();
    await page.mouse.click(60, 400); // empty part of the map
    await expect(page.locator('#searchstatus')).toBeHidden();
    // The matches stay marked, also while hovering over a point.
    const marked = () => page.evaluate(() => window.modmaps.viewer.highlighted.length);
    const matches = await marked();
    expect(matches).toBeGreaterThan(1);
    const at = await page.evaluate(() => {
        const { viewer } = window.modmaps;
        viewer.camera.updateMatrixWorld();
        const p = viewer.positions[147].clone().project(viewer.camera);
        return { x: ((p.x + 1) / 2) * window.innerWidth, y: ((1 - p.y) / 2) * window.innerHeight };
    });
    await page.mouse.move(at.x, at.y);
    await expect(page.locator('#pointInfoDiv')).toBeVisible();
    expect(await marked()).toBeGreaterThanOrEqual(matches);
    await page.locator('#tosearch').click();
    await expect(page.locator('#searchstatus')).toBeVisible();
});

test('Esc clears the point and the selection; closing the panel keeps the selection', async ({ page }) => {
    await open(page, 'map=primates');
    const state = () => page.evaluate(() => ({
        marked: window.modmaps.viewer.highlighted.length, focus: window.modmaps.viewer.focusedIndex,
    }));
    await selectBySearch(page, 'NC_002765');
    await page.locator('.term', { hasText: /^Strepsirrhini$/ }).click();
    // The point looked at is marked apart from the 33 selected.
    expect((await state()).marked).toBe(33);
    expect((await state()).focus).toBeGreaterThanOrEqual(0);
    await page.getByRole('button', { name: 'Close', exact: true }).click();
    expect(await state()).toEqual({ marked: 33, focus: -1 });
    await page.keyboard.press('Escape');
    expect(await state()).toEqual({ marked: 0, focus: -1 });
    await expect(page.locator('#selectionBar')).toHaveCount(0);
    await expect(page.locator('#tosearch')).toHaveValue('');
});

test('the point panel keeps its layout whatever the length of the name', async ({ page }) => {
    await open(page, 'map=primates');
    const tops = () => page.evaluate(() => ['.details .links', '.details .fields', '#addFrom']
        .map((s) => Math.round(document.querySelector(s).getBoundingClientRect().top)));
    const rename = (i, name) => page.evaluate(([index, value]) => {
        window.modmaps.map.points[index].labels[2] = value;
    }, [i, name]);
    await rename(0, 'short');
    await rename(1, 'a very long name of a species '.repeat(8));
    await selectBySearch(page, await page.evaluate(() => window.modmaps.map.label(0, 'Acc')));
    const short = await tops();
    await expect(page.locator('.title-slot .more')).toHaveCount(0);
    await selectBySearch(page, await page.evaluate(() => window.modmaps.map.label(1, 'Acc')));
    await expect(page.locator('.title-slot .more')).toHaveText('… more');
    expect(await tops()).toEqual(short);
    await page.locator('.title-slot .more').click();
    expect((await tops())[0]).toBeGreaterThan(short[0]);
});

test('mouseover carries on after choosing a taxonomy group', async ({ page }) => {
    await open(page, 'map=primates');
    const at = (i) => page.evaluate((index) => {
        const { viewer } = window.modmaps;
        viewer.camera.updateMatrixWorld();
        const p = viewer.positions[index].clone().project(viewer.camera);
        return { x: ((p.x + 1) / 2) * window.innerWidth, y: ((1 - p.y) / 2) * window.innerHeight };
    }, i);
    const marked = () => page.evaluate(() => window.modmaps.viewer.highlighted.length);
    const title = page.locator('#pointInfoDiv h2');
    const first = await at(0);
    await page.mouse.click(first.x, first.y); // keeps this point
    await page.locator('.term', { hasText: /^Primates$/ }).click();
    const chosen = await marked();
    const before = await title.innerText();
    const other = await at(147);
    await page.mouse.move(other.x, other.y);
    await expect(title).not.toHaveText(before);
    expect(await marked()).toBe(chosen); // the group stays marked
    // Another name replaces the group.
    await page.mouse.click(other.x, other.y);
    await page.locator('.term', { hasText: /^(Haplorrhini|Strepsirrhini)$/ }).click();
    expect(await marked()).toBeLessThan(chosen);
});

test('the settings panel has its own close button', async ({ page }) => {
    await open(page, 'map=primates');
    await expect(page.locator('#radius')).toBeVisible();
    await page.getByRole('button', { name: 'Close settings' }).click();
    await expect(page.locator('#radius')).toBeHidden();
    await page.getByRole('button', { name: 'Settings', exact: true }).click();
    await expect(page.locator('#radius')).toBeVisible();
    // Opened by hand, it stays beside the details of a point.
    await selectBySearch(page, 'NC_002765');
    await expect(page.locator('#pointInfoDiv')).toBeVisible();
    await expect(page.locator('#radius')).toBeVisible();
});

test('a built map can be saved to the homepage, with its distances', async ({ page, request }) => {
    const fs = require('fs');
    const path = require('path');
    const saved = path.join(__dirname, '..', '..', 'maps', 'saved');
    const before = fs.existsSync(saved);
    test.skip(before, 'maps/saved exists: not touching maps you saved');
    try {
        // Another site's request is refused.
        const refused = await request.post('/__save-map', { data: { title: 'x', text: '{}' }, headers: { Origin: 'https://example.org' } });
        expect(refused.status()).toBe(403);

        await open(page, 'map=primates');
        await expect(page.locator('#saveToHome')).toHaveCount(0); // published maps are there already
        await page.locator('#tosearch').fill('lemur');
        await page.getByRole('button', { name: 'Build a map from these' }).click();
        await page.locator('#startBuild').click();
        await page.locator('#openBuilt').click();
        await page.waitForFunction(() => window.modmaps);
        await page.locator('#saveToHome').click();
        await page.locator('#saveName').fill('My lemurs!');
        await page.locator('#saveConfirm').click();
        await expect(page.locator('#saveDialog')).toContainText('maps/saved/my-lemurs.json');

        await page.goto('/index.html');
        await page.locator('#experimental').getByRole('link', { name: /My lemurs!/ }).click();
        await page.waitForFunction(() => window.modmaps);
        expect(await page.evaluate(() => window.modmaps.map.source.map)).toBe('primates-2016-148');
        await page.locator('#tosearch').fill('lemur');
        await page.locator('.hit').first().click();
        await expect(page.locator('#addFrom')).toBeVisible(); // still measurable
    } finally {
        if (!before) fs.rmSync(saved, { recursive: true, force: true });
    }
});

test('short names work and matching text is marked', async ({ page }) => {
    await open(page, 'map=primates');
    await page.locator('#tosearch').fill('loris');
    await expect(page.locator('#searchstatus mark').first()).toHaveText(/loris/i);
});

test('the theme choice is applied and remembered', async ({ page }) => {
    await open(page, 'map=primates');
    await page.getByRole('button', { name: 'dark theme' }).click();
    await expect(page.locator('html')).toHaveAttribute('data-theme', 'dark');
    await page.reload();
    await expect(page.locator('html')).toHaveAttribute('data-theme', 'dark');
});

test('draw a selection and build a map from it', async ({ page }) => {
    await open(page, 'map=primates');
    await page.getByRole('button', { name: 'Select', exact: true }).click();
    // An outline around the whole middle of the screen.
    const { width, height } = page.viewportSize();
    await page.mouse.move(width * 0.15, height * 0.15);
    await page.mouse.down();
    for (const [x, y] of [[0.85, 0.15], [0.85, 0.85], [0.15, 0.85], [0.15, 0.16]]) {
        await page.mouse.move(width * x, height * y, { steps: 5 });
    }
    await page.mouse.up();
    await expect(page.locator('#selectionBar')).toContainText('148 selected');
    await page.locator('#buildSelection').click();
    await expect(page.locator('#buildPanel')).toContainText('148 × 148');
    await page.locator('#startBuild').click();
    await page.locator('#openBuilt').click();
    await expect(page).toHaveURL(/mapid=sel-/);
    await page.waitForFunction(() => window.modmaps);
    expect((await drawn(page)).points).toBe(148);
    await expect(page.locator('.title')).toContainText('selection');
});

test('a built map can be measured and built from again', async ({ page }) => {
    await open(page, 'map=primates');
    await selectBySearch(page, 'NC_012920'); // a human
    // The haplorrhines: their rows do not start at 1, so wrong rows would show.
    await page.locator('.term', { hasText: /^Haplorrhini$/ }).click();
    await page.locator('#buildSelection').click();
    await page.locator('#startBuild').click();
    await page.locator('#openBuilt').click();
    await page.waitForFunction(() => window.modmaps);

    const map = await publishedMap(PRIMATES);
    const [first, second] = await page.evaluate(() => [0, 1].map((i) => window.modmaps.map.label(i, 'Acc')));
    const rowOf = (acc) => Number(map.points.find((p) => p.labels[1] === acc).labels[0]);
    const [low, high] = [rowOf(first), rowOf(second)].sort((a, b) => a - b);
    const column = Math.floor((high - 1) / 100) * 100 + 1;
    const name = `dists/primates/dSubMat_1_100_${column}_${column + 99}.txt`;
    expect(low).toBeLessThanOrEqual(100);
    const width = Math.min(100, 148 - column + 1);
    const expected = Number(read(name).trim().split('\n')[width * (low - 1) + high - column]);

    await selectBySearch(page, first);
    await page.locator('#addFrom').click();
    await selectBySearch(page, second);
    await page.locator('#addTo').click();
    await expect(page.locator('#outputDist')).toHaveValue(String(expected));

    // A part of the built map can be built too, still from the published distances.
    await page.locator('.term', { hasText: /^Catarrhini$/ }).click();
    await page.locator('#buildSelection').click();
    await expect(page.locator('#buildPanel')).toContainText('published distances');
    await page.locator('#startBuild').click();
    await page.locator('#openBuilt').click();
    await page.waitForFunction(() => window.modmaps);
    expect((await drawn(page)).points).toBeLessThan(115);
    expect(await page.evaluate(() => window.modmaps.map.source.map)).toBe('primates-2016-148');
});

test('a map built before the origin was recorded finds it again', async ({ page }) => {
    await open(page, 'map=primates');
    await page.locator('#tosearch').fill('lemur');
    await page.getByRole('button', { name: 'Build a map from these' }).click();
    await page.locator('#startBuild').click();
    await page.locator('#openBuilt').click();
    await page.waitForFunction(() => window.modmaps);
    // Make the stored map look like one from before.
    await page.evaluate(async () => {
        const id = new URLSearchParams(window.location.search).get('mapid');
        const db = await new Promise((resolve) => {
            const request = indexedDB.open('modmaps', 1);
            request.onsuccess = () => resolve(request.result);
        });
        const store = () => db.transaction('maps', 'readwrite').objectStore('maps');
        const done = (request) => new Promise((resolve) => (request.onsuccess = () => resolve(request.result)));
        const data = JSON.parse(await done(store().get(id)));
        delete data.source;
        await done(store().put(JSON.stringify(data), id));
    });
    await page.reload();
    await page.waitForFunction(() => window.modmaps);
    await page.locator('#tosearch').fill('lemur');
    await page.locator('.hit').first().click();
    await expect(page.locator('#addFrom')).toBeVisible();
});

test('search matches can be built into a map', async ({ page }) => {
    await open(page, 'map=primates');
    await page.locator('#tosearch').fill('lemur');
    await page.getByRole('button', { name: 'Build a map from these' }).click();
    await page.locator('#startBuild').click();
    await expect(page.locator('#openBuilt')).toBeVisible();
});

test('a map without a distance matrix says so', async ({ page }) => {
    // Every published map has distances now, so switch them off in the map's own flags.
    await page.route('**/maps/json/vertebrata-2026-7745.json', async (route) => {
        const body = await (await route.fetch()).text();
        await route.fulfill({ body: body.replace(/("distMatrixAvailable": ?)true/, '$1false') });
    });
    await open(page, 'map=vertebrata-2026');
    await page.locator('#tosearch').fill('Crocodylia');
    await page.getByRole('button', { name: 'Build a map from these' }).click();
    await expect(page.locator('#buildPanel')).toContainText('no published distance matrix');
    await expect(page.locator('#fromNcbi')).toBeVisible();
});

test('an address outside maps/ is refused', async ({ page }) => {
    await page.goto('/load.html?mapid=..%2Fpackage.json');
    await expect(page.locator('.viewer-error')).toContainText('not valid');
});

test('a map can switch off its distances and images', async ({ page }) => {
    await page.route('**/maps/json/primates-2016-148.json', async (route) => {
        const body = await (await route.fetch()).text();
        await route.fulfill({ body: body.replace(/("(?:cgrs|distMatrix)Available": ?)true/g, '$1false') });
    });
    await open(page, 'map=primates');
    await selectBySearch(page, 'NC_002765');
    await expect(page.locator('#pointInfoDiv')).toContainText('NC_002765.1');
    await expect(page.locator('#addFrom')).toHaveCount(0);
    await expect(page.locator('#pointInfoDiv')).not.toContainText('Chaos game');
});

test('Shift + ? shows every shortcut, and other keys wait while it is open', async ({ page }) => {
    await open(page, `mapid=${PRIMATES}`);
    const dialog = page.locator('#shortcutsDialog');
    const zoom = () => page.evaluate(() => window.modmaps.viewer.getView().cameraZ);
    await page.keyboard.press('Shift+?');
    await expect(dialog).toContainText('Zoom in and out');
    const before = await zoom();
    await page.keyboard.press('q');
    expect(await zoom()).toBe(before);
    await page.keyboard.press('Escape');
    await expect(dialog).toBeHidden();
    // In the search box it is an ordinary character.
    await page.locator('#tosearch').press('Shift+?');
    await expect(dialog).toBeHidden();
});

test('arrow keys rotate the map, with or without Ctrl, but not from the search box', async ({ page }) => {
    await open(page, `mapid=${PRIMATES}`);
    const turn = () => page.evaluate(() => window.modmaps.viewer.getView().meshesRotY);
    let before = await turn();
    expect(typeof before).toBe('number');
    await page.keyboard.press('ArrowRight');
    expect(await turn()).not.toBe(before);
    before = await turn();
    await page.keyboard.press('Control+ArrowRight');
    expect(await turn()).not.toBe(before);
    before = await turn();
    await page.locator('#tosearch').press('ArrowLeft');
    expect(await turn()).toBe(before);
});

test('Ctrl + Alt + S turns selecting on and off', async ({ page }) => {
    await open(page, `mapid=${PRIMATES}`);
    await page.keyboard.press('Control+Alt+KeyS');
    await expect(page.locator('#selectionBar')).toBeVisible();
    await page.keyboard.press('Control+Alt+KeyS');
    await expect(page.locator('#selectionBar')).toBeHidden();
});

test('keys still move the map after ticking a setting, and Settings opens while selecting', async ({ page }) => {
    await open(page, `mapid=${PRIMATES}`);
    const x = () => page.evaluate(() => window.modmaps.viewer.getView().cameraX);
    const settings = page.locator('.settings');
    if (!(await settings.isVisible())) await page.keyboard.press('Control+Alt+KeyM');
    await settings.getByRole('checkbox').first().click();
    const before = await x();
    await page.keyboard.press('a');
    expect(await x()).not.toBe(before);
    await page.keyboard.press('Control+Alt+KeyM');
    await expect(settings).toBeHidden();
    await page.keyboard.press('Control+Alt+KeyS');
    await page.keyboard.press('Control+Alt+KeyM');
    await expect(settings).toBeVisible();
});

test('two fingers move the map and pinch to zoom', async ({ browser, baseURL }) => {
    const context = await browser.newContext({ baseURL, hasTouch: true, viewport: { width: 800, height: 600 } });
    const page = await context.newPage();
    await open(page, `mapid=${PRIMATES}&hulls=0`);
    const touch = await context.newCDPSession(page);
    const fingers = (type, points) => touch.send('Input.dispatchTouchEvent', { type, touchPoints: points.map(([x, y], id) => ({ x, y, id })) });
    async function swipe(from, to) {
        await fingers('touchStart', from);
        for (let step = 1; step <= 10; step++) {
            await fingers('touchMove', from.map(([x, y], i) => [x + (to[i][0] - x) * step / 10, y + (to[i][1] - y) * step / 10]));
        }
        await fingers('touchEnd', []);
    }
    const view = () => page.evaluate(() => window.modmaps.viewer.getView());
    const start = await view();
    // Both fingers go right and down: the map follows, so the camera goes left and up, without turning.
    await swipe([[300, 300], [400, 300]], [[380, 360], [480, 360]]);
    const moved = await view();
    expect(moved.cameraX).toBeLessThan(start.cameraX);
    expect(moved.cameraY).toBeGreaterThan(start.cameraY);
    expect(Math.abs(moved.cameraZ - start.cameraZ)).toBeLessThan(0.5);
    expect(moved.meshesRotY).toBe(start.meshesRotY);
    // Fingers apart: closer.
    await swipe([[350, 300], [450, 300]], [[250, 300], [550, 300]]);
    expect((await view()).cameraZ).toBeLessThan(moved.cameraZ);
    await context.close();
});

test('addresses of the retired 2016 site lead to the new one', async ({ page }) => {
    await page.goto(`/classic/load.html?mapid=${PRIMATES}`);
    await page.waitForFunction(() => window.modmaps);
    expect(new URL(page.url()).pathname).toBe('/load.html');
    expect(await page.evaluate(() => window.modmaps.map.size)).toBe(148);
    await page.goto('/classic/index.html');
    await expect(page).toHaveURL(/\/index\.html$/);
    await expect(page.getByRole('link', { name: /^Primates/ })).toBeVisible();
});

test('an old link is rewritten to the short form at once, keeping its settings, without reloading', async ({ page }) => {
    await open(page, `mapid=${PRIMATES}&cameraZ=9&hulls=0`);
    await expect(page).toHaveURL(/load\.html\?map=primates-2016-148&/);
    const query = new URL(page.url()).searchParams;
    expect(query.get('mapid')).toBeNull();
    expect(query.get('cameraZ')).toBe('9');
    expect(query.get('hulls')).toBe('0');
    expect(await page.evaluate(() => performance.getEntriesByType('navigation').length)).toBe(1);
    await page.reload();
    await page.waitForFunction(() => window.modmaps);
    expect(await page.evaluate(() => window.modmaps.viewer.getView().cameraZ)).toBe(9);
});

test('a former short name opens the map and is rewritten to its id', async ({ page }) => {
    await open(page, 'map=primates&hulls=0');
    await expect(page).toHaveURL(/load\.html\?map=primates-2016-148&hulls=0/);
});

test('a map can switch off species photos and the image search link', async ({ page }) => {
    await page.route(/maps\/json\/primates-2016-148\.json/, async (route) => {
        const response = await route.fetch();
        const body = (await response.text())
            .replace('"wikipediaImagesEnabled":true', '"wikipediaImagesEnabled":false')
            .replace('"googleImagesEnabled":true', '"googleImagesEnabled":false');
        await route.fulfill({ response, body });
    });
    await open(page, 'map=primates-2016-148');
    await selectBySearch(page, 'NC_002765');
    await expect(page.getByRole('link', { name: /NCBI/ })).toBeVisible();
    await expect(page.locator('#speciesPhoto')).toHaveCount(0);
    await expect(page.getByRole('link', { name: /Images/ })).toHaveCount(0);
});

test('a click on a panel heading minimizes it where it is, and another restores it', async ({ page }) => {
    await page.setViewportSize({ width: 360, height: 640 });
    await open(page, 'map=primates');
    await page.getByRole('button', { name: 'Settings', exact: true }).click();
    const panel = page.locator('.settings');
    const before = await panel.boundingBox();
    await page.getByRole('button', { name: 'Minimize this panel' }).click();
    await expect(page.locator('#radius')).toBeHidden();
    const small = await panel.boundingBox();
    expect([small.x, small.y, small.width]).toEqual([before.x, before.y, before.width]);
    await page.getByRole('button', { name: 'Expand this panel' }).click();
    await expect(page.locator('#radius')).toBeVisible();
});

test('on a narrow screen a tap shows a name that is cut off, and another hides it', async ({ page }) => {
    await page.setViewportSize({ width: 360, height: 640 });
    await open(page, 'map=primates');
    const heading = page.locator('.title h1');
    const full = page.locator('.full-title');
    await heading.click();
    await expect(full).toHaveCount(0); // it fits, so there is nothing to show
    await heading.evaluate((el) => (el.textContent = 'A very long map name that cannot fit in two short lines of the bar'));
    const search = page.locator('.search');
    const before = await search.boundingBox();
    await heading.click();
    await expect(full).toBeVisible();
    expect(await search.boundingBox()).toEqual(before);
    await heading.click();
    await expect(full).toHaveCount(0);
    await heading.click();
    await page.mouse.click(180, 500);
    await expect(full).toHaveCount(0);
});

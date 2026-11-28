// Lets the page save a map into maps/saved/ while the site runs on this computer
// (the development server only; the published site has no such thing).
// maps/saved/ is ignored by git. To publish a map, move it to maps/custom/ and
// add its entry to maps/custom/index.json.
import { existsSync, mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { parseMapJson } from '../src/core/mapFile.js';

const LIMIT = 40e6;

const slugOf = (title) => title.toLowerCase().normalize('NFKD').replace(/[^a-z0-9]+/g, '-').replace(/^-+|-+$/g, '').slice(0, 60) || 'map';

/** Only the page itself may ask: another website open in the browser must not write files. */
function fromThisPage(request) {
    const host = request.headers.host ?? '';
    return /^(localhost|127\.0\.0\.1):\d+$/.test(host)
        && request.headers.origin === `http://${host}`
        && /^application\/json/.test(request.headers['content-type'] ?? '');
}

export function saveMap(root, { title, text }) {
    const name = String(title ?? '').replace(/[#\r\n]+/g, ' ').trim().slice(0, 100);
    if (!name) throw new Error('give the map a name');
    const map = parseMapJson(String(text));
    const problems = map.validate();
    if (problems.length) throw new Error(problems[0]);

    const folder = join(root, 'maps', 'saved');
    mkdirSync(folder, { recursive: true });
    const base = slugOf(name);
    const taken = (slug) => existsSync(join(folder, `${slug}.json`)) || existsSync(join(root, 'maps', 'custom', `${slug}.json`));
    let slug = base;
    for (let n = 2; taken(slug) || slug === 'index'; n++) slug = `${base}-${n}`;

    // The new name replaces the title in the map itself.
    const data = JSON.parse(String(text));
    data.title = name;
    data.caption = [name, ...data.caption.split('#').slice(1)].join('#');
    writeFileSync(join(folder, `${slug}.json`), `${JSON.stringify(data)}\n`);

    const list = join(folder, 'index.json');
    const index = existsSync(list) ? JSON.parse(readFileSync(list, 'utf8')) : [];
    index.push({
        slug,
        title: name,
        material: data.caption.split('#')[1] ?? '',
        points: map.size,
        from: map.source?.map ?? null,
        saved: new Date().toISOString().slice(0, 10),
    });
    writeFileSync(list, `${JSON.stringify(index, null, 1)}\n`);
    return { slug, file: `maps/saved/${slug}.json` };
}

export default function saveMapPlugin() {
    return {
        name: 'save-map',
        apply: 'serve',
        configureServer(server) {
            server.middlewares.use('/__save-map', (request, response) => {
                const reply = (status, body) => {
                    response.statusCode = status;
                    response.setHeader('Content-Type', 'application/json');
                    response.end(JSON.stringify(body));
                };
                if (request.method !== 'POST' || !fromThisPage(request)) return reply(403, { error: 'not allowed' });
                const parts = [];
                let size = 0;
                request.on('data', (part) => {
                    size += part.length;
                    if (size <= LIMIT) parts.push(part);
                });
                request.on('end', () => {
                    if (size > LIMIT) return reply(413, { error: 'the map is too large to save' });
                    try {
                        reply(200, saveMap(server.config.root, JSON.parse(Buffer.concat(parts).toString('utf8'))));
                    } catch (error) {
                        reply(400, { error: error.message });
                    }
                });
            });
        },
    };
}

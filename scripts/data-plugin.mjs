// The development server's root is pages/, so the data the pages fetch is served
// from the repository root here. The published site needs none of this.
import { createReadStream, statSync } from 'node:fs';
import { extname, resolve, sep } from 'node:path';

const SERVED = /^\/(maps|dists|fcgrs|img|classic)\/|^\/extra\/(maps\.json|mds\.py|mds\.nb)$/;
const TYPES = {
    '.html': 'text/html; charset=utf-8', '.js': 'text/javascript', '.css': 'text/css', '.json': 'application/json',
    '.txt': 'text/plain; charset=utf-8', '.png': 'image/png', '.gif': 'image/gif', '.jpg': 'image/jpeg',
};

export default function dataPlugin(root) {
    return {
        name: 'repository-data',
        apply: 'serve',
        configureServer(server) {
            server.middlewares.use((request, response, next) => {
                let path;
                try {
                    path = decodeURIComponent(new URL(request.url, 'http://localhost').pathname);
                } catch {
                    return next();
                }
                if (!SERVED.test(path)) return next();
                const file = resolve(root, `.${path}`);
                const found = file.startsWith(root + sep) && statSync(file, { throwIfNoEntry: false })?.isFile();
                if (!found) {
                    response.statusCode = 404;
                    return response.end('not found');
                }
                response.setHeader('Content-Type', TYPES[extname(file)] ?? 'application/octet-stream');
                response.setHeader('Cache-Control', 'no-cache');
                createReadStream(file).pipe(response);
            });
        },
    };
}

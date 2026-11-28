# Tests

```
npm install
npx playwright install chromium   # once
npm test                          # or: npm run test:unit / npm run test:e2e
```

Needs Node 22+ and Python 3.

There is no CI: nothing runs on GitHub. Run `npm test` locally before merging.

| Folder | What it checks |
|---|---|
| `unit/` | `src/core` and `src/io`: parsing, k-mers, distance, map formats, MDS against the published primates map, NCBI client |
| `data/` | every published map, reference set and sample set is well formed |
| `e2e/` | every published map draws all its points; search, distances, redraw, links; build, extend and compute with a faked NCBI |
| `baseline/` | coordinates recorded from the current code |

To watch the browser tests: `npx playwright test --headed --workers=1`.

Not covered: screenshots or visual comparison, the Share button, real NCBI, offline computation, touch and keyboard controls, the production build.

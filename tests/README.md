# Tests

```
npm install
npx playwright install chromium   # once
npm test                          # or: npm run test:unit / npm run test:e2e
```

Needs Node 22+ and Python 3.

CI runs only `npm run test:unit` on pull requests into `2027`, to save Actions time. Run `npm test` locally before merging: it is the only place the browser tests run.

| Folder | What it checks |
|---|---|
| `unit/` | `js/modmap3d.js`: parsing, k-mers, distance, text export, MDS against the published primates map |
| `data/` | every published map, reference set and sample set is well formed |
| `e2e/` | every published map draws all its points; search, distances, redraw, links; build, extend and compute with a faked NCBI |
| `baseline/` | coordinates recorded from the current code |

Known bugs are marked `todo` (unit and data) or `test.fail` (browser). Remove the marker in the change that fixes the bug.

Not covered: screenshots or visual comparison, the Share button, real NCBI, FASTA upload through the page, offline computation, touch and keyboard controls. Browser tests load libraries from public CDNs, so they need a network connection.

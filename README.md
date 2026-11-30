# MoDMaps3D
Build your Molecular Distance Map and visualize it in 3D!

See it in action, here http://rallis.github.io/MoDMaps3D

<a href="https://rallis.github.io/MoDMaps3D/img/video/modmaps3d.mp4"><img src="img/video/poster.jpg" width="640" alt="Watch the MoDMaps3D video (76 seconds)"></a>

<a href="https://rallis.github.io/MoDMaps3D/img/video/modmaps3d.mp4">▶ Watch the video (76 seconds)</a>

Samples:
<ul>
<li>Phylum Vertebrata with its five subphyla. (<a href="http://rallis.github.io/MoDMaps3D/load.html?mapid=Animalia_mtDNA_Vertebrata.txt">4322 points here</a>)</li>
<li>Class Mammalia. (<a href="http://rallis.github.io/MoDMaps3D/load.html?mapid=Animalia_mtDNA_ClassMammalia.txt">872 points here</a>)</li>
<li>Order Primates and its suborders. (<a href="http://rallis.github.io/MoDMaps3D/load.html?mapid=Animalia_mtDNA_OrderPrimates.txt">148 points here</a>)</li>
</ul>

#### What you can do:
<ul>
<li>Search by accession, name or taxonomy, or click a taxonomy name to select everything that shares it</li>
<li>Draw around points to select them, and build a new map from a selection</li>
<li>Show convex hulls around sub-groups (on by default)</li>
<li>Measure the distance between two points, on maps with published distances</li>
<li>Build a map from NCBI accession numbers or FASTA files, in the browser</li>
<li>Share a view: the address keeps the selection, camera and settings</li>
</ul>

#### Controls:
<ul>
<li>Drag to rotate, scroll or pinch to zoom, hover or click a point to see it; on a touch screen, drag with two fingers to move</li>
<li>A / D move the camera left and right, W / S up and down, E / Q zoom in and out</li>
<li>Arrow keys rotate</li>
<li>/ or Ctrl + F search</li>
<li>Esc clears the selected point and the selection</li>
<li>Ctrl + Alt + R reset the camera, Ctrl + Alt + S select, Ctrl + Alt + M settings, Ctrl + Alt + N legend</li>
<li>Shift + ? shows every shortcut</li>
</ul>

#### Map settings:
Every map file (`maps/json/<id>.json`) states four settings:
`cgrsAvailable`, `distMatrixAvailable`, `wikipediaImagesEnabled` and `googleImagesEnabled`.
`false` hides the CGR images, measuring and building from a selection, the species photo,
or the Google Images link. The first two also need a folder in `src/core/catalog.js`;
`true` does not create the files.

#### Run locally:
`./dev.sh` (needs Node.js 22+), then open http://localhost:8027. Pass a port to use another one: `./dev.sh 8100`.

Tests: see `tests/README.md`.

#### Publishing:
The `gh-pages` branch is both the source and the live site, https://rallis.github.io/MoDMaps3D.
`index.html`, `load.html` and `assets/` are built files: edit the sources in `pages/` and `src/`,
then run `./build.sh "what changed"`: it builds, shows what will be committed, and after you confirm, commits and pushes. Pushing to `gh-pages` publishes.
Changes under `maps/`, `dists/` and `fcgrs/` are published as they are.

#### Code layout:
<ul>
<li><code>src/core</code>: calculations and map formats (no browser needed)</li>
<li><code>src/io</code>: NCBI and map storage</li>
<li><code>src/viewer</code>: the three.js scene</li>
<li><code>pages</code>: the page sources</li>
<li><code>src/app</code>: Vue pages</li>
<li><code>src/workers</code>: distances and MDS off the main thread</li>
<li><code>pipeline</code>: Python scripts that build large maps from NCBI records (see its README)</li>
<li><code>maps</code>, <code>dists</code>, <code>fcgrs</code>: published maps, distance matrices and CGR images</li>
</ul>

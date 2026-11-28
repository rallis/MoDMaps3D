# MoDMaps3D
Build your Molecular Distance Map and visualize it in 3D!

See it in action, here http://rallis.github.io/MoDMaps3D

Samples:
<ul>
<li>Phylum Vertebrata with its five subphyla. (<a href="http://rallis.github.io/MoDMaps3D/load.html?mapid=Animalia_mtDNA_Vertebrata.txt">4322 points here</a>)</li>
<li>Class Mammalia. (<a href="http://rallis.github.io/MoDMaps3D/load.html?mapid=Animalia_mtDNA_ClassMammalia.txt">872 points here</a>)</li>
<li>Order Primates and its suborders. (<a href="http://rallis.github.io/MoDMaps3D/load.html?mapid=Animalia_mtDNA_OrderPrimates.txt">148 points here</a>)</li>
</ul>

#### HotKeys:
While on canvas:
<ul>
<li>A = Move camera Left</li>
<li>D = Move camera Right</li>
<li>W = Move camera Up</li>
<li>S = Move camera Down</li>
<li>E = Zoom camera In</li>
<li>Q = Zoom camera Out</li>
<li>Ctrl + LeftArrow = Rotate Left</li>
<li>Ctrl + UpArrow = Rotate Up</li>
<li>Ctrl + RightArrow = Rotate Right</li>
<li>Ctrl + DownArrow = Rotate Down</li>
<li>Left Mouse Click + Drag = Rotate to any direction</li>
</ul>

General Shortcuts:
<ul>
<li>Ctrl + F = Search field</li>
<li>Ctrl + Alt + R = Reset Camera view, keeping rotation</li>
<li>Ctrl + Alt + M = Toggle visibility of right menu</li>
<li>Ctrl + Alt + N = Toggle visibility of left menu</li>
</ul>


#### Run locally:
`./dev.sh` (needs Node.js 22+), then open http://localhost:8027. Pass a port to use another one: `./dev.sh 8100`.

`npm run build` writes the site and its data to `site/`. Tests: see `tests/README.md`.

#### Code layout:
<ul>
<li><code>src/core</code>: calculations and map formats (no browser needed)</li>
<li><code>src/io</code>: NCBI and map storage</li>
<li><code>src/viewer</code>: the three.js scene</li>
<li><code>src/app</code>: Vue pages</li>
<li><code>src/workers</code>: distances and MDS off the main thread</li>
</ul>

// The published maps: short name, title, original file, and the folders with
// their distance matrix (dists/<folder>) and CGR images (fcgrs/<folder>).
// The app reads maps/json/<slug>.json. `file` is the name of the map's 2016 text file: it no longer exists,
// but old links (load.html?mapid=<file>) use the name.

const entry = (slug, file, title, category, distances = null, images = null) =>
    ({ slug, file, title, category, distances, images });
// Listed at the end of "Experimental maps" only with ?dev=true (the link works for anyone).
// `row` names the method; the maps of one method share a line.
const experimental = (item, row) => ({ ...item, dev: row });

// Distances of human mtDNA, kept as k-mer differences (pipeline/step8_differences.py)
// because a matrix of that many sequences would take gigabytes. One folder serves
// every human map: points are found in it by accession.
const HUMAN = 'human-mtdna-2026';
const DIFFERENCES = new Set([HUMAN]);

// Distance blocks too large for the repository are in a private bucket behind CloudFront (infra/),
// under <folder>/. The folder name is the map's id.
const DATASETS = 'https://d1lznono2rjagj.cloudfront.net/';
const HOSTED = new Set(['vertebrata-2026-7745', 'viruses-2026-8036']);

/** Whether dists/<folder> holds k-mer differences rather than a matrix. */
export const isDifferences = (folder) => DIFFERENCES.has(folder);

// The 2016 haplogroup series, redone in 2026 (pipeline/haplogroup_series.py): [name, points, title, what].
// Each is its own run, with its own distances and positions, not a part cut out of a larger map.
// A card's text is one line per criterion, separated by newlines; the homepage shows them as bullets.
const FROM = 'From map “all haplogroups, one colour”';
const lines = (...items) => items.join('\n');
const SERIES = [
    ['all-one-colour', 63272, 'Human 2026 series: all haplogroups, one colour', lines('Every full-length human mtDNA (73,107)', 'At most 2 unknown letters (not A, C, G, T)', 'At least 16,400 letters', 'Haplogroup worked out by Haplogrep 3.3.2 (not the submitted one), quality 0.8 or more', 'All haplogroups in one colour')],
    ['all-three-colours', 63272, 'Human 2026 series: all haplogroups, three colours', lines(FROM, 'Green: L', 'Blue: H U B T J K I R A W V X N P F S Y O', 'Red: M C D Q E Z G')],
    ['african', 7895, 'Human 2026 series: African, L0 to L6', lines(FROM, 'Only the African haplogroups L0 to L6')],
    ['l2-l3-l4-l6', 4901, 'Human 2026 series: L2, L3, L4 and L6', lines(FROM, 'Only L2, L3, L4 and L6')],
    ['l3-l4-l6', 3061, 'Human 2026 series: L3, L4 and L6', lines(FROM, 'Only L3, L4 and L6')],
    ['l4-l6', 223, 'Human 2026 series: L4 and L6', lines(FROM, 'Only L4 and L6')],
    ['asian', 14525, 'Human 2026 series: Asian branch, M C D Q E Z G', lines(FROM, 'Only the Asian branch: M, C, D, Q, E, Z and G')],
    ['m-d-e-g', 11049, 'Human 2026 series: M, D, E and G', lines(FROM, 'Only M, D, E and G')],
    ['m-e-g', 7857, 'Human 2026 series: M, E and G', lines(FROM, 'Only M, E and G')],
    ['eurasian-1', 40852, 'Human 2026 series: Eurasian 1, all Eurasian letters', lines(FROM, 'Only the Eurasian letters H U B T J K I R A W V X N P F S Y O')],
    ['eurasian-2', 35443, 'Human 2026 series: Eurasian 2, without T and J', lines(FROM, 'The Eurasian letters without T and J')],
    ['eurasian-3', 32471, 'Human 2026 series: Eurasian 3, also without K and I', lines(FROM, 'The Eurasian letters without T, J, K and I')],
    ['eurasian-4', 27091, 'Human 2026 series: Eurasian 4, also without U', lines(FROM, 'The Eurasian letters without T, J, K, I and U')],
    ['eurasian-5', 18799, 'Human 2026 series: Eurasian 5, also without B, A and W', lines(FROM, 'The Eurasian letters without T, J, K, I, U, B, A and W')],
    ['eurasian-6', 17135, 'Human 2026 series: Eurasian 6, also without X and N', lines(FROM, 'The Eurasian letters without T, J, K, I, U, B, A, W, X and N')],
    ['eurasian-7', 15725, 'Human 2026 series: Eurasian 7, also without R', lines(FROM, 'Only H V P F S Y O: the Eurasian letters without T, J, K, I, U, B, A, W, X, N and R')],
    ['h-subgroups', 11641, 'Human 2026 series: H sub-groups', lines(FROM, 'Only haplogroup H, in its sub-groups H1 to H9, HV and H itself')],
];
const seriesId = ([name, points]) => `haplogroups-series-${name}-2026-${points}`;

// The homepage lists maps in this order: add new ones at the end of their section.
// Other ways of placing the points of four 2016 maps (pipeline/tsne_map.py, smacof_map.py, layouts.py,
// scripts/layout-map.mjs). Dev only: one line of four per method.
const TWINS = [
    ['vertebrata', 4322, 'Vertebrata', 'vertebrata'],
    ['insects-mammals-amphibians', 2171, 'Insects, mammals and amphibians', 'ins_mam_amphi'],
    ['mammals', 872, 'Mammalia', 'mammals'],
    ['primates', 148, 'Primates', 'primates'],
];
const LAYOUTS = [
    ['tsne', 't-SNE', 'Placed by t-SNE of the distance matrix, not MDS', 'Distances, sizes and gaps on screen are not meaningful; only near neighbours are'],
    ['smacof', 'SMACOF', 'Placed by SMACOF MDS: classical MDS, then moved to match the distances better in 3D', 'Distances on screen follow the matrix more closely than in the default view, but still only roughly'],
    ['umap', 'UMAP', 'Placed by UMAP (15 neighbours) of the distance matrix, not MDS', 'Keeps neighbourhoods and some of the overall layout; distances and gaps on screen are not meaningful'],
    ['pacmap', 'PaCMAP', 'Placed by PaCMAP, from the 100 largest MDS directions of the matrix (3D is not well tested in PaCMAP)', 'Aims to keep near neighbours and the overall layout; distances on screen are not meaningful'],
    ['sammon', 'Sammon', 'Placed by Sammon mapping: like SMACOF, but small distances count more', 'Close neighbours are kept better; large distances are squeezed'],
    ['hyperbolic', 'Hyperbolic', 'Placed in 3D hyperbolic space fitted to the distances, shown as a radial view', 'Distance from the centre is the true hyperbolic distance; distances between other points are not preserved in this view'],
];
const EXPERIMENTAL = LAYOUTS.flatMap(([method, label, placed, caveat]) => TWINS.map(([name, points, title, folder]) => {
    const slug = `${name}-${method}-2026-${points}`;
    const note = slug === 'primates-tsne-2026-148' ? ' (perplexity 15; a few far-out points)' : '';
    return {
        item: experimental(entry(slug, null, `${title} 2016, ${label} layout`, 'Kingdoms', folder, 'mtDNA'), method),
        about: lines(`The same ${points.toLocaleString('en')} points and distances as “${title}” (2016)`, placed + note, caveat),
    };
}));

// One human map as well, for PaCMAP only (pipeline/pacmap_human.py): the 63,272-point map is too large for it,
// as its matrix of every pair would not fit in memory.
EXPERIMENTAL.splice(EXPERIMENTAL.findLastIndex(({ item }) => item.dev === 'pacmap') + 1, 0, {
    item: experimental(entry('haplogroups-series-african-pacmap-2026-7895', null, 'Human 2026 series: African, L0 to L6, PaCMAP layout', 'Human mitochondrial haplogroups', HUMAN), 'pacmap-human'),
    about: lines('The same 7,895 points as “Human 2026 series: African, L0 to L6”', 'Placed by PaCMAP from the 100 largest MDS directions of the full distance matrix (every pair), not MDS', 'Aims to keep near neighbours and the overall layout; distances on screen are not meaningful'),
});

export const CATALOG = [
    entry('vertebrata-2016-4322', 'Animalia_mtDNA_Vertebrata.txt', 'Vertebrata', 'Kingdoms', 'vertebrata', 'mtDNA'),
    entry('insects-mammals-amphibians-2016-2171', 'Animalia_mtDNA_Ins_Mam_Amph.txt', 'Insects, mammals and amphibians', 'Kingdoms', 'ins_mam_amphi', 'mtDNA'),
    entry('mammals-2016-872', 'Animalia_mtDNA_ClassMammalia.txt', 'Mammalia', 'Kingdoms', 'mammals', 'mtDNA'),
    entry('amphibians-2016-291', 'Animalia_mtDNA_ClassAmphibia.txt', 'Amphibia', 'Kingdoms', 'amphibians', 'mtDNA'),
    entry('insects-2016-995', 'Animalia_mtDNA_ClassInsecta.txt', 'Insecta', 'Kingdoms', 'insects', 'mtDNA'),
    entry('primates-2016-148', 'Animalia_mtDNA_OrderPrimates.txt', 'Primates', 'Kingdoms', 'primates', 'mtDNA'),
    entry('fungi-2016-311', 'Fungi_mtDNA.txt', 'Fungi', 'Kingdoms', 'fungi', 'mtDNA'),
    entry('plants-2016-306', 'Plants_mtDNA.txt', 'Plants', 'Kingdoms', 'plants', 'mtDNA'),
    entry('protists-mtdna-2016-117', 'Protists_mtDNA.txt', 'Protists (mtDNA)', 'Kingdoms', 'protistsmt', 'mtDNA'),
    entry('protists-ptdna-2016-211', 'Protists_ptDNA.txt', 'Protists (ptDNA)', 'Kingdoms', 'protistspt', 'ptDNA'),
    entry('archaea-2016-259', 'Archaea_nDNA.txt', 'Archaea', 'Kingdoms', 'archaea', 'nDNA_archaea'),
    entry('bacteria-2016-121', 'Bacteria_nDNA.txt', 'Bacteria', 'Kingdoms', 'bacteria', 'nDNA_bacteria'),
    // Made with pipeline/ from NCBI RefSeq on 2026-11-29; JSON only. Distances are on CloudFront (HOSTED).
    entry('vertebrata-2026-7745', null, 'Vertebrata, updated 2026', 'Kingdoms', 'vertebrata-2026-7745', 'mtDNA'),
    // Same sequences, 20 records (2 in the 2016 set) deposited as the other DNA strand are turned round first
    // (pipeline/step3_taxa.py, strand_check). No distance files are published for these two.
    entry('vertebrata-corrected-2026-7745', null, 'Vertebrata, updated 2026, strands corrected', 'Kingdoms', null, 'mtDNA'),
    entry('vertebrata-corrected-2026-4322', null, 'Vertebrata 2016 set, strands corrected', 'Kingdoms', null, 'mtDNA'),
    entry('human-chimpanzee-2016-980', 'H.sapiens_P.troglodytes_nDNA+mtDNA.txt', 'Human and chimpanzee', 'Closely related species', 'index_animalia', 'index_animalia'),
    entry('brassica-2016-560', 'B.oleracea_B.napus_nDNA+cpDNA.txt', 'B. oleracea and B. napus', 'Closely related species', 'index_plants', 'index_plants'),
    entry('escherichia-2016-40', 'E.coli_E.fergusonii_nDNA+pDNA.txt', 'E. coli and E. fergusonii', 'Closely related species', 'index_bacteria', 'index_bacteria'),
    entry('hiv-1-2016-3943', 'Viruses_HIV1.txt', 'HIV-1 subtypes', 'Viruses', 'hiv1', 'hiv1'),
    entry('viruses-2016-2542', 'Vir1_NCBI.txt', 'Viruses', 'Viruses', 'vir1', 'vir'),
    entry('viruses-subset-2-2016-1462', 'Vir2_subsetOf_Vir1.txt', 'Viruses, subset 2', 'Viruses', 'vir2', 'vir'),
    entry('viruses-subset-3-2016-984', 'Vir3_subsetOf_Vir2.txt', 'Viruses, subset 3', 'Viruses', 'vir3', 'vir'),
    entry('viruses-subset-4-2016-793', 'Vir4_subsetOf_Vir3.txt', 'Viruses, subset 4', 'Viruses', 'vir4', 'vir'),
    // As vertebrata-2026: from NCBI RefSeq, 2026-11-29; distances on CloudFront.
    entry('viruses-2026-8036', null, 'Viruses, updated 2026', 'Viruses', 'viruses-2026-8036', 'vir'),
    entry('haplogroups-2016-7430', 'Haplogroups_All.txt', 'Human haplogroups', 'Human mitochondrial haplogroups', HUMAN),
    entry('haplogroups-african-2016-1954', 'Haplogroups_African.txt', 'African haplogroups', 'Human mitochondrial haplogroups', HUMAN),
    // Made with pipeline/ from NCBI on 2026-11-28; JSON only, no .txt. The homepage
    // shows these in pairs: every sequence, then those with at most two unknown bases.
    // Every full-length record, grey where no haplogroup is given. Every pair is
    // compared (step 5 without --landmarks).
    // The same points coloured by Haplogrep's haplogroups (pipeline/relabel_map.py).
    entry('haplogroups-all-haplogrep-2026-73107', null, 'Human 2026: all records, Haplogrep colours', 'Human mitochondrial haplogroups', HUMAN),
    entry('haplogroups-all-max2unknown-haplogrep-2026-66515', null, 'Human 2026: all records, ≤2 unknown letters, Haplogrep colours', 'Human mitochondrial haplogroups', HUMAN),
    // The 2016 series, as listed in SERIES.
    ...SERIES.map((item) => entry(seriesId(item), null, item[2], 'Human mitochondrial haplogroups', HUMAN)),
    ...EXPERIMENTAL.map(({ item }) => item),
];

// Told apart on the homepage, where maps would otherwise look alike.

export const ABOUT = {
    ...Object.fromEntries(EXPERIMENTAL.map(({ item, about }) => [item.slug, about])),
    ...Object.fromEntries(SERIES.map((item) => [seriesId(item), item[3]])),
    'viruses-2026-8036': 'The same five groups as “Viruses”, under today’s names, from NCBI reference genomes.',
    'vertebrata-2026-7745': 'Reference mitochondrial genomes in NCBI today.',
    'vertebrata-corrected-2026-7745': lines('The same 7,745 genomes as “Vertebrata, updated 2026”', '20 genomes deposited as the other DNA strand are turned round first', 'They no longer sit far from their relatives'),
    'vertebrata-corrected-2026-4322': lines('The same 4,322 genomes as “Vertebrata” (2016), computed again in 2026', '2 genomes deposited as the other DNA strand are turned round first', 'Everything else is where it was (within 0.012)'),
    'haplogroups-2016-7430': 'The original set.',
    'haplogroups-african-2016-1954': 'The original set of African (L) haplogroups only.',
    'haplogroups-all-haplogrep-2026-73107': lines('Every full-length human mtDNA (73,107)', 'Coloured by the Haplogrep 3.3.2 haplogroup, not the submitted one', 'Grey: Haplogrep quality below 0.8'),
    'haplogroups-all-max2unknown-haplogrep-2026-66515': lines('Every full-length human mtDNA (73,107)', 'At most 2 unknown letters (not A, C, G, T)', 'At least 16,400 letters', 'Coloured by the Haplogrep 3.3.2 haplogroup, not the submitted one', 'Grey: Haplogrep quality below 0.8'),
};

// The originals are the 2016 work; the maps without an old file name were made in 2026.
export const yearOf = ({ file }) => (file ? 2016 : 2026);

// Ids are <name>-<year>-<points>, so that an updated map gets a new one. These are the
// short names used before: links and maps stored in a browser still use them, and each
// keeps meaning the same map. Never point one at another map.
const FORMER = {
    'vertebrata': 'vertebrata-2016-4322',
    'insects-mammals-amphibians': 'insects-mammals-amphibians-2016-2171',
    'mammals': 'mammals-2016-872',
    'amphibians': 'amphibians-2016-291',
    'insects': 'insects-2016-995',
    'primates': 'primates-2016-148',
    'fungi': 'fungi-2016-311',
    'plants': 'plants-2016-306',
    'protists-mtdna': 'protists-mtdna-2016-117',
    'protists-ptdna': 'protists-ptdna-2016-211',
    'archaea': 'archaea-2016-259',
    'bacteria': 'bacteria-2016-121',
    'vertebrata-2026': 'vertebrata-2026-7745',
    'human-chimpanzee': 'human-chimpanzee-2016-980',
    'brassica': 'brassica-2016-560',
    'escherichia': 'escherichia-2016-40',
    'hiv-1': 'hiv-1-2016-3943',
    'viruses': 'viruses-2016-2542',
    'viruses-subset-2': 'viruses-subset-2-2016-1462',
    'viruses-subset-3': 'viruses-subset-3-2016-984',
    'viruses-subset-4': 'viruses-subset-4-2016-793',
    'viruses-2026': 'viruses-2026-8036',
    'haplogroups': 'haplogroups-2016-7430',
    'haplogroups-african': 'haplogroups-african-2016-1954',
};

/** By id, former short name or original file name; null for other maps. */
export function findMap(id) {
    const slug = Object.hasOwn(FORMER, id) ? FORMER[id] : id;
    return CATALOG.find((m) => m.slug === slug || m.file === slug) ?? null;
}

export const distanceFolder = (id) => findMap(id)?.distances ?? null;

export function cgrImage(map, id, index) {
    const folder = findMap(id)?.images;
    if (!folder) return null;
    // Maps of fragments of one genome name their images by index, the others by accession.
    const name = folder.startsWith('index_') ? map.label(index, 'Index') : map.label(index, 'Acc') ?? map.label(index, 'AsmAcc');
    return name ? `fcgrs/${folder}/${encodeURIComponent(name)}.png` : null;
}

const BLOCK = 100;

/** Where the distance between two points (1-based matrix rows) is stored. */
export function distanceLocation(folder, a, b, size) {
    const low = Math.min(a, b);
    const high = Math.max(a, b);
    const rowStart = BLOCK * Math.floor((low - 1) / BLOCK) + 1;
    const colStart = BLOCK * Math.floor((high - 1) / BLOCK) + 1;
    const colEnd = colStart + BLOCK - 1;
    const columns = size < colEnd ? size - colStart + 1 : BLOCK;
    return {
        url: `${HOSTED.has(folder) ? DATASETS : `dists/`}${folder}/dSubMat_${rowStart}_${rowStart + BLOCK - 1}_${colStart}_${colEnd}.txt`,
        line: columns * (low - rowStart) + (high - colStart),
    };
}

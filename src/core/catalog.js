// The published maps: short name, title, original file, and the folders with
// their distance matrix (dists/<folder>) and CGR images (fcgrs/<folder>).
// The app reads maps/json/<slug>.json. `file` is the name of the map's 2016 text file: it no longer exists,
// but old links (load.html?mapid=<file>) use the name.

const entry = (slug, file, title, category, distances = null, images = null) =>
    ({ slug, file, title, category, distances, images });

// Distances of human mtDNA, kept as k-mer differences (pipeline/step8_differences.py)
// because a matrix of that many sequences would take gigabytes. One folder serves
// every human map: points are found in it by accession.
const HUMAN = 'human-mtdna-2026';
const DIFFERENCES = new Set([HUMAN]);

/** Whether dists/<folder> holds k-mer differences rather than a matrix. */
export const isDifferences = (folder) => DIFFERENCES.has(folder);

// The homepage lists maps in this order: add new ones at the end of their section.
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
    // Made with pipeline/ from NCBI RefSeq on 2026-11-29; JSON only, no distances.
    entry('vertebrata-2026-7745', null, 'Vertebrata, refreshed 2026', 'Kingdoms', null, 'mtDNA'),
    entry('human-chimpanzee-2016-980', 'H.sapiens_P.troglodytes_nDNA+mtDNA.txt', 'Human and chimpanzee', 'Closely related species', 'index_animalia', 'index_animalia'),
    entry('brassica-2016-560', 'B.oleracea_B.napus_nDNA+cpDNA.txt', 'B. oleracea and B. napus', 'Closely related species', 'index_plants', 'index_plants'),
    entry('escherichia-2016-40', 'E.coli_E.fergusonii_nDNA+pDNA.txt', 'E. coli and E. fergusonii', 'Closely related species', 'index_bacteria', 'index_bacteria'),
    entry('hiv-1-2016-3943', 'Viruses_HIV1.txt', 'HIV-1 subtypes', 'Viruses', 'hiv1', 'hiv1'),
    entry('viruses-2016-2542', 'Vir1_NCBI.txt', 'Viruses', 'Viruses', 'vir1', 'vir'),
    entry('viruses-subset-2-2016-1462', 'Vir2_subsetOf_Vir1.txt', 'Viruses, subset 2', 'Viruses', 'vir2', 'vir'),
    entry('viruses-subset-3-2016-984', 'Vir3_subsetOf_Vir2.txt', 'Viruses, subset 3', 'Viruses', 'vir3', 'vir'),
    entry('viruses-subset-4-2016-793', 'Vir4_subsetOf_Vir3.txt', 'Viruses, subset 4', 'Viruses', 'vir4', 'vir'),
    // As vertebrata-2026: from NCBI RefSeq, 2026-11-29.
    entry('viruses-2026-8036', null, 'Viruses, refreshed 2026', 'Viruses', null, 'vir'),
    entry('haplogroups-2016-7430', 'Haplogroups_All.txt', 'Human haplogroups', 'Human mitochondrial haplogroups', HUMAN),
    entry('haplogroups-african-2016-1954', 'Haplogroups_African.txt', 'African haplogroups', 'Human mitochondrial haplogroups', HUMAN),
    // Made with pipeline/ from NCBI on 2026-11-28; JSON only, no .txt.
    entry('haplogroups-2026-21209', null, 'All haplogroups, refreshed 2026', 'Human mitochondrial haplogroups', HUMAN),
    // The same without sequences that have unknown bases.
    entry('haplogroups-clean-2026-16647', null, 'All haplogroups, refreshed 2026 (clean)', 'Human mitochondrial haplogroups', HUMAN),
    // Every full-length record, grey where no haplogroup is given. Placed from
    // 5,000 reference sequences (an approximation).
    entry('haplogroups-all-2026-73107', null, 'All human mtDNA 2026', 'Human mitochondrial haplogroups', HUMAN),
    entry('haplogroups-all-clean-2026-53371', null, 'All human mtDNA 2026 (clean)', 'Human mitochondrial haplogroups', HUMAN),
    // The four above with the same points, coloured by Haplogrep's haplogroups
    // instead of the submitted ones (pipeline/relabel_map.py).
    entry('haplogroups-haplogrep-2026-21209', null, 'All haplogroups 2026, coloured by Haplogrep', 'Human mitochondrial haplogroups', HUMAN),
    entry('haplogroups-clean-haplogrep-2026-16647', null, 'All haplogroups 2026 (clean), coloured by Haplogrep', 'Human mitochondrial haplogroups', HUMAN),
    entry('haplogroups-all-haplogrep-2026-73107', null, 'All human mtDNA 2026, coloured by Haplogrep', 'Human mitochondrial haplogroups', HUMAN),
    entry('haplogroups-all-clean-haplogrep-2026-53371', null, 'All human mtDNA 2026 (clean), coloured by Haplogrep', 'Human mitochondrial haplogroups', HUMAN),
];

// Told apart on the homepage, where maps would otherwise look alike.
const STATED = 'Only sequences whose NCBI record states a haplogroup, coloured by it.';
const EVERY = 'Every full-length sequence; grey where no haplogroup is stated. Positions are approximate.';
const CLEAN = 'without sequences that have unknown letters';
const GREP = 'coloured by the haplogroup the Haplogrep tool finds; grey where it is not sure.';

export const ABOUT = {
    'viruses-2026-8036': 'The same five groups as “Viruses”, under today’s names, from NCBI reference genomes. No distance measuring on this map.',
    'vertebrata-2026-7745': 'Reference mitochondrial genomes in NCBI today. No distance measuring on this map.',
    'haplogroups-2016-7430': 'The original set.',
    'haplogroups-african-2016-1954': 'The original set of African (L) haplogroups only.',
    'haplogroups-2026-21209': STATED,
    'haplogroups-clean-2026-16647': `As “refreshed 2026”, ${CLEAN}.`,
    'haplogroups-all-2026-73107': EVERY,
    'haplogroups-all-clean-2026-53371': `As “All human mtDNA 2026”, ${CLEAN}.`,
    'haplogroups-haplogrep-2026-21209': `Same points as “refreshed 2026”, ${GREP}`,
    'haplogroups-clean-haplogrep-2026-16647': `Same points as “refreshed 2026 (clean)”, ${GREP}`,
    'haplogroups-all-haplogrep-2026-73107': `Same points as “All human mtDNA 2026”, ${GREP}`,
    'haplogroups-all-clean-haplogrep-2026-53371': `Same points as “All human mtDNA 2026 (clean)”, ${GREP}`,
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
    'haplogroups-2026': 'haplogroups-2026-21209',
    'haplogroups-2026-clean': 'haplogroups-clean-2026-16647',
    'haplogroups-all-2026': 'haplogroups-all-2026-73107',
    'haplogroups-all-2026-clean': 'haplogroups-all-clean-2026-53371',
    'haplogroups-2026-haplogrep': 'haplogroups-haplogrep-2026-21209',
    'haplogroups-2026-clean-haplogrep': 'haplogroups-clean-haplogrep-2026-16647',
    'haplogroups-all-2026-haplogrep': 'haplogroups-all-haplogrep-2026-73107',
    'haplogroups-all-2026-clean-haplogrep': 'haplogroups-all-clean-haplogrep-2026-53371',
};

// The developer maps (maps/<id>.json): listed on the homepage only with ?dev=true.
const developer = (images, distances = null) => ({ images, distances });
const DEVELOPER = new Map([
    ['tmp/hominidae-hylobatidae-2016-17', developer('mtDNA', 'hominidae-hylobatidae')],
    ['tmp/virus-hiv1-2016-39', developer('hiv1')],
    ['tmp/hiv-tempmap1-2016-295', developer('hiv1')],
    ['tmp/hiv-tempmap3-2016-1114', developer('hiv1')],
    ['tmp/hiv-tempmap4-2016-2295', developer('hiv1')],
    ['tmp/hiv-tempmap5-2016-4034', developer('hiv1')],
    ['tmp/hiv-tempmap6-2016-4034', developer('hiv1')],
]);

/** By id, former short name or original file name; null for other maps. */
export function findMap(id) {
    const slug = Object.hasOwn(FORMER, id) ? FORMER[id] : id;
    return CATALOG.find((m) => m.slug === slug || m.file === slug)
        ?? (DEVELOPER.has(slug) ? { slug, path: `${slug}.json`, ...DEVELOPER.get(slug) } : null);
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
        url: `dists/${folder}/dSubMat_${rowStart}_${rowStart + BLOCK - 1}_${colStart}_${colEnd}.txt`,
        line: columns * (low - rowStart) + (high - colStart),
    };
}

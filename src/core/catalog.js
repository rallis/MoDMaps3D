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
    entry('vertebrata', 'Animalia_mtDNA_Vertebrata.txt', 'Vertebrata', 'Kingdoms', 'vertebrata', 'mtDNA'),
    entry('insects-mammals-amphibians', 'Animalia_mtDNA_Ins_Mam_Amph.txt', 'Insects, mammals and amphibians', 'Kingdoms', 'ins_mam_amphi', 'mtDNA'),
    entry('mammals', 'Animalia_mtDNA_ClassMammalia.txt', 'Mammalia', 'Kingdoms', 'mammals', 'mtDNA'),
    entry('amphibians', 'Animalia_mtDNA_ClassAmphibia.txt', 'Amphibia', 'Kingdoms', 'amphibians', 'mtDNA'),
    entry('insects', 'Animalia_mtDNA_ClassInsecta.txt', 'Insecta', 'Kingdoms', 'insects', 'mtDNA'),
    entry('primates', 'Animalia_mtDNA_OrderPrimates.txt', 'Primates', 'Kingdoms', 'primates', 'mtDNA'),
    entry('fungi', 'Fungi_mtDNA.txt', 'Fungi', 'Kingdoms', 'fungi', 'mtDNA'),
    entry('plants', 'Plants_mtDNA.txt', 'Plants', 'Kingdoms', 'plants', 'mtDNA'),
    entry('protists-mtdna', 'Protists_mtDNA.txt', 'Protists (mtDNA)', 'Kingdoms', 'protistsmt', 'mtDNA'),
    entry('protists-ptdna', 'Protists_ptDNA.txt', 'Protists (ptDNA)', 'Kingdoms', 'protistspt', 'ptDNA'),
    entry('archaea', 'Archaea_nDNA.txt', 'Archaea', 'Kingdoms', 'archaea', 'nDNA_archaea'),
    entry('bacteria', 'Bacteria_nDNA.txt', 'Bacteria', 'Kingdoms', 'bacteria', 'nDNA_bacteria'),
    // Made with pipeline/ from NCBI RefSeq on 2026-11-29; JSON only, no distances or CGR images.
    entry('vertebrata-2026', null, 'Vertebrata, refreshed 2026', 'Kingdoms'),
    entry('human-chimpanzee', 'H.sapiens_P.troglodytes_nDNA+mtDNA.txt', 'Human and chimpanzee', 'Closely related species', 'index_animalia', 'index_animalia'),
    entry('brassica', 'B.oleracea_B.napus_nDNA+cpDNA.txt', 'B. oleracea and B. napus', 'Closely related species', 'index_plants', 'index_plants'),
    entry('escherichia', 'E.coli_E.fergusonii_nDNA+pDNA.txt', 'E. coli and E. fergusonii', 'Closely related species', 'index_bacteria', 'index_bacteria'),
    entry('hiv-1', 'Viruses_HIV1.txt', 'HIV-1 subtypes', 'Viruses', 'hiv1', 'hiv1'),
    entry('viruses', 'Vir1_NCBI.txt', 'Viruses', 'Viruses', 'vir1', 'vir'),
    entry('viruses-subset-2', 'Vir2_subsetOf_Vir1.txt', 'Viruses, subset 2', 'Viruses', 'vir2', 'vir'),
    entry('viruses-subset-3', 'Vir3_subsetOf_Vir2.txt', 'Viruses, subset 3', 'Viruses', 'vir3', 'vir'),
    entry('viruses-subset-4', 'Vir4_subsetOf_Vir3.txt', 'Viruses, subset 4', 'Viruses', 'vir4', 'vir'),
    // As vertebrata-2026: from NCBI RefSeq, 2026-11-29.
    entry('viruses-2026', null, 'Viruses, refreshed 2026', 'Viruses'),
    entry('haplogroups', 'Haplogroups_All.txt', 'Human haplogroups', 'Human mitochondrial haplogroups', HUMAN),
    entry('haplogroups-african', 'Haplogroups_African.txt', 'African haplogroups', 'Human mitochondrial haplogroups', HUMAN),
    // Made with pipeline/ from NCBI on 2026-11-28; JSON only, no .txt.
    entry('haplogroups-2026', null, 'All haplogroups, refreshed 2026', 'Human mitochondrial haplogroups', HUMAN),
    // The same without sequences that have unknown bases.
    entry('haplogroups-2026-clean', null, 'All haplogroups, refreshed 2026 (clean)', 'Human mitochondrial haplogroups', HUMAN),
    // Every full-length record, grey where no haplogroup is given. Placed from
    // 5,000 reference sequences (an approximation).
    entry('haplogroups-all-2026', null, 'All human mtDNA 2026', 'Human mitochondrial haplogroups', HUMAN),
    entry('haplogroups-all-2026-clean', null, 'All human mtDNA 2026 (clean)', 'Human mitochondrial haplogroups', HUMAN),
    // The four above with the same points, coloured by Haplogrep's haplogroups
    // instead of the submitted ones (pipeline/relabel_map.py).
    entry('haplogroups-2026-haplogrep', null, 'All haplogroups 2026, coloured by Haplogrep', 'Human mitochondrial haplogroups', HUMAN),
    entry('haplogroups-2026-clean-haplogrep', null, 'All haplogroups 2026 (clean), coloured by Haplogrep', 'Human mitochondrial haplogroups', HUMAN),
    entry('haplogroups-all-2026-haplogrep', null, 'All human mtDNA 2026, coloured by Haplogrep', 'Human mitochondrial haplogroups', HUMAN),
    entry('haplogroups-all-2026-clean-haplogrep', null, 'All human mtDNA 2026 (clean), coloured by Haplogrep', 'Human mitochondrial haplogroups', HUMAN),
];

// Told apart on the homepage, where maps would otherwise look alike.
const STATED = 'Only sequences whose NCBI record states a haplogroup, coloured by it.';
const EVERY = 'Every full-length sequence; grey where no haplogroup is stated. Positions are approximate.';
const CLEAN = 'without sequences that have unknown letters';
const GREP = 'coloured by the haplogroup the Haplogrep tool finds; grey where it is not sure.';

export const ABOUT = {
    'viruses-2026': 'The same five groups as “Viruses”, under today’s names, from NCBI reference genomes. No distance measuring on this map.',
    'vertebrata-2026': 'Reference mitochondrial genomes in NCBI today. No distance measuring on this map.',
    'haplogroups': 'The original set.',
    'haplogroups-african': 'The original set of African (L) haplogroups only.',
    'haplogroups-2026': STATED,
    'haplogroups-2026-clean': `As “refreshed 2026”, ${CLEAN}.`,
    'haplogroups-all-2026': EVERY,
    'haplogroups-all-2026-clean': `As “All human mtDNA 2026”, ${CLEAN}.`,
    'haplogroups-2026-haplogrep': `Same points as “refreshed 2026”, ${GREP}`,
    'haplogroups-2026-clean-haplogrep': `Same points as “refreshed 2026 (clean)”, ${GREP}`,
    'haplogroups-all-2026-haplogrep': `Same points as “All human mtDNA 2026”, ${GREP}`,
    'haplogroups-all-2026-clean-haplogrep': `Same points as “All human mtDNA 2026 (clean)”, ${GREP}`,
};

// The originals are the 2016 work; the maps without an old file name were made in 2026.
export const yearOf = ({ file }) => (file ? 2016 : 2026);

// The developer maps: listed on the homepage only with ?dev=true, without distances or images.
const DEVELOPER = {
    'tmp/hominidae-hylobatidae': 'tmp/mtDNA_Hominidae_Hylobatidae.json',
    'tmp/virus-hiv1': 'tmp/virus_hiv1.json',
    'tmp/hiv-tempmap1': 'tmp/hiv_tempmap1.json',
    'tmp/hiv-tempmap3': 'tmp/hiv_tempmap3.json',
    'tmp/hiv-tempmap4': 'tmp/hiv_tempmap4.json',
    'tmp/hiv-tempmap5': 'tmp/hiv_tempmap5.json',
    'tmp/hiv-tempmap6': 'tmp/hiv_tempmap6.json',
};

/** By short name or by original file name; null for other maps. */
export const findMap = (id) => CATALOG.find((m) => m.slug === id || m.file === id)
    ?? (Object.hasOwn(DEVELOPER, id) ? { slug: id, path: DEVELOPER[id] } : null);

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

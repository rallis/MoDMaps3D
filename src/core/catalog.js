// Which published maps have a distance matrix (dists/<folder>) and CGR images (fcgrs/<folder>).
const MAPS = {
    // map file: [dists folder, fcgrs folder]
    'Animalia_mtDNA_ClassAmphibia.txt': ['amphibians', 'mtDNA'],
    'Animalia_mtDNA_ClassInsecta.txt': ['insects', 'mtDNA'],
    'Animalia_mtDNA_ClassMammalia.txt': ['mammals', 'mtDNA'],
    'Animalia_mtDNA_OrderPrimates.txt': ['primates', 'mtDNA'],
    'Animalia_mtDNA_Vertebrata.txt': ['vertebrata', 'mtDNA'],
    'Animalia_mtDNA_Ins_Mam_Amph.txt': ['ins_mam_amphi', 'mtDNA'],
    'Fungi_mtDNA.txt': ['fungi', 'mtDNA'],
    'Plants_mtDNA.txt': ['plants', 'mtDNA'],
    'Protists_mtDNA.txt': ['protistsmt', 'mtDNA'],
    'H.sapiens_P.troglodytes_nDNA+mtDNA.txt': ['index_animalia', 'index_animalia'],
    'B.oleracea_B.napus_nDNA+cpDNA.txt': ['index_plants', 'index_plants'],
    'E.coli_E.fergusonii_nDNA+pDNA.txt': ['index_bacteria', 'index_bacteria'],
    'Bacteria_nDNA.txt': ['bacteria', 'nDNA_bacteria'],
    'Archaea_nDNA.txt': ['archaea', 'nDNA_archaea'],
    'Protists_ptDNA.txt': ['protistspt', 'ptDNA'],
    'Vir1_NCBI.txt': ['vir1', 'vir'],
    'Vir2_subsetOf_Vir1.txt': ['vir2', 'vir'],
    'Vir3_subsetOf_Vir2.txt': ['vir3', 'vir'],
    'Vir4_subsetOf_Vir3.txt': ['vir4', 'vir'],
    'Viruses_HIV1.txt': ['hiv1', 'hiv1'],
};

export const distanceFolder = (mapid) => (Object.hasOwn(MAPS, mapid) ? MAPS[mapid][0] : null);

export function cgrImage(map, mapid, index) {
    if (!Object.hasOwn(MAPS, mapid)) return null;
    const folder = MAPS[mapid][1];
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

# Map pipeline (Python)

Builds a map from NCBI accession numbers on your own computer, for maps too large for the browser.
Each step is a script that reads and writes `work/<run>/`, so any one can be changed and run again.

`work/` is not in the repository: it is in a folder named `MoDMaps3D-data` next to it
(set `MODMAPS_DATA` to put it elsewhere). `data/` holds the accession lists that are kept in git.

## Setup

```
cd pipeline
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

Optional: `export NCBI_API_KEY=...` (free from your NCBI account) downloads about 3 times faster.

## All human mitochondrial genomes

The query (in `step1_accessions.py`):

```
"Homo sapiens"[Organism] AND mitochondrion[filter] AND 15400:16700[SLEN]
NOT "Homo sapiens neanderthalensis"[Organism] NOT "Homo sapiens subsp. 'Denisova'"[Organism]
```

It returned 73,118 records on 2026-11-28. `data/human_mtdna_accessions_2020.txt` holds the 52,792 collected in 2020;
use `--file data/human_mtdna_accessions_2020.txt` to repeat that set.

```
.venv/bin/python step1_accessions.py human --human
.venv/bin/python step2_fetch.py      human          # can be stopped and resumed
.venv/bin/python step3_select.py     human --group macro
.venv/bin/python step4_signatures.py human          # add --images for CGR pictures
.venv/bin/python step5_distances.py  human          # --landmarks 5000 above 40,000 sequences
.venv/bin/python step6_mds.py        human
.venv/bin/python step7_export.py     human --title "Human haplogroups"
.venv/bin/python validate.py         human --published haplogroups
```

Then run `./dev.sh` in the repository and open `http://localhost:8027/load.html?mapid=local/human.json`.

Step 1 can also take a list: `--file ../maps/json/haplogroups-african-2016-1954.json`, or any text file of accessions.

The "clean" haplogroup map is the same run with `--max-ambiguous 2` at step 3
(20,782 sequences). The all-human clean map below uses the same limit (66,515).

## Distances for the published haplogroup maps

```
.venv/bin/python step1_accessions.py hap --file ../maps/json/haplogroups-2016-7430.json
.venv/bin/python step2_fetch.py hap
.venv/bin/python matrix_for_published.py haplogroups
.venv/bin/python matrix_for_published.py haplogroups-african
```

The existing maps then offer measuring and "build a map from these". The files stay on this computer.

## Every human record (73,000), as published on 2026-11-28

```
.venv/bin/python step3_select.py human-all --group macro --keep-unlabelled --one-species
.venv/bin/python step3_select.py human-all-clean --group macro --keep-unlabelled --one-species --max-ambiguous 2 --min-length 16400
```

`--one-species` matters: a few records are deposited as the other DNA strand, or are nothing like the rest,
and since every axis is scaled to its farthest point they squash the whole map.
Then steps 4 to 7, comparing every pair (since 2026-11-30). The matrix of 73,107 sequences is 21 GB on
disk (about 15 minutes), and step 6 reads it in blocks (about 75 minutes on a 16 GB machine).
`--landmarks 5000` in step 5 is a much faster approximation; it is not used for published maps.

## Consistent haplogroup labels

Submitted labels are missing for most records and were made in many ways. Haplogrep 3.3.2 (tree `phylotree-fu-rcrs@1.3`,
PhyloTree 17 forensic update)
classifies every sequence the same way:

```
.venv/bin/python get_haplogrep.py                    # once; needs Java 17+
.venv/bin/python classify_haplogroups.py human-all   # writes work/human-all/haplogroups.tsv
.venv/bin/python relabel_map.py human-all <plain map>.json <new Haplogrep map>.json
.venv/bin/python step3_select.py human-all --labels haplogrep --group macro --keep-unlabelled --one-species
```

How often a sequence's nearest neighbour by k-mer distance has the same haplogroup (after step 4):

```
.venv/bin/python neighbour_haplogroups.py human-all  # writes work/human-all/neighbours.tsv, about 8 minutes
```

On 2026-11-29, of 63,426 sequences with Haplogrep quality 0.8 or better, the nearest neighbour had the identical
haplogroup for 92.6% and the same main branch for 99.8% (89.1% and 99.7% leaving out sequences with an identical
twin). The neighbours' haplogroups are Haplogrep's own calls, so this is not an independent way of labelling.

Whether a tree built from the distances has the branches of PhyloTree 17 (after step 4):

```
.venv/bin/python tree_haplogroups.py human-all  # writes work/human-all/tree/, about 25 minutes
```

On 2026-11-29, over 200 sets of about 600 sequences of different haplogroups, neighbour joining recovered on
average 73.1% of the published branches from the k-mer distance (73.0% after the Mash correction) and 75.2% from
counts of differing mutations. A branch counts only if it separates exactly the same sequences. Resampling k-mers
overstates the support: of 281 branches found in 95% or more of resamplings, 73 are not in the published tree
(mutations: 3 of 83). The reference is the 2016 tree, and the sequences' haplogroups come from Haplogrep.

### Choice of haplogroup tree (decided 2026-11-30)

Haplogrep 3 can classify with either tree. **PhyloTree 17, forensic update 1.3** is used.

| | PhyloTree 17, forensic update 1.3 (used) | Mitotree 2026.05.06 |
|---|---|---|
| Haplogroups | About 6,400 (figure for update 1.2; none found for 1.3) | 53,588 |
| Basis | The 2016 tree, plus maintained updates | A new tree from FamilyTreeDNA's project |
| Released | June 2026 | Tree dated May 2026 |
| Works with Haplogrep 3 | Yes, built in | Yes, as an add-on |
| Standing | Long-established reference | Described in a preprint; no peer-reviewed version found |
| Licence | MIT | CC BY-NC-ND 4.0: non-commercial, no derivatives |

Why: Mitotree is far more detailed, but it is open whether "no derivatives" allows publishing maps labelled
with it, and the map colours use only the broad group, which the extra depth barely affects.

To change: ask Mitotree's authors about the licence, set `TREE` in `get_haplogrep.py`, rerun
`classify_haplogroups.py` and `relabel_map.py`, and name the tree on the cards (`src/core/catalog.js`).
Point positions do not change.

Sources: [Mitotree preprint](https://www.biorxiv.org/content/10.64898/2026.05.28.728540v1.full),
[Mitotree for Haplogrep](https://github.com/genebygene/mitotree),
[forensic update tree](https://github.com/genepi/phylotree-fu-rcrs).

## Maps of many species, grouped by taxonomy

`data/taxa/<run>.json` holds the NCBI query, its date, and the groups and colours.
`step3_taxa.py` takes the place of step 3, and `step7_taxa.py` writes `maps/json/<run>.json`:

```
.venv/bin/python step1_accessions.py vertebrata-2026 --search "<the query in data/taxa/vertebrata-2026.json>"
.venv/bin/python step2_fetch.py      vertebrata-2026
.venv/bin/python step3_taxa.py       vertebrata-2026
.venv/bin/python step4_signatures.py vertebrata-2026
.venv/bin/python step5_distances.py  vertebrata-2026
.venv/bin/python step6_mds.py        vertebrata-2026
.venv/bin/python step7_taxa.py       vertebrata-2026
```

The accessions used are kept in `data/*_accessions_2026.txt` (step 1 takes them with `--file`).

**Records deposited as the other DNA strand.** A few records in NCBI are stored as the reverse complement; their 9-mers match nothing, so they land far from their relatives (found in Vertebrata 2026: 20 of 7,745). `step3_taxa.py` reads each record's feature table (`efetch rettype=ft`, no sequence; counts kept in `work/<run>/strands.json`) and, if the spec has `"strand_check": "flip"`, lists a record under `flipped` in `selected.json` when at least 10 protein genes are annotated and 60 % or more are on the complement strand; step 4 then reverses it. This fits animals whose mitochondrial genes mostly lie on one strand (vertebrates: 12 of 13); it does not hold for insects (4 of 13 is normal), fungi, plants, protists or viruses. `"strand_check": "report"` only prints the candidates (`work/<run>/strand-candidates.json`); Viruses 2026 uses it. A composition rule (more G than C) was tried and rejected: it also flags genuine genomes. Human maps are handled by `step3_select.py --one-species`.
Then add the map to `src/core/catalog.js` and run `node scripts/convert-maps.mjs`. No distance files are published.

## Method

The same as the web app: which 9-mers occur in a sequence (unknown bases removed),
distance = 1 - shared / all, then classical MDS into 5 dimensions scaled to -1..1.

`validate.py` checks distances against the plain formula, and coordinates against a published map.

## Large runs

| Sequences | Full distance matrix | How |
|---|---|---|
| up to about 40,000 | up to 6.4 GB | full, exact |
| more | too large | `step5_distances.py --landmarks 5000`: approximate placement |

Downloads stay in the data folder. Maps and distances for the local site are written to `../maps/local/` and
`../dists/local/`; git ignores both (they may be links into the data folder).

## Distances the website can use, for one species

A matrix grows with the square of the number of sequences, so the human maps use
k-mer differences instead (24 MB for 73,107 sequences):

    .venv/bin/python step8_differences.py human-all human-mtdna-2026   # writes dists/human-mtdna-2026/

The folder is named in `src/core/catalog.js` (`HUMAN`). A map finds its points in it by
accession, so one folder serves every map whose sequences are all in it. Step 8 refuses
sets too varied to gain anything, such as mixed species: those keep a matrix.

## Distances kept outside the repository (Vertebrata and Viruses 2026)

Their full matrices (7,745 and 8,036 sequences, about 300 MB of 100 x 100 blocks each) are too large for GitHub Pages. They sit in the private S3 bucket `modmaps3d-datasets` (us-east-1) behind CloudFront (`infra/`), under `<map id>/dSubMat_*.txt`, and the viewer reads one block at a time (`HOSTED` in `src/core/catalog.js`). To publish another map this way:

1. `python write_blocks.py <run> <folder>` (needs the full matrix, step 5 without `--landmarks`).
2. `AWS_PROFILE=<profile> aws s3 sync <folder> s3://modmaps3d-datasets/<map id> --content-type text/plain`.
3. Add the map id to `HOSTED`, give its catalog entry that id as its distances folder, and set `distMatrixAvailable` true.

If the files change, give the map a new id: they are cached for a year.

## The 2026 haplogroup series (17 maps)

`haplogroup_series.py` redoes the 2016 series (all haplogroups, African, Asian, Eurasian 1 to 7, H sub-groups ...). Base set: the sequences of `human-all-clean2` (up to two unknown letters, 16,400 letters or more) that Haplogrep 3.3.2 gives a haplogroup with quality 0.8 or more: 63,272. Every map is its own run (own full distance matrix and MDS, k = 9), because positions inside a subset are not those of the larger map. Not redone: the 2016 maps with k = 6, k = 8 and the chimpanzee outgroup (decided 2026-12-01).

    .venv/bin/python haplogroup_series.py prepare              # k-mer signatures all runs share (2 min)
    .venv/bin/python haplogroup_series.py build <name> ...     # `list` shows names and sizes; the 63,272-point one is last
    .venv/bin/python haplogroup_series.py export <name> ...    # rewrite a map file from its run

Measured on this Mac (16 GB): the maps up to 11,000 points take under a minute each, Eurasian 1 (40,852) a few minutes, and the 63,272-point map 48 minutes for the MDS and about 15 for the distances. Points show Haplogrep's haplogroup and quality (also where under 0.8) and the submitted haplogroup (`with_haplogrep` in `relabel_map.py`). The four human maps coloured by Haplogrep were relabelled the same way; coordinates unchanged.

## Layout experiments (dev maps)

Copies of four 2016 maps (Vertebrata, Insects/mammals/amphibians, Mammalia, Primates) placed by other methods
than MDS, listed only with `?dev=true` under "Experimental maps". They need `pip install scikit-learn umap-learn pacmap`
(not in `requirements.txt`) and read the published matrices in `dists/<folder>`.

```
.venv/bin/python tsne_map.py    ../dists/vertebrata 4322 out.json [perplexity] [seed]
.venv/bin/python smacof_map.py  ../dists/vertebrata 4322 out.json
.venv/bin/python layouts.py umap|pacmap|sammon|hyperbolic ../dists/vertebrata 4322 out.json
node ../scripts/layout-map.mjs vertebrata-2016-4322 out.json vertebrata-<method>-2026-4322 "Subphylum Vertebrata, <label>"
.venv/bin/python score_layouts.py <folder of raw files named vert-<method>.json, ...> ../src/core/layoutScores.js
```

Then add the method to `LAYOUTS` in `src/core/catalog.js` and run `node scripts/convert-maps.mjs`. Stress and rank
correlation are in the homepage table (dev only). The hyperbolic layout is shown as a radial view because the
Poincare ball squeezes every point onto its surface at the best curvature.

# Map pipeline (Python)

Builds a map from NCBI accession numbers on your own computer, for maps too large for the browser.
Each step is a script that reads and writes `work/<run>/`, so any one can be changed and run again.

## Setup

```
cd pipeline
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

Optional: `export NCBI_API_KEY=...` (free from your NCBI account) downloads about 3 times faster.

## All human mitochondrial genomes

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

Step 1 can also take a list: `--file ../maps/json/haplogroups-african.json`, or any text file of accessions.

## Method

The same as the web app: which 9-mers occur in a sequence (unknown bases removed),
distance = 1 - shared / all, then classical MDS into 5 dimensions scaled to -1..1.

`validate.py` checks distances against the plain formula, and coordinates against a published map.

## Large runs

| Sequences | Full distance matrix | How |
|---|---|---|
| up to about 40,000 | up to 6.4 GB | full, exact |
| more | too large | `step5_distances.py --landmarks 5000`: approximate placement |

Downloads and results stay in `work/`, `../maps/local/` and `../dists/local/`; git ignores all three.

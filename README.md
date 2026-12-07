# rnastructurome paper: supplementary results

Scripts and data that reproduce Supplementary Figs. S1–S4 of the nf-core/rnastructurome paper, and the numbers quoted in their legends and text. The scripts start from the pipeline's outputs (release-28 run of 2026-12-04) and the authors' published profiles. Raw reads and the pipeline runs themselves are not included.

## Run

```
pip install -r requirements.txt
./run_all.sh
```

This needs Python 3.12, git and the Arial font. `run_all.sh` first runs `fetch_data.sh`, which clones the reference structures and the dataset metadata into `data/` from their public repositories (see Data). It then rewrites every output listed below. The outputs are committed, and a clean run reproduces them exactly.

## Layout

```
run_all.sh, fetch_data.sh   run everything; fetch the data kept in other repositories
datasets.tsv                every dataset considered, and which are in the paper
lib/                        code shared by all scripts
data/                       inputs: pipeline outputs, reference structures, metadata
structures/                 the reference structures each dataset is scored on (S2–S4)
s1_outputs/                 Supplementary Fig. S1
s2_fold_defaults/           Supplementary Fig. S2
s3_accuracy/                Supplementary Fig. S3
s4_published/               Supplementary Fig. S4
supplement/                 the supplement as Word, built from the figures
```

## Figures

| Figure | What it shows | Scripts | Outputs |
|---|---|---|---|
| S1 | Pipeline outputs for human 7SL RNA (00063): IGV tracks, R2DT and ViennaRNA drawings, RDAT file; QC counts over all curated datasets | `s1_outputs/outputs.py` | `outputs.png`, `outputs_data.json` |
| S2 | Published and new NAI and DMS folding defaults | `s2_fold_defaults/before_after.py`, `pooled.py`, `refolds/plot_fixed.py`, `fold_defaults.py` | `fold_defaults.png`, `*_auroc0.7*.tsv`, `refolds/fixed_per_dataset.tsv` |
| S3 | Accuracy against standalone RNA Framework and ShapeMapper 2 | `s3_accuracy/score.py`, `accuracy.py` | `accuracy.png`, `scores.tsv`, `pairs.tsv`, `accuracy_data.json` |
| S4 | Agreement with 34 published datasets | `s4_published/datasets/*/scripts/compare.py`, `agreement.py` | `agreement_ab.png`, `agreement_c.png`, `datasets/*/results.json`, `agreement_data.json` |

`supplement/make_docx.py` builds `supplement/supplement.docx` (figures, legends, methods and results) from these. It needs python-docx.

## Steps

`run_all.sh` runs these steps in order:

1. `structures/make_rfeval.py` copies each run's rf-eval metrics into `structures/rfeval/<dataset>/`, keeping only the structures in the current reference sets.
2. `structures/pick_best_copy.py` keeps one best-covered structure per Rfam family for datasets with many copies (`best_copy_*.tsv`).
3. `structures/rfeval_all.py` writes the per-replicate coverage of every scored structure (`rfeval_coverage.tsv`).
4. The S1, S2 and S3 scripts.
5. For S4, each dataset's `compare.py` maps the published profile onto our reference and writes `results.json`. Four studies cover several datasets each (`gse106483/`, `gse275593/`, `gse279203/`, `gse310315/`), so they share one script, which writes into each dataset's folder. `agreement.py` then draws the figure.
6. The docx.

Structure rules shared by S2–S4 are in `lib/common.py`:
- reference structures at least 30% paired;
- one copy per Rfam family;
- no U snRNAs or 7SK;
- at least 70% of probe-readable bases measured in every replicate.

## Data

| Folder | Contents | Source |
|---|---|---|
| `data/release28/` | Pipeline outputs read by the scripts: rf-norm XML and WIG profiles, rf-eval metrics, run parameters, the last execution trace and MultiQC report of each dataset, and the 7SL RNA tracks and drawings | nf-core/rnastructurome release-28 run, 2026-12-04 |
| `data/references/` (fetched, not committed) | rf-eval reference structures and windows, and the reference sequences used | [RNAcentral/rnacentral-probing-references](https://github.com/RNAcentral/rnacentral-probing-references) at `cbfd57e` |
| `data/metadata/` (fetched, not committed) | Dataset curation (all curated datasets, for the QC counts in S1) | [RNAcentral/rnacentral-probing-metadata](https://github.com/RNAcentral/rnacentral-probing-metadata) at `ebb63cc` |
| `structures/readable_bases.tsv` | Bases each dataset's profiles report (A and C for DMS without four-base mode) | |
| `s1_outputs/example/` | IGV snapshot and rasterised SVGs for S1, made by `make.sh` (needs IGV 2.19.7 and Google Chrome) | |
| `s2_fold_defaults/grids/` | rf-jackknife mFMI grids, one reference structure per run: RNA Framework 2.9.8, ViennaRNA 2.7.2, the pipeline's rf-fold settings, slope 0–5.2 and intercept −2.4 to +1.2 in steps of 0.2 | EBI cluster and local |
| `s2_fold_defaults/tasks_all.tsv` | Every structure × condition unit, with its paired share, coverage and rf-eval AUROC | from the rf-eval runs |
| `s2_fold_defaults/refolds/scores.tsv` | mFMI over each reference window of whole transcripts refolded at each setting (`rf-fold -w -fw 1000 -pw 1000 -md 600 -dp -sh`, plus `-oc N -ua` with replicates) | EBI cluster and local |
| `s3_accuracy/standalone/` | Standalone RNA Framework (`rf-map -b2 -bs`, `rf-count -m`, `rf-norm -sm 3 -nm 3`, `-rb AC` for DMS) and ShapeMapper 2.3.2 (defaults, `--dms` for DMS) run on the pipeline's input reads for 00025, 00035 and 00140 | EBI cluster |
| `s4_published/datasets/*/published/` | The authors' processed profiles, as downloaded from GEO or the article's supplement (accession in the file names and in each `compare.py`) | GEO, journal supplements, RASP (00009) |
| `s4_published/r2dt/` | R2DT layouts for S4c: 5S rRNA from RNAcentral, 18S rRNA on R2DT's human SSU template | |

`datasets.tsv` lists every dataset considered. `in_paper` marks the datasets that passed QC and follow the paper's library rules; `fig2` marks those with a published profile (S4).

The grids, refolds and standalone-tool runs need RNA Framework, ViennaRNA and ShapeMapper on a cluster, so this repository holds their outputs rather than rerunning them.

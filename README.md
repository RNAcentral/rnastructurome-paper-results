# rnastructurome paper: supplementary results

Scripts and data that reproduce Supplementary Figs. S2–S4 of the nf-core/rnastructurome paper, and the numbers quoted in their legends and text. The scripts start from the release-28 outputs of nf-core/rnastructurome 2.0.0dev, run on 4 December 2026, and the authors' published profiles. Raw reads and the pipeline runs themselves are not included.

## Run

```
pip install -r requirements.txt
./run_all.sh
```

This needs Python 3.12, git and the Arial font. `run_all.sh` first runs `fetch_data.sh`, which clones the reference structures and the dataset metadata into `shared/data/` from their public repositories (see Data). It then rewrites every output listed below. The outputs are committed, and a clean run reproduces them exactly.

## Layout

```
run_all.sh, fetch_data.sh   run everything; fetch the data kept in other repositories
shared/                     everything the figures share:
  datasets.tsv              every dataset considered, and which are in the paper
  lib/                      code shared by all scripts: readers, statistics and structure rules (common.py), and
                            the genome-record comparison used by the S4 genome-route datasets (genome_compare.py)
  data/                     inputs: pipeline outputs, reference structures, metadata
  structures/               the reference structures each dataset is scored on (S2–S4)
s2_fold_defaults/           Supplementary Fig. S2
s3_accuracy/                Supplementary Fig. S3
s4_published/               Supplementary Fig. S4
```

## Figures

| Figure | What it shows | Scripts | Outputs |
|---|---|---|---|
| S2 | Published and new NAI and DMS folding defaults | `s2_fold_defaults/before_after.py`, `refolds/fixed_per_dataset.py`, `fold_defaults.py` | `fold_defaults.png`, `tuning_auroc0.7.tsv` (each dataset tuned on its own structures), `fixed_settings_auroc0.7.tsv` (pooled best and chosen setting per chemistry), `refolds/fixed_per_dataset.tsv` (whole-transcript refolds) |
| S3 | Accuracy against standalone RNA Framework and ShapeMapper 2 | `s3_accuracy/score.py`, `accuracy.py` | `accuracy.png`, `scores.tsv`, `pairs.tsv`, `accuracy_data.json` |
| S4 | Agreement with 34 published datasets | `s4_published/datasets/*/scripts/compare.py`, `agreement.py` | `agreement_ab.png`, `agreement_c.png`, `datasets/*/results.json`, `agreement_data.json` |

## Steps

`run_all.sh` runs these steps in order:

1. `shared/structures/make_rfeval.py` copies each run's rf-eval metrics into `shared/structures/rfeval/<dataset>/`, keeping only the structures in the current reference sets.
2. `shared/structures/pick_best_copy.py` keeps one best-covered structure per Rfam family for datasets with many copies (`best_copy_*.tsv`).
3. `shared/structures/rfeval_all.py` writes the per-replicate coverage of every scored structure (`rfeval_coverage.tsv`).
4. The S2 and S3 scripts.
5. For S4, each dataset's `compare.py` maps the published profile onto our reference and writes `results.json`. Four studies cover several datasets each (`gse106483/`, `gse275593/`, `gse279203/`, `gse310315/`), so they share one script, which writes into each dataset's folder. `agreement.py` then draws the figure.

Structure rules shared by S2–S4 are in `shared/lib/common.py`:
- reference structures at least 30% paired;
- one copy per Rfam family;
- no U snRNAs or 7SK;
- at least 70% of probe-readable bases measured in every replicate.

## Data

| Folder | Contents |
|---|---|
| `shared/data/release28/` | Pipeline outputs read by the scripts, from the release-28 run of 2026-12-04 (00040 from its rerun with UMI extraction and deduplication, 2026-12-07): rf-norm XML profiles, rf-eval metrics, run parameters and the last execution trace of each dataset, plus WIG tracks for 00063 and rf-fold RDAT files for 00040. 00052, 00106 and 00118 have no rf-eval windows, so they have no run parameters. |
| `shared/data/references/` (fetched, not committed) | rf-eval reference structures and windows, and the reference sequences used, from [RNAcentral/rnacentral-probing-references](https://github.com/RNAcentral/rnacentral-probing-references) at `cbfd57e` |
| `shared/data/metadata/` (fetched, not committed) | Dataset curation (organism, chemical and probing context of each dataset), from [RNAcentral/rnacentral-probing-metadata](https://github.com/RNAcentral/rnacentral-probing-metadata) at `ebb63cc` |
| `shared/structures/readable_bases.tsv` | Bases each dataset's profiles report: A and C for DMS without four-base mode, A, G and U for 00040, all four for the rest |
| `s2_fold_defaults/grids/` | rf-jackknife mFMI grids, one reference structure per run: RNA Framework 2.9.8, ViennaRNA 2.7.2, the pipeline's rf-fold settings, slope 0–5 and intercept −2.4 to +1.2 in steps of 0.2. DMS datasets are in `grids_dms2/`, the other chemistries in `grids_wide/`. |
| `s2_fold_defaults/tasks_all.tsv` | Every structure × condition unit from the rf-eval runs, with its paired share, coverage and rf-eval AUROC |
| `s2_fold_defaults/refolds/scores.tsv` | mFMI over each reference window of whole transcripts refolded at each chemistry's default and new or pooled-best setting (`rf-fold -w -fw 1000 -pw 1000 -md 600 -dp -sh`, plus `-oc N -ua` with replicates) |
| `s3_accuracy/standalone/` | Standalone RNA Framework (`rf-map -b2 -bs`, `rf-count -m`, `rf-norm -sm 3 -nm 3`, `-rb AC` for DMS) and ShapeMapper 2.3.2 (defaults, `--dms` for DMS) run on the pipeline's input reads for 00025, 00035 and 00140. For 00025 and 00140, ShapeMapper was given one copy of each scored sequence (`shapemapper_onecopy/`), as it drops reads with mapping quality below 10. |
| `s4_published/datasets/*/published/` | The authors' processed profiles, as downloaded from GEO, the article's supplement or, for 00009, RASP (accession in the file names and in each `compare.py`) |
| `s4_published/r2dt/` | R2DT layouts for S4c: 5S rRNA from RNAcentral, 18S rRNA on R2DT's human SSU template |

`shared/datasets.tsv` lists every dataset considered. `in_paper` marks the datasets that passed QC and follow the paper's library rules; `fig2` marks those with a published profile (S4).

The grids, refolds and standalone-tool runs need RNA Framework, ViennaRNA and ShapeMapper on a cluster, so this repository holds their outputs rather than rerunning them.

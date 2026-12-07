#!/usr/bin/env bash
# Regenerates every result behind Supplementary Figs. S1-S4 from data/ and the published profiles, in dependency order
set -euo pipefail
R=$(cd "$(dirname "$0")" && pwd)
step() { echo "== $*" >&2; }

step "reference structures and metadata from their repositories"
"$R/fetch_data.sh"

step "rf-eval metrics restricted to the current reference sets"
(cd "$R/rfeval" && python3 make_rfeval.py > /dev/null)

step "one best-covered structure per Rfam family"
for d in 00035 00040 00063 00071 00085 00099 00100 00139 00140; do (cd "$R/figures" && python3 pick_best_copy.py rnastruct$d > /dev/null); done

step "per-replicate coverage of every scored structure"
(cd "$R/figures" && python3 rfeval_all.py > /dev/null)

step "S4: each dataset against its published profile"
for d in 00009 00014 00025 00028 00030 00035 00063 00071 00074 00085 00099 00100 00119 00136 00139 00140; do (cd "$R/rnastruct$d" && python3 scripts/compare.py > /dev/null); done
for g in gse106483 gse279203 gse275593 gse310315; do (cd "$R/$g" && python3 scripts/compare.py > /dev/null); done
(cd "$R/rnastruct00040" && python3 scripts/compare_to_paper.py "$R/data/release28/rnastruct00040" "$R/data/references/release28/homo_sapiens/reference/homo_sapiens.small_rna.transcriptome.fa" published out > /dev/null && cp out/summary.json results.json && python3 scripts/structures.py > /dev/null)
(cd "$R/figures" && python3 claim2.py > /dev/null)

step "S1 and S3: outputs example and accuracy against standalone tools"
(cd "$R/benchmark" && python3 scripts/score.py > /dev/null)
(cd "$R/figures" && python3 fig1.py > /dev/null)

step "S2: folding defaults"
(cd "$R/jackknife" && python3 before_after.py --min-auroc 0.7 --tag _auroc0.7 > /dev/null && python3 pooled.py --min-auroc 0.7 --tag _auroc0.7 > /dev/null)
(cd "$R/jackknife/refolds" && python3 plot_fixed.py > /dev/null)
(cd "$R/figures" && python3 fold_defaults.py > /dev/null)

step "supplement.docx"
(cd "$R/supplement" && python3 make_docx.py > /dev/null)
echo "done" >&2

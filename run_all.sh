#!/usr/bin/env bash
# Regenerates every result behind Supplementary Figs. S1-S4 from data/ and the published profiles, in dependency order
set -euo pipefail
R=$(cd "$(dirname "$0")" && pwd)
step() { echo "== $*" >&2; }

step "reference structures and metadata from their repositories"
"$R/fetch_data.sh"

step "structures: rf-eval metrics, one copy per Rfam family, per-replicate coverage"
(cd "$R/structures" && python3 make_rfeval.py > /dev/null)
for d in 00035 00040 00063 00071 00085 00099 00100 00139 00140; do (cd "$R/structures" && python3 pick_best_copy.py rnastruct$d > /dev/null); done
(cd "$R/structures" && python3 rfeval_all.py > /dev/null)

step "S1: pipeline outputs for human 7SL RNA"
(cd "$R/s1_outputs" && python3 outputs.py > /dev/null)

step "S2: folding defaults"
(cd "$R/s2_fold_defaults" && python3 before_after.py --min-auroc 0.7 --tag _auroc0.7 > /dev/null && python3 pooled.py --min-auroc 0.7 --tag _auroc0.7 > /dev/null)
(cd "$R/s2_fold_defaults/refolds" && python3 plot_fixed.py > /dev/null)
(cd "$R/s2_fold_defaults" && python3 fold_defaults.py > /dev/null)

step "S3: accuracy against standalone RNA Framework and ShapeMapper 2"
(cd "$R/s3_accuracy" && python3 score.py > /dev/null && python3 accuracy.py > /dev/null)

step "S4: each dataset against its published profile"
D="$R/s4_published/datasets"
for d in 00009 00014 00025 00028 00030 00035 00063 00071 00074 00085 00099 00100 00119 00136 00139 00140; do (cd "$D/rnastruct$d" && python3 scripts/compare.py > /dev/null); done
for g in gse106483 gse279203 gse275593 gse310315; do (cd "$D/$g" && python3 scripts/compare.py > /dev/null); done
(cd "$D/rnastruct00040" && python3 scripts/compare_to_paper.py "$R/data/release28/rnastruct00040" "$R/data/references/release28/homo_sapiens/reference/homo_sapiens.small_rna.transcriptome.fa" published out > /dev/null && cp out/summary.json results.json && python3 scripts/structures.py > /dev/null)
(cd "$R/s4_published" && python3 agreement.py > /dev/null)

step "supplement.docx"
(cd "$R/supplement" && python3 make_docx.py > /dev/null)
echo "done" >&2

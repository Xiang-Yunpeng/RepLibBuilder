#!/bin/bash
# =============================================================================
# Step2 threshold sweep - produces libraries (1)(2)(3) (using only the with_repair step1_combined_raw.fa)
#
# Usage:
#   bash run_step2_sweep.sh [the species TE_lib directory]
#   With no argument it defaults to Arabidopsis. The five species can be looped over (step1 must have finished for each):
#     for sp in Arabidopsis_thaliana Oryza_sativa Drosophila_melanogaster Zea_mays Danio_rerio; do
#         bash run_step2_sweep.sh "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/$sp/TE_lib"
#     done
#
# Outputs (all under <TE_lib>/RLB/step2/with_repair/):
#   (1) no_cluster/      <- a symlink to the merged library itself (no clustering, the redundancy upper bound)
#   (2) strat_80-80-80/  <- build stratified clustering at 80-80-80
#   (3) strat_80-95-95/  <- build stratified clustering at 80-95-95
# All raw: no --filter_* of any kind is added. -m is not passed (the built-in default dictionary of build is used).
# =============================================================================

set -euo pipefail

RLB="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/RepLibBuilder.py"

# The species TE_lib directory (first argument; defaults to Arabidopsis)
TE_LIB="${1:-/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Arabidopsis_thaliana/TE_lib}"

MERGED="$TE_LIB/RLB/step1/with_repair/03.merge_db/step1_combined_raw.fa"
OUT="$TE_LIB/RLB/step2/with_repair"
THREADS=24

# Input check
[[ -s "$MERGED" ]] || { echo "ERROR: merged library not found (has step1 finished for this species?): $MERGED"; exit 1; }
mkdir -p "$OUT/no_cluster"

echo "=== Species: $(basename "$(dirname "$TE_LIB")") ==="
echo "Input: $MERGED"
echo ""

# --- (1) no clustering = the merged library itself (symlinked into no_cluster/) ---
ln -sf "$MERGED" "$OUT/no_cluster/$(basename "$MERGED")"
echo "(1) no_cluster : symlink -> $OUT/no_cluster/$(basename "$MERGED")"

# --- (2) stratified 80-80-80 ---
echo ">>> (2) build stratified 80-80-80 ..."
python "$RLB" build -i "$MERGED" -o "$OUT/strat_80-80-80" -t "$THREADS" -c 0.8 -aL 0.8 -aS 0.8

# --- (3) stratified 80-95-95 ---
echo ">>> (3) build stratified 80-95-95 ..."
python "$RLB" build -i "$MERGED" -o "$OUT/strat_80-95-95" -t "$THREADS" -c 0.8 -aL 0.95 -aS 0.95

# --- Quick look at the sequence counts (the first glance for dimension D; if the final library names differ, confirm with ls) ---
echo ""
echo "----------------- Sequence-count overview (first pass at D) -----------------"
echo "(1) no_cluster : $(grep -c '^>' "$MERGED")"
F2=$(find "$OUT/strat_80-80-80" -name 'step2_clustered_final.fa' 2>/dev/null | head -1 || true)
F3=$(find "$OUT/strat_80-95-95" -name 'step2_clustered_final.fa' 2>/dev/null | head -1 || true)
[[ -n "$F2" ]] && echo "(2) 80-80-80   : $(grep -c '^>' "$F2")  ($F2)" || echo "(2) step2_clustered_final.fa not found, please ls $OUT/strat_80-80-80"
[[ -n "$F3" ]] && echo "(3) 80-95-95   : $(grep -c '^>' "$F3")  ($F3)" || echo "(3) step2_clustered_final.fa not found, please ls $OUT/strat_80-95-95"
echo ""
echo "Done. Next: compute D (sequence count / total bases / redundancy) and A (alignment against this species gold standard) for these three libraries."

#!/bin/bash
# =============================================================================
# Stage-2 main-figure library [1/4]  repair_cluster = repair (TEsorter) + stratified clustering
#   = RLB-full / hero-raw -- the RLB library that represents the method in the main figure
# Already available (produced by step2 with_repair, stratified 80-80-80); this script only copies the finished library into libs/, it does not re-run anything.
# Species: Drosophila_melanogaster
# =============================================================================
set -euo pipefail

BASE="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Drosophila_melanogaster/TE_lib"

# Input (already available): stratified RLB build result (repair arm, 80-80-80)
SRC="$BASE/RLB/step2/with_repair/strat_80-80-80/02.cluster/step2_clustered_final.fa"
# Output: the clean finished library inside this library subdirectory
LIB="$BASE/RLB/libs/repair_cluster/Dm_repair_cluster.fa"

[[ -s "$SRC" ]] || { echo "ERROR: RLB-full finished library not found: $SRC"; exit 1; }
cp -f "$SRC" "$LIB"
echo "[Dm repair_cluster] $(grep -c '^>' "$LIB") seqs -> $LIB"

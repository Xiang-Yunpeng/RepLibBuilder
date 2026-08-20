#!/bin/bash
# =============================================================================
# Stage-2 main-figure library [3/4]  norepair_cluster = no repair + stratified clustering
#   run a stratified RLB build on the bare merged library (cat_merged, no TEsorter repair), @ 80-80-80
#   Note: cat_merged carrying no EDTA_/HiTE_/RM2_ prefixes is fine -- the dictionary is idempotent at the class level (1666 runs tested, 0 violations)
# Species: Drosophila_melanogaster
# =============================================================================
source /home/xiangyunpeng/anaconda3/etc/profile.d/conda.sh
conda activate repeat
set -euo pipefail

RLB="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/RepLibBuilder.py"
BASE="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Drosophila_melanogaster/TE_lib"

# Input: bare unrepaired merged library (EDTA/HiTE/RM2 simply cat'ed together)
IN="$BASE/RLB/step1/without_repair/cat_merged.fa"
OUTDIR="$BASE/RLB/step2/without_repair/strat_80-80-80"
LIB="$BASE/RLB/libs/norepair_cluster/Dm_norepair_cluster.fa"

[[ -s "$IN" ]] || { echo "ERROR: unrepaired merged library not found: $IN"; exit 1; }
python "$RLB" build -i "$IN" -o "$OUTDIR" -t 24 -c 0.8 -aL 0.8 -aS 0.8
cp -f "$OUTDIR/02.cluster/step2_clustered_final.fa" "$LIB"
echo "[Dm norepair_cluster] $(grep -c '^>' "$LIB") seqs -> $LIB"

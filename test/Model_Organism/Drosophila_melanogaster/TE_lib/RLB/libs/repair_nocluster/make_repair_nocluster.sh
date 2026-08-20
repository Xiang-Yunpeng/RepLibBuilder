#!/bin/bash
# =============================================================================
# Stage-2 main-figure library [2/4]  repair_nocluster = repair (TEsorter) + no stratification (--no_stratify)
#   build --no_stratify: the 8 TE classes go into a single CD-HIT pool (non-TE entries are still held aside), @ 80-80-80
# Species: Drosophila_melanogaster
# =============================================================================
source /home/xiangyunpeng/anaconda3/etc/profile.d/conda.sh
conda activate repeat
set -euo pipefail

RLB="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/RepLibBuilder.py"
BASE="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Drosophila_melanogaster/TE_lib"

# Input: merged library from the repair arm (EDTA_/HiTE_/RM2_ prefixes already added, already repaired by TEsorter)
IN="$BASE/RLB/step1/with_repair/03.merge_db/step1_combined_raw.fa"
# build output directory (canonical step2 location, keeps the full 01.filter/02.cluster provenance)
OUTDIR="$BASE/RLB/step2/with_repair/nostrat_80-80-80"
# Where the finished library lands
LIB="$BASE/RLB/libs/repair_nocluster/Dm_repair_nocluster.fa"

[[ -s "$IN" ]] || { echo "ERROR: repaired merged library not found: $IN"; exit 1; }
python "$RLB" build -i "$IN" -o "$OUTDIR" -t 24 -c 0.8 -aL 0.8 -aS 0.8 --no_stratify
cp -f "$OUTDIR/02.cluster/step2_clustered_final.fa" "$LIB"
echo "[Dm repair_nocluster] $(grep -c '^>' "$LIB") seqs -> $LIB"

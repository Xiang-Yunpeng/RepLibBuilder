#!/bin/bash
# RepLibBuilder Step 2 (build) -- Arabidopsis, five sources
# The input is step1_combined_raw.fa, the pooled output of Step 1
#
# Activate the environment before running:
#   source /home/xiangyunpeng/anaconda3/etc/profile.d/conda.sh && conda activate repeat

set -e

RLB="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/RepLibBuilder.py"
BASE="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB/Arabidopsis/1_RLB"

IN="$BASE/step1/step1_result/03.merge_db/step1_combined_raw.fa"
OUT="$BASE/step2/step2_result"

if [ -n "$(ls -A "$OUT" 2>/dev/null)" ]; then
    echo "ERROR: output directory is not empty"
    echo "      $OUT"
    echo "      the old results are already backed up as a whole directory in Full_RLB.bak_20260813"
    echo "      confirm that, then empty this directory and run again"
    exit 1
fi

mkdir -p "$OUT"

python "$RLB" build \
    -i "$IN" \
    -o "$OUT" \
    --dedup_unknown \
    -c 0.8 \
    -aL 0.8 \
    -aS 0.8 \
    -t 8

echo "Step 2 finished, final library in: $OUT/02.cluster/"

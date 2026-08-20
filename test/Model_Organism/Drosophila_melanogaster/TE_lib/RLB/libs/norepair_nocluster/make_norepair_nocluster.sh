#!/bin/bash
# =============================================================================
# Stage-2 main-figure library [4/4]  norepair_nocluster = no repair + no stratification (--no_stratify)
#   run RLB build --no_stratify on the bare merged library (cat_merged), @ 80-80-80 -- the naive corner of the 2x2
#   Note: cat_merged carrying no prefixes is fine -- the dictionary is idempotent at the class level (1666 runs tested, 0 violations)
# Species: Drosophila_melanogaster
# =============================================================================
source /home/xiangyunpeng/anaconda3/etc/profile.d/conda.sh
conda activate repeat
set -euo pipefail

RLB="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/RepLibBuilder.py"
BASE="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Drosophila_melanogaster/TE_lib"

IN="$BASE/RLB/step1/without_repair/cat_merged.fa"
OUTDIR="$BASE/RLB/step2/without_repair/nostrat_80-80-80"
LIB="$BASE/RLB/libs/norepair_nocluster/Dm_norepair_nocluster.fa"

[[ -s "$IN" ]] || { echo "ERROR: unrepaired merged library not found: $IN"; exit 1; }
python "$RLB" build -i "$IN" -o "$OUTDIR" -t 24 -c 0.8 -aL 0.8 -aS 0.8 --no_stratify
cp -f "$OUTDIR/02.cluster/step2_clustered_final.fa" "$LIB"
echo "[Dm norepair_nocluster] $(grep -c '^>' "$LIB") seqs -> $LIB"

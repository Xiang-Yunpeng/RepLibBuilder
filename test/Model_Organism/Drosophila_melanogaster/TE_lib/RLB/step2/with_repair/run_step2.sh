#!/bin/bash
# RLB Step2 threshold sweep -- fruit fly -- using only the with_repair merged library

RLB="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/RepLibBuilder.py"
BASE="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Drosophila_melanogaster/TE_lib"
MERGED="$BASE/RLB/step1/with_repair/03.merge_db/step1_combined_raw.fa"
OUT="$BASE/RLB/step2/with_repair"

mkdir -p "$OUT/no_cluster"
ln -sf "$MERGED" "$OUT/no_cluster/step1_combined_raw.fa"                                   # (1) no clustering

python "$RLB" build -i "$MERGED" -o "$OUT/strat_80-80-80" -t 24 -c 0.8 -aL 0.8  -aS 0.8    # (2)
python "$RLB" build -i "$MERGED" -o "$OUT/strat_80-95-95" -t 24 -c 0.8 -aL 0.95 -aS 0.95   # (3)

echo "Done."

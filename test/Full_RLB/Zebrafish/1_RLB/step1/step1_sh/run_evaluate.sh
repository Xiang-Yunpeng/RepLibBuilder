#!/bin/bash
# RepLibBuilder Step 1 (evaluate) -- zebrafish, five sources
# Five sources = Repbase + Dfam + HiTE + EDTA + RM2
#
# The three de novo sources use each tool's raw output, not the .normalized.fa files under TE_lib/
# Those have had their labels pre-normalized by the external script normalize_te_classif.py, which distorts the left-hand end of the Sankey diagram
# Entry counts are identical either way (HiTE 4029 / EDTA 8031 / RM2 2666), the difference is only in the header labels
#
# tax_id 7955 falls in Dfam partition 4
# Before running, use 0_check/check_dfam.sh to confirm the partition is in place; a missing partition raises no error, it just silently returns fewer entries
#
# Activate the environment before running:
#   source /home/xiangyunpeng/anaconda3/etc/profile.d/conda.sh && conda activate repeat

set -e

RLB="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/RepLibBuilder.py"
BASE="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test"

REPBASE="$BASE/Full_RLB/Zebrafish/1_RLB/step1/step1_sh/Repbase_zebrafish.fa"
DFAM_DB="/data02/xiangyunpeng/Database/Dfam"
TAX_ID=7955

HITE="$BASE/Model_Organism/Danio_rerio/3_HiTE_mask/1_HiTE/HiTE_result/all_TE.fa"
EDTA="$BASE/Model_Organism/Danio_rerio/4_EDTA_mask/1_EDTA/EDTA_result/Danio_rerio_normalized.fa.mod.EDTA.TElib.fa"
RM2="$BASE/Model_Organism/Danio_rerio/5_RM2_mask/1_RM2/1_build_db/build_db_result/Danio_rerio_db-families.fa"

OUT="$BASE/Full_RLB/Zebrafish/1_RLB/step1/step1_result"

if [ -n "$(ls -A "$OUT" 2>/dev/null)" ]; then
    echo "ERROR: output directory is not empty, old results would get mixed in with the new ones"
    echo "      $OUT"
    echo "      the old results are already backed up as a whole directory in Full_RLB.bak_20260813"
    echo "      confirm that, then empty this directory and run again"
    exit 1
fi

mkdir -p "$OUT"

python "$RLB" evaluate \
    --repbase "$REPBASE" \
    --dfam_db "$DFAM_DB" \
    --tax_id "$TAX_ID" \
    --dfam_curation all \
    --hite "$HITE" \
    --edta "$EDTA" \
    --rm2 "$RM2" \
    -o "$OUT" \
    -t 8 \
    -db rexdb-metazoa

echo "Step 1 finished, results in: $OUT"

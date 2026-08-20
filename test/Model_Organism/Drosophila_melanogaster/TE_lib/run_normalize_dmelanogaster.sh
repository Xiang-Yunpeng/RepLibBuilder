#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Normalize the four Drosophila melanogaster TE libraries (Public / EDTA / HiTE / RM2)
# using the RepLibBuilder canonical dictionary. Writes normalized FASTA outputs.
#
#   Public --> Global rules only (validated: covers MCTE's labels fully)
#   EDTA / HiTE / RM2 --> their own section + Global fallback
#
# Usage:
#   bash run_normalize_dmelanogaster.sh
# ---------------------------------------------------------------------------
set -euo pipefail

# ---- fixed paths ----
SCRIPT="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/normalize_te_classif.py"
RULES="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/modules/rating_module/te_mapping_rules.tsv"

PUBLIC="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Public/MCTE_renamed.fasta"
EDTA="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Drosophila_melanogaster/4_EDTA_mask/1_EDTA/EDTA_result/Drosophila_melanogaster.fa.mod.EDTA.TElib.fa"
HITE="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Drosophila_melanogaster/3_HiTE_mask/1_HiTE/HiTE_result/all_TE.fa"
RM2="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Drosophila_melanogaster/5_RM2_mask/1_RM2/1_build_db/build_db_result/Drosophila_melanogaster_db-families.fa"

OUTDIR="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Drosophila_melanogaster/TE_lib"

# ---- sanity check: all inputs present ----
for f in "$SCRIPT" "$RULES" "$PUBLIC" "$EDTA" "$HITE" "$RM2"; do
    [ -e "$f" ] || { echo "[error] missing: $f" >&2; exit 1; }
done

python "$SCRIPT" \
    --rules  "$RULES" \
    --public "$PUBLIC" \
    --edta   "$EDTA" \
    --hite   "$HITE" \
    --rm2    "$RM2" \
    --outdir "$OUTDIR"

echo
echo "[*] Done. Normalized FASTA + report under: $OUTDIR"
echo "      Public/MCTE_renamed.normalized.fa"
echo "      EDTA/Drosophila_melanogaster.fa.mod.EDTA.TElib.normalized.fa"
echo "      HiTE/all_TE.normalized.fa"
echo "      RM2/Drosophila_melanogaster_db-families.normalized.fa"
echo "      mapping_report.tsv"

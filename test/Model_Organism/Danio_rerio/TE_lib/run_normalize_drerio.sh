#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Normalize the four Danio rerio TE libraries (Public / EDTA / HiTE / RM2)
# using the RepLibBuilder canonical dictionary. Writes normalized FASTA outputs.
#
#   Public --> RAW Repbase library (Repbase_zebra_fixed.fa), so it is routed
#              through the dictionary's Repbase block first, then the Global
#              catch-all  ( --public-source Repbase ).
#   EDTA / HiTE / RM2 --> their own section + Global fallback.
#
# REQUIRES the updated normalize_te_classif.py (the one that supports
# --public-source). Its default is still 'Global', so it is a safe drop-in
# replacement for the previous script and does not change the other species.
#
# Usage:
#   bash run_normalize_drerio.sh
# ---------------------------------------------------------------------------
set -euo pipefail

# ---- fixed paths ----
SCRIPT="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/normalize_te_classif.py"
RULES="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/modules/rating_module/te_mapping_rules.tsv"

PUBLIC="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Public/Repbase_zebra_fixed.fa"
EDTA="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Danio_rerio/4_EDTA_mask/1_EDTA/EDTA_result/Danio_rerio_normalized.fa.mod.EDTA.TElib.fa"
HITE="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Danio_rerio/3_HiTE_mask/1_HiTE/HiTE_result/all_TE.fa"
RM2="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Danio_rerio/5_RM2_mask/1_RM2/1_build_db/build_db_result/Danio_rerio_db-families.fa"

OUTDIR="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Danio_rerio/TE_lib"

# ---- sanity check: all inputs present ----
for f in "$SCRIPT" "$RULES" "$PUBLIC" "$EDTA" "$HITE" "$RM2"; do
    [ -e "$f" ] || { echo "[error] missing: $f" >&2; exit 1; }
done

# ---- guard: make sure the script supports --public-source ----
if ! python "$SCRIPT" --help 2>&1 | grep -q -- "--public-source"; then
    echo "[error] $SCRIPT does not support --public-source." >&2
    echo "        Replace it with the updated normalize_te_classif.py first." >&2
    exit 1
fi

python "$SCRIPT" \
    --rules         "$RULES" \
    --public        "$PUBLIC" \
    --public-source Repbase \
    --edta          "$EDTA" \
    --hite          "$HITE" \
    --rm2           "$RM2" \
    --outdir        "$OUTDIR"

echo
echo "[*] Done. Normalized FASTA + report under: $OUTDIR"
echo "      Public/Repbase_zebra_fixed.normalized.fa   (routed via Repbase block)"
echo "      EDTA/Danio_rerio_normalized.fa.mod.EDTA.TElib.normalized.fa"
echo "      HiTE/all_TE.normalized.fa"
echo "      RM2/Danio_rerio_db-families.normalized.fa"
echo "      mapping_report.tsv"

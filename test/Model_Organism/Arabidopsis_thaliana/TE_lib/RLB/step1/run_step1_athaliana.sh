#!/bin/bash
# =============================================================================
# RepLibBuilder benchmark - Step1 (Arabidopsis, Arabidopsis thaliana)
#
# Only the three de novo libraries are used (EDTA / HiTE / RM2); Repbase / Dfam are not added,
# so that the comparison against the single-tool baselines (EDTA/HiTE/RM2) stays fair.
#
#   with_repair    = goes through RLB evaluate (TEsorter domain diagnosis + dual-track scoring + repair)
#                    -> feeds downstream (1) no clustering / (2) 80-80-80 / (3) 80-95-95 / (4) non-stratified / hero
#   without_repair = the three libraries are simply cat-merged (no diagnosis, no repair, no redundancy removal)
#                    -> feeds downstream (5) the repair ablation and (6) the naive merge (the two only diverge at step2)
# =============================================================================

set -euo pipefail

# ---- 0. Software path ----
REPLIB_BUILDER="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/RepLibBuilder.py"

# ---- 1. The three de novo libraries (already normalized) ----
BASE="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Arabidopsis_thaliana/TE_lib"
EDTA_FA="$BASE/EDTA/Arabidopsis_thaliana.fa.mod.EDTA.TElib.normalized.fa"
HITE_FA="$BASE/HiTE/all_TE.normalized.fa"
RM2_FA="$BASE/RM2/Arabidopsis_thaliana_db-families.normalized.fa"

# ---- 2. Output directories ----
OUT_REPAIR="$BASE/RLB/step1/with_repair"
OUT_NOREPAIR="$BASE/RLB/step1/without_repair"
mkdir -p "$OUT_REPAIR" "$OUT_NOREPAIR"

# ---- 3. Run parameters ----
THREADS=24
TE_DB="rexdb-plant"   # ★ Arabidopsis is a plant -> the plant database is mandatory here; the rexdb-metazoa used in the catfish run would be wrong
                      #   (RLB evaluate also defaults to rexdb-metazoa, so it must be overridden explicitly here)

# ---- Check that the inputs exist (so a mistyped path is not discovered halfway through) ----
for f in "$EDTA_FA" "$HITE_FA" "$RM2_FA"; do
    [[ -s "$f" ]] || { echo "ERROR: file missing or empty: $f"; exit 1; }
done

# =============================================================================
# A. with_repair -- run RLB evaluate
# =============================================================================
echo ">>> [with_repair] Running RLB evaluate (TEsorter db=$TE_DB, threads=$THREADS) ..."
python "$REPLIB_BUILDER" evaluate \
    --hite "$HITE_FA" \
    --edta "$EDTA_FA" \
    --rm2  "$RM2_FA" \
    -o "$OUT_REPAIR" \
    -t "$THREADS" \
    -db "$TE_DB"
echo ">>> [with_repair] Done. Output directory: $OUT_REPAIR"
echo ""

# =============================================================================
# B. without_repair -- simply cat-merge the three libraries
# =============================================================================
echo ">>> [without_repair] cat-merging the three de novo libraries ..."
CAT_FA="$OUT_NOREPAIR/cat_merged.fa"
cat "$EDTA_FA" "$HITE_FA" "$RM2_FA" > "$CAT_FA"

# The commonest pitfall of a cat merge: sequences from different tools sharing a name, which breaks CD-HIT / RepeatMasker downstream.
echo "    Total sequences after merging: $(grep -c '^>' "$CAT_FA")"
DUP=$(grep '^>' "$CAT_FA" | sort | uniq -d || true)
if [[ -n "$DUP" ]]; then
    echo "    WARNING: duplicate headers detected (this will break downstream; tool prefixes must be added during the normalize stage):"
    echo "$DUP" | head
else
    echo "    OK: no duplicate headers, safe to go straight to step2"
fi
echo ">>> [without_repair] Done. Output: $CAT_FA"

echo "-------------------------------------------------------"
echo "Step1 finished."
echo "  with_repair    -> $OUT_REPAIR"
echo "  without_repair -> $CAT_FA"

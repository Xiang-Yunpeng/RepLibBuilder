#!/usr/bin/env bash
# RepLibBuilder Dimension E (evalE) - BM_HiTE reciprocal length-coverage overlap
# Usage:  bash run_evalE.sh
#
# For every model organism, runs evalE.py on the GENOME-masked RepeatMasker .out
# of each library (the SAME .out files dimension B uses - NO RepeatMasker re-run),
# then draws TWO combined multi-species figures (project 4+4 convention):
#   * CORE     (main)       : HiTE / EDTA / RM2 / RLB  (RLB = repair_cluster)
#   * ABLATION (supplement) : the RLB 2x2 variants  full / rep / clu / raw
# Public (1_Public) is the GOLD standard, never a bar.
#
# Auto-skip: a species with no gold .out, or a library with no .out, is skipped
# and auto-included later once the .out appears (no edit needed). The Python
# STRICT guard aborts the FIGURE loudly if a drawn species is missing a lib.
set -uo pipefail
# NOTE: no 'set -e' -- one species/library failing must not abort the batch.

# ============================== CONFIG ========================================
WORK=/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Model_Organism/Work
EVALE=${WORK}/2_eval/5_evalE/evalE.py

LIBDIR=${WORK}/1_TE_lib            # inputs : <method>/<species>/<genome>.fa.out
EVALDIR=${WORK}/2_eval/5_evalE     # outputs root
DATADIR=${EVALDIR}/1_data          # per-species TSVs
PLOTDIR=${EVALDIR}/2_plotting      # CORE + ABLATION figures

SPECIES=(Arabidopsis_thaliana Danio_rerio Drosophila_melanogaster Oryza_sativa Zea_mays)
GOLD_SUBDIR=1_Public

# KEY:subdir. KEY = filesystem-safe label written to the TSV (internal key).
TEST_METHODS=(
  HiTE:2_HiTE
  EDTA:3_EDTA
  RM2:4_RM2
  repair_cluster:5_repair_cluster       # +repair +cluster = RLB-full ("RLB"/"full")
  repair_nocluster:6_repair_nocluster   # +repair -cluster = repair-only ("rep")
  norepair_cluster:7_norepair_cluster   # -repair +cluster = cluster-only ("clu")
  norepair_nocluster:8_norepair_nocluster # -repair -cluster = naive merge ("raw")
)

# the two 4+4 figures: internal keys (paths) vs cosmetic legend labels
CORE_LIBS="HiTE,EDTA,RM2,repair_cluster"
CORE_DISPLAY="repair_cluster=RLB"
ABLA_LIBS="repair_cluster,repair_nocluster,norepair_cluster,norepair_nocluster"
ABLA_DISPLAY="repair_cluster=full,repair_nocluster=rep,norepair_cluster=clu,norepair_nocluster=raw"
# ==============================================================================

[ -f "$EVALE" ] || { echo "ERROR: evalE.py not found: $EVALE" >&2; exit 1; }
[ -d "$LIBDIR" ] || { echo "ERROR: input dir not found: $LIBDIR" >&2; exit 1; }
mkdir -p "$DATADIR" "$PLOTDIR"

# Resolve the genome .out for a method/species. Tries <sp>.fa.out first, then the
# single *.fa.out in that dir (handles Zea_mays_normalized.fa.out). Globs
# *.fa.out only - never grabs the bare .fa library. Prints "" if none.
find_out() {
  local sub=$1 sp=$2 hit
  hit=$(ls "${LIBDIR}/${sub}/${sp}/${sp}.fa.out" 2>/dev/null | head -n1)
  [ -z "$hit" ] && hit=$(ls "${LIBDIR}/${sub}/${sp}/"*.fa.out 2>/dev/null | head -n1)
  printf '%s' "$hit"
}

PLOTTED=()

echo "==================== Dimension E (BM_HiTE) batch ===================="
for SP in "${SPECIES[@]}"; do
  echo
  echo ">>> ${SP}"

  GOLD=$(find_out "$GOLD_SUBDIR" "$SP")
  if [ -z "$GOLD" ] || [ ! -f "$GOLD" ]; then
    echo "    [skip] gold .out not found under ${LIBDIR}/${GOLD_SUBDIR}/${SP}/"
    continue
  fi

  TEST_ARGS=()
  FOUND=()
  for entry in "${TEST_METHODS[@]}"; do
    label=${entry%%:*}
    sub=${entry#*:}
    out=$(find_out "$sub" "$SP")
    if [ -n "$out" ] && [ -f "$out" ]; then
      TEST_ARGS+=("${label}=${out}")
      FOUND+=("$label")
    fi
  done
  if [ "${#TEST_ARGS[@]}" -eq 0 ]; then
    echo "    [skip] no test .out found under ${LIBDIR}/*/${SP}/"
    continue
  fi
  echo "    gold : $GOLD"
  echo "    tests: ${FOUND[*]}"

  OUT="${DATADIR}/${SP}"
  mkdir -p "$OUT"
  if python3 "$EVALE" --gold "$GOLD" --test "${TEST_ARGS[@]}" \
        --outdir "$OUT" --name "$SP"; then
    PLOTTED+=("${SP}=${OUT}")
  else
    echo "    [warn] evalE.py failed for ${SP}; left out of the figure" >&2
  fi
done

echo
if [ "${#PLOTTED[@]}" -eq 0 ]; then
  echo "No species produced results; nothing to plot." >&2
  exit 1
fi

CORE_FIG="${PLOTDIR}/Fig_moduleE_core_allspecies.png"
ABLA_FIG="${PLOTDIR}/Fig_moduleE_ablation_allspecies.png"

echo ">>> CORE figure (HiTE/EDTA/RM2/RLB) : ${#PLOTTED[@]} species"
CORE_OK=0
if python3 "$EVALE" --plot-multi "${PLOTTED[@]}" \
     --libs "$CORE_LIBS" --display "$CORE_DISPLAY" \
     --out "$CORE_FIG" && [ -f "$CORE_FIG" ]; then
  CORE_OK=1
else
  echo "  [FAIL] CORE figure NOT produced (STRICT abort or plot error)." >&2
fi

echo ">>> ABLATION figure (full/rep/clu/raw) : ${#PLOTTED[@]} species"
ABLA_OK=0
if python3 "$EVALE" --plot-multi "${PLOTTED[@]}" \
     --libs "$ABLA_LIBS" --display "$ABLA_DISPLAY" \
     --out "$ABLA_FIG" && [ -f "$ABLA_FIG" ]; then
  ABLA_OK=1
else
  echo "  [FAIL] ABLATION figure NOT produced (STRICT abort or plot error)." >&2
fi

echo
echo "Done (CORE=$([ $CORE_OK -eq 1 ] && echo ok || echo FAILED), ABLATION=$([ $ABLA_OK -eq 1 ] && echo ok || echo FAILED))."
echo "  per-species TSVs : ${DATADIR}/<species>/{evalE_recovery_tiers.tsv, evalE_bmhite_metrics.tsv, evalE_nonTE_filter_audit.tsv}"
[ $CORE_OK -eq 1 ] && echo "  CORE figure      : ${CORE_FIG%.png}.{png,pdf}"
[ $ABLA_OK -eq 1 ] && echo "  ABLATION figure  : ${ABLA_FIG%.png}.{png,pdf}"
if [ $CORE_OK -ne 1 ] || [ $ABLA_OK -ne 1 ]; then
  echo "One or more figures were NOT produced (see [FAIL] above)." >&2
  exit 1
fi

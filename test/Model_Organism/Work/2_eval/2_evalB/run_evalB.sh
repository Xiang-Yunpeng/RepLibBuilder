#!/usr/bin/env bash
# RepLibBuilder Module B  -  base-level evaluation runner (all model organisms)
# Usage:  bash run_evalB.sh
#
# Loops over every model organism, runs Module B for each species whose .out
# files are present, then draws TWO combined multi-species figures (the project's
# 4+4 convention):
#   * CORE     (main)       : HiTE / EDTA / RM2 / RLB  (RLB = RLB-full = repair_cluster)
#   * ABLATION (supplement) : the RLB 2x2 variants  full / rep / clu / raw
# Public (1_Public) is the GOLD standard, never a bar.
#
# Anything not ready yet is auto-skipped now and auto-included later WITHOUT
# editing this script:
#   * a species before its genome is masked  -> no .out -> skipped
#   * an RLB variant before its library is built -> no .out -> skipped
# Once those .out files appear, just re-run this same script.
set -uo pipefail
# NOTE: 'set -e' is intentionally NOT used -- one species/method failing must not
# abort the whole batch.

# ============================== CONFIG ========================================
WORK=/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Work
EVALB=${WORK}/2_eval/2_evalB/evalB.py

LIBDIR=${WORK}/1_TE_lib            # inputs : <method>/<species>/<species>.fa.out
EVALDIR=${WORK}/2_eval/2_evalB     # outputs root
FAIDIR=${EVALDIR}/0_fai            # genome .fai per species (for exact TN)
DATADIR=${EVALDIR}/1_data          # per-species summary / audit TSVs
PLOTDIR=${EVALDIR}/2_plotting      # CORE + ABLATION figures

# All model organisms. The species sub-dir name is used for the path; the .out
# basename is resolved by glob (find_out) since e.g. Zea_mays/ holds
# Zea_mays_normalized.fa.out. A species with no .out yet is simply skipped.
SPECIES=(Arabidopsis_thaliana Danio_rerio Drosophila_melanogaster Oryza_sativa Zea_mays)

# Gold (ground truth) library subdir under 1_TE_lib.
GOLD_SUBDIR=1_Public

# Test libraries computed for EVERY species = the 3 de novo tools + the 4 RLB
# 2x2 variants (7 libs). "KEY:subdir" -- the LABEL written to the summary TSV is
# the filesystem-safe KEY (= the RM output dir name); the two figures below pick
# the CORE/ABLATION subsets from these keys and relabel them cosmetically. A
# method is included for a species ONLY if its .out exists.
#   2_HiTE 3_EDTA 4_RM2                                     -> de novo tools
#   5_repair_cluster  = +repair +cluster = RLB-full (RLB / "full")
#   6_repair_nocluster= +repair -cluster = repair-only     ("rep")
#   7_norepair_cluster= -repair +cluster = cluster-only    ("clu")
#   8_norepair_nocluster=-repair -cluster= naive merge     ("raw")
TEST_METHODS=(
  HiTE:2_HiTE
  EDTA:3_EDTA
  RM2:4_RM2
  repair_cluster:5_repair_cluster
  repair_nocluster:6_repair_nocluster
  norepair_cluster:7_norepair_cluster
  norepair_nocluster:8_norepair_nocluster
)

# ---- the two 4+4 figures: internal keys (paths) vs cosmetic legend labels -----
# CORE (main) figure -- 3 de novo tools + RLB-full shown as "RLB".
CORE_LIBS="HiTE,EDTA,RM2,repair_cluster"
CORE_DISPLAY="repair_cluster=RLB"
# ABLATION (supplement) figure -- the RLB 2x2 factorial.
ABLA_LIBS="repair_cluster,repair_nocluster,norepair_cluster,norepair_nocluster"
ABLA_DISPLAY="repair_cluster=full,repair_nocluster=rep,norepair_cluster=clu,norepair_nocluster=raw"
# ==============================================================================

[ -f "$EVALB" ] || { echo "ERROR: evalB.py not found: $EVALB" >&2; exit 1; }
[ -d "$LIBDIR" ] || { echo "ERROR: input dir not found: $LIBDIR" >&2; exit 1; }
mkdir -p "$DATADIR" "$PLOTDIR"

# Resolve a species' .fai. Tries <sp>.fa.fai first, then any <sp>*.fai
# (handles e.g. Zea_mays_normalized.fa.fai). Prints empty string if none found.
find_fai() {
  local sp=$1 hit
  hit=$(ls "${FAIDIR}/${sp}.fa.fai" 2>/dev/null | head -n1)
  [ -z "$hit" ] && hit=$(ls "${FAIDIR}/${sp}"*.fai 2>/dev/null | head -n1)
  printf '%s' "$hit"
}

# Resolve the RepeatMasker .out for a method/species. Tries <sp>.fa.out first,
# then the single *.fa.out in that dir (handles e.g. Zea_mays_normalized.fa.out;
# the gold and every test library are masked on the SAME genome, so the basename
# is identical across methods). Globs *.fa.out only -- never grabs the bare .fa
# library. Prints empty string if none found. Do NOT hardcode <sp>.fa.out.
find_out() {
  local sub=$1 sp=$2 hit
  hit=$(ls "${LIBDIR}/${sub}/${sp}/${sp}.fa.out" 2>/dev/null | head -n1)
  [ -z "$hit" ] && hit=$(ls "${LIBDIR}/${sub}/${sp}/"*.fa.out 2>/dev/null | head -n1)
  printf '%s' "$hit"
}

PLOTTED=()   # "Species=dir" tokens fed to --plot-multi (only species that ran)

echo "==================== Module B batch ===================="
for SP in "${SPECIES[@]}"; do
  echo
  echo ">>> ${SP}"

  GOLD=$(find_out "$GOLD_SUBDIR" "$SP")
  if [ -z "$GOLD" ] || [ ! -f "$GOLD" ]; then
    echo "    [skip] gold .out not found under ${LIBDIR}/${GOLD_SUBDIR}/${SP}/"
    continue
  fi

  # Collect the test methods that actually have a .out for this species.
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

  # Genome .fai for exact TN (optional -- Sens/Prec/F1 do NOT depend on it).
  GENOME_ARG=()
  FAI=$(find_fai "$SP")
  if [ -n "$FAI" ]; then
    echo "    fai  : $FAI"
    GENOME_ARG=(--genome "$FAI")
  else
    echo "    fai  : (none -> TN derived from .out; Sens/Prec/F1 unaffected)"
  fi

  OUT="${DATADIR}/${SP}"
  mkdir -p "$OUT"
  # --no-plot: 1_data keeps the numbers only; the figure is drawn once at the end.
  if python3 "$EVALB" \
        --gold "$GOLD" \
        --test "${TEST_ARGS[@]}" \
        "${GENOME_ARG[@]}" \
        --outdir "$OUT" \
        --name "$SP" \
        --no-plot; then
    PLOTTED+=("${SP}=${OUT}")
  else
    echo "    [warn] evalB.py failed for ${SP}; it will be left out of the figure"
  fi
done

# ----- the two combined multi-species figures (read per-species summary TSVs) --
# Both figures come from the SAME summary TSVs (7 libs each); --libs selects the
# CORE vs ABLATION subset and --display relabels the legend only. The STRICT
# guard (default) aborts loudly if any drawn species is missing an expected lib
# instead of silently rendering a short (missing-bar) panel.
echo
if [ "${#PLOTTED[@]}" -eq 0 ]; then
  echo "No species produced results; nothing to plot." >&2
  exit 1
fi

CORE_FIG="${PLOTDIR}/Fig_moduleB_core_allspecies.png"
ABLA_FIG="${PLOTDIR}/Fig_moduleB_ablation_allspecies.png"

echo ">>> CORE figure (HiTE/EDTA/RM2/RLB) : ${#PLOTTED[@]} species -> ${CORE_FIG%.png}.{png,pdf}"
CORE_OK=0
if python3 "$EVALB" --plot-multi "${PLOTTED[@]}" \
     --libs "$CORE_LIBS" --display "$CORE_DISPLAY" \
     --out "$CORE_FIG" && [ -f "$CORE_FIG" ]; then
  CORE_OK=1
else
  echo "  [FAIL] CORE figure NOT produced (STRICT abort or plot error)." >&2
fi

echo ">>> ABLATION figure (full/rep/clu/raw) : ${#PLOTTED[@]} species -> ${ABLA_FIG%.png}.{png,pdf}"
ABLA_OK=0
if python3 "$EVALB" --plot-multi "${PLOTTED[@]}" \
     --libs "$ABLA_LIBS" --display "$ABLA_DISPLAY" \
     --out "$ABLA_FIG" && [ -f "$ABLA_FIG" ]; then
  ABLA_OK=1
else
  echo "  [FAIL] ABLATION figure NOT produced (STRICT abort or plot error)." >&2
fi

echo
echo "Done (CORE=$([ $CORE_OK -eq 1 ] && echo ok || echo FAILED), ABLATION=$([ $ABLA_OK -eq 1 ] && echo ok || echo FAILED))."
echo "  per-species TSVs : ${DATADIR}/<species>/{evalB_baselevel_summary.tsv, evalB_nonTE_filter_audit.tsv}"
[ $CORE_OK -eq 1 ] && echo "  CORE figure      : ${CORE_FIG%.png}.{png,pdf}"
[ $ABLA_OK -eq 1 ] && echo "  ABLATION figure  : ${ABLA_FIG%.png}.{png,pdf}"
if [ $CORE_OK -ne 1 ] || [ $ABLA_OK -ne 1 ]; then
  echo "One or more figures were NOT produced (see [FAIL] above)." >&2
  exit 1
fi

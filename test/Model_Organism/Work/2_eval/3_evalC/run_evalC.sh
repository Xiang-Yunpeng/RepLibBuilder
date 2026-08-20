#!/usr/bin/env bash
# =============================================================================
# Module C  (classification accuracy) — ALL model species, single entry point.
#
# Three idempotent steps (each output is skipped if it already exists):
#   1. bidirectional blastn   test-lib <-> gold-lib       -> 1_blastn/<sp>/raw
#   2. evalC_classify.py      filter + RBH + score 80/90/95 -> 2_classify/<sp>
#   3. evalC_plot.py          composition + confusion (display tier 80) -> 3_plotting/<sp>
#   (+ evalC_summary_cross_species.py: cross-species table + figure -> 3_plotting/)
#
# Lib files are DISCOVERED by globbing (see lib_pattern / resolve_one_fa):
#   * de novo (2_HiTE / 3_EDTA / 4_RM2) + gold (1_Public):  *.normalized.fa
#       so the irregular EDTA filenames (Danio_rerio / Zea_mays carry an extra
#       "_normalized") need no special-casing.
#   * the 4 RLB 2x2 variants (5_repair_cluster ... 8_norepair_nocluster) are
#       named  *_<variant>.fa  (e.g. At_repair_cluster.fa, Zm_norepair_nocluster.fa)
#       -- NOT *.normalized.fa -- and sit next to a <genome>.fa.out sibling that
#       the anchored *_<variant>.fa glob must never pick up. Exactly one match is
#       required per (tool,species) or the run aborts.
#
# Requires: bash 4+, BLAST+ (blastn, makeblastdb), python3 (matplotlib, numpy).
# Headers contain '#' and '/', so -parse_seqids is intentionally NOT used
# (it would mangle the IDs); the full token up to whitespace stays the ID.
# =============================================================================
set -euo pipefail

# ----------------------------- CONFIG (edit me) ------------------------------
LIB_ROOT="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Work/1_TE_lib"
EVAL_OUT="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Work/2_eval/3_evalC"

THREADS=16
EVALUE="1e-5"
WORD_SIZE=11                 # blastn default; drop to 7 only if an 80-tier hit rate looks low
COV_MODE="reciprocal"        # 80-80-80 reciprocal overlap (matches the benchmarking plan)

SPECIES=(Arabidopsis_thaliana Danio_rerio Drosophila_melanogaster Oryza_sativa Zea_mays)

# Canonical processing order = ALL 7 libraries by FILESYSTEM-SAFE KEY (the RM out
# dir names). Blastn/classify run once per key; the CORE (HiTE/EDTA/RM2/RLB) and
# ABLATION (4 variants) figures each select their own subset downstream. Tools
# absent for a species are skipped by resolve_one_fa.
#   3 de novo : HiTE EDTA RM2
#   4 RLB 2x2 : repair_cluster(=RLB-full) repair_nocluster norepair_cluster norepair_nocluster
CANON_TOOLS=(HiTE EDTA RM2 repair_cluster repair_nocluster norepair_cluster norepair_nocluster)
declare -A TOOL_DIR=(
  [HiTE]=2_HiTE [EDTA]=3_EDTA [RM2]=4_RM2
  [repair_cluster]=5_repair_cluster       [repair_nocluster]=6_repair_nocluster
  [norepair_cluster]=7_norepair_cluster   [norepair_nocluster]=8_norepair_nocluster
)
# The 4 RLB variants are the keys whose lib file is <prefix>_<key>.fa (not *.normalized.fa)
VARIANT_KEYS=(repair_cluster repair_nocluster norepair_cluster norepair_nocluster)
GOLD_SUBDIR="1_Public"

PLOT_TIERS="80"              # tiers DISPLAYED in the composition fig (classify always computes 80/90/95)
HEADLINE_TIER="80"          # tier for the confusion heatmap + the cross-species roll-up
                            #   (set PLOT_TIERS="80 90 95" if you want a 3-tier supplementary panel)

# which steps to run (set to 0 to skip; outputs are reused when present)
DO_BLASTN=1
DO_CLASSIFY=1
DO_PLOT=1
DO_SUMMARY=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CLASSIFY_PY="${SCRIPT_DIR}/evalC_classify.py"
PLOT_PY="${SCRIPT_DIR}/evalC_plot.py"                  # <- your UNCHANGED evalC_plot.py, in this folder
SUMMARY_PY="${SCRIPT_DIR}/evalC_summary_cross_species.py"
COMPOSITION_PY="${SCRIPT_DIR}/evalC_composition_all_species.py"   # all-species combined composition (HiTE style)
CONFUSION_ALL_PY="${SCRIPT_DIR}/evalC_confusion_all_species.py"   # all-species combined confusion grid
# -----------------------------------------------------------------------------

# outfmt 6: qlen/slen for coverage; sstart/send for gold coverage; nident for identity
FMT="6 qseqid sseqid pident nident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"
# -task blastn (word_size 11) is sensitive enough for ~80%-diverged family members;
# soft-masking is LEFT AT DEFAULT (kills simple-repeat seeds, not real family coverage).
BLAST_OPTS=(-task blastn -evalue "${EVALUE}" -word_size "${WORD_SIZE}" -num_threads "${THREADS}" -outfmt "${FMT}")

mkdir -p "${EVAL_OUT}"
LOG="${EVAL_OUT}/run_evalC.log"
log(){ echo "[$(date '+%F %T')] $*" | tee -a "${LOG}"; }

# ----------------------------- sanity checks --------------------------------
[[ -d "${LIB_ROOT}" ]]   || { echo "ERROR: LIB_ROOT not found: ${LIB_ROOT}" >&2; exit 1; }
[[ -s "${CLASSIFY_PY}" ]]|| { echo "ERROR: missing ${CLASSIFY_PY}" >&2; exit 1; }
command -v python3 >/dev/null || { echo "ERROR: python3 not on PATH" >&2; exit 1; }
if (( DO_BLASTN )); then
  command -v blastn      >/dev/null || { echo "ERROR: blastn not on PATH"      >&2; exit 1; }
  command -v makeblastdb >/dev/null || { echo "ERROR: makeblastdb not on PATH" >&2; exit 1; }
fi
(( DO_PLOT ))    && { [[ -s "${PLOT_PY}" ]]    || { echo "ERROR: missing ${PLOT_PY} (copy your unchanged evalC_plot.py next to this script)" >&2; exit 1; }; }
(( DO_SUMMARY )) && { [[ -s "${SUMMARY_PY}" ]] || { echo "ERROR: missing ${SUMMARY_PY}" >&2; exit 1; }; }

# glob pattern for a tool KEY: the 4 RLB variants are *_<key>.fa (anchored so
# *_repair_cluster.fa can NOT catch At_norepair_cluster.fa and never the .fa.out
# sibling); everything else (de novo + gold) is *.normalized.fa.
lib_pattern(){
  local key="$1" v
  for v in "${VARIANT_KEYS[@]}"; do
    [[ "${key}" == "${v}" ]] && { printf '*_%s.fa' "${key}"; return; }
  done
  printf '*.normalized.fa'
}
# resolve the single lib file matching $2 (glob pattern) in dir $1.
# rc0 -> echo path; rc1 -> none; rc2 -> ambiguous
resolve_one_fa(){
  local dir="$1" pat="$2"; local -a hits=()
  shopt -s nullglob; hits=( "${dir}"/${pat} ); shopt -u nullglob
  case ${#hits[@]} in
    1) printf '%s' "${hits[0]}"; return 0 ;;
    0) return 1 ;;
    *) printf '%s\n' "${hits[*]}" >&2; return 2 ;;
  esac
}
make_db(){  # $1 fasta  $2 db prefix
  local fa="$1" dbp="$2"
  if [[ -s "${dbp}.nsq" || -s "${dbp}.nin" ]]; then log "  DB exists, skip: $(basename "${dbp}")"
  else log "  makeblastdb: $(basename "${fa}")"; makeblastdb -in "${fa}" -dbtype nucl -out "${dbp}" >>"${LOG}" 2>&1; fi
}
run_blast(){  # $1 query  $2 db prefix  $3 out m6
  local q="$1" dbp="$2" out="$3"
  if [[ -s "${out}" ]]; then log "  blast exists, skip: $(basename "${out}")"
  else log "  blastn q=$(basename "${q}") db=$(basename "${dbp}") -> $(basename "${out}")"
       blastn -query "${q}" -db "${dbp}" "${BLAST_OPTS[@]}" -out "${out}"; fi
}

log "================  Module C  (all species)  ================"
log "LIB_ROOT = ${LIB_ROOT}"
log "EVAL_OUT = ${EVAL_OUT}"
log "steps: blastn=${DO_BLASTN} classify=${DO_CLASSIFY} plot=${DO_PLOT} summary=${DO_SUMMARY} | cov=${COV_MODE} display_tier=${PLOT_TIERS}"

for sp in "${SPECIES[@]}"; do
  log "----------------  ${sp}  ----------------"
  unset TESTFA; declare -A TESTFA=()
  active=()

  # gold lib (must resolve to exactly one *.normalized.fa)
  rc=0; gold_fa=$(resolve_one_fa "${LIB_ROOT}/${GOLD_SUBDIR}/${sp}" '*.normalized.fa') || rc=$?
  if   (( rc == 2 )); then log "FATAL: >1 *.normalized.fa in ${GOLD_SUBDIR}/${sp}"; exit 1
  elif (( rc != 0 )); then log "WARN: no gold lib for ${sp}, skipping species"; continue; fi
  log "  gold: $(basename "${gold_fa}")"

  # test libs (skip absent, fatal if ambiguous). Each key uses its own pattern:
  # de novo -> *.normalized.fa ; the 4 RLB variants -> *_<key>.fa
  for t in "${CANON_TOOLS[@]}"; do
    d="${LIB_ROOT}/${TOOL_DIR[$t]}/${sp}"
    [[ -d "${d}" ]] || continue
    pat=$(lib_pattern "${t}")
    rc=0; fa=$(resolve_one_fa "${d}" "${pat}") || rc=$?
    if   (( rc == 0 )); then active+=("${t}"); TESTFA["${t}"]="${fa}"; log "  test ${t}: $(basename "${fa}")"
    elif (( rc == 1 )); then log "  test ${t}: (no ${pat} for ${sp}, skip)"
    else log "FATAL: >1 ${pat} in ${TOOL_DIR[$t]}/${sp}"; exit 1; fi
  done
  if (( ${#active[@]} == 0 )); then log "WARN: no test libs for ${sp}, skipping species"; continue; fi

  bl="${EVAL_OUT}/1_blastn/${sp}"; raw="${bl}/raw"; db="${bl}/db"
  cls="${EVAL_OUT}/2_classify/${sp}"
  plt="${EVAL_OUT}/3_plotting/${sp}"

  # ---- step 1: bidirectional blastn ----
  if (( DO_BLASTN )); then
    mkdir -p "${raw}" "${db}"
    printf '%s\n' "qseqid sseqid pident nident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen" > "${raw}/columns.txt"
    make_db "${gold_fa}" "${db}/gold"
    for t in "${active[@]}"; do make_db "${TESTFA[$t]}" "${db}/${t}"; done
    for t in "${active[@]}"; do
      run_blast "${TESTFA[$t]}" "${db}/gold" "${raw}/${t}.test_vs_gold.m6"   # test -> gold
      run_blast "${gold_fa}"    "${db}/${t}" "${raw}/${t}.gold_vs_test.m6"   # gold -> test
    done
    gold_n=$(grep -c '^>' "${gold_fa}" || true)
    log "  SUMMARY gold seqs=${gold_n}"
    for t in "${active[@]}"; do
      test_n=$(grep -c '^>' "${TESTFA[$t]}" || true)
      tvg="${raw}/${t}.test_vs_gold.m6"
      q_hit=$(cut -f1 "${tvg}" | sort -u | wc -l)
      log "  SUMMARY ${t}: test_seqs=${test_n} raw_test->gold_lines=$(wc -l <"${tvg}") test_seqs_with_>=1_raw_hit=${q_hit}"
    done
  fi

  # ---- step 2: classify (80/90/95) ----
  if (( DO_CLASSIFY )); then
    log "  classify -> ${cls}"
    python3 "${CLASSIFY_PY}" \
      --raw_dir "${raw}" --out_dir "${cls}" \
      --tools "${active[@]}" --cov_mode "${COV_MODE}" --rbh \
      --lib_root "${LIB_ROOT}" --species "${sp}" 2>&1 | tee -a "${LOG}"
  fi

  # ---- step 3: plot (display tier 80) ----
  if (( DO_PLOT )); then
    log "  plot -> ${plt}"
    mkdir -p "${plt}"
    python3 "${PLOT_PY}" \
      --classify_dir "${cls}" --out_dir "${plt}" \
      --tiers ${PLOT_TIERS} --headline_tier "${HEADLINE_TIER}" \
      --tools "${active[@]}" 2>&1 | tee -a "${LOG}"
  fi
done

# ---- cross-species roll-up (table + grouped-bar figure at the headline tier) ----
if (( DO_SUMMARY )); then
  log "----------------  cross-species summary (tier ${HEADLINE_TIER})  ----------------"
  python3 "${SUMMARY_PY}" \
    --classify_root "${EVAL_OUT}/2_classify" \
    --out_dir "${EVAL_OUT}/3_plotting" \
    --tier "${HEADLINE_TIER}" \
    --species "${SPECIES[@]}" \
    --tools "${CANON_TOOLS[@]}" 2>&1 | tee -a "${LOG}"

  # ---- 4+4 TWO figure sets (each script owns its CORE / ABLATION tool subset
  #      + DISPLAY via --variant_set; STRICT aborts on a missing (species,tool)) ----
  # all-species combined composition, HiTE style (display tier only)
  if [[ -s "${COMPOSITION_PY}" ]]; then
    for vs in core ablation; do
      log "  combined composition [${vs}] (all species, tier ${HEADLINE_TIER})"
      python3 "${COMPOSITION_PY}" \
        --classify_root "${EVAL_OUT}/2_classify" \
        --out_dir "${EVAL_OUT}/3_plotting" \
        --tier "${HEADLINE_TIER}" \
        --species "${SPECIES[@]}" \
        --variant_set "${vs}" \
        --as_counts 2>&1 | tee -a "${LOG}"
    done
  else
    log "  (skip combined composition: ${COMPOSITION_PY} not found)"
  fi

  # all-species combined class-confusion grid (species per row)
  if [[ -s "${CONFUSION_ALL_PY}" ]]; then
    for vs in core ablation; do
      log "  combined confusion grid [${vs}] (all species, tier ${HEADLINE_TIER})"
      python3 "${CONFUSION_ALL_PY}" \
        --classify_root "${EVAL_OUT}/2_classify" \
        --out_dir "${EVAL_OUT}/3_plotting" \
        --tier "${HEADLINE_TIER}" \
        --species "${SPECIES[@]}" \
        --variant_set "${vs}" 2>&1 | tee -a "${LOG}"
    done
  else
    log "  (skip combined confusion: ${CONFUSION_ALL_PY} not found)"
  fi
fi

log "DONE.  blastn: ${EVAL_OUT}/1_blastn/<sp>/  |  classify: ${EVAL_OUT}/2_classify/<sp>/{80,90,95}/  |  figures: ${EVAL_OUT}/3_plotting/ (evalC_{composition,confusion}_all_species_{core,ablation}.*)"

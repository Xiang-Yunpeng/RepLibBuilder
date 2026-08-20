#!/usr/bin/env bash
# =============================================================================
# Dimension D driver -- RepLibBuilder benchmarking.
#
# For every model species: run inform (basic stats) then redun (cd-hit-est),
# then produce the TWO "4+4" metric x species figures:
#   CORE  (main)      : HiTE / EDTA / RM2 / RLB(=repair_cluster)   Public is gold
#   ABLATION (suppl.) : the 4 RLB 2x2 variants  full / rep / clu / raw
#
# Drop dimD_inform.py, redun_eval.py, plot_dimD_combined.py (CORE),
# plot_dimD_ablation.py (ABLATION) and this script in the SAME directory,
# then:   bash run_dimD.sh
# (plot_dimD.py is the legacy single-figure quick-look; no longer wired in.)
# =============================================================================
set -euo pipefail

# ---- paths (edit ROOT only if you move the tree) ---------------------------
ROOT="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Work"
TE_LIB="$ROOT/1_TE_lib"                 # 1_Public / 2_HiTE / 3_EDTA / 4_RM2 / 5_..8_ RLB variants / <species>
EVALD="$ROOT/2_eval/4_evalD"            # holds 1_inform / 2_redun / 3_plotting
INFORM="$EVALD/1_inform"
REDUN="$EVALD/2_redun"
PLOT="$EVALD/3_plotting"

# directory this script lives in -> where the .py files are
SCRIPTS="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

THREADS=16                              # cd-hit-est threads (redun step only)

# ---- species:  dirname|figure-label ----------------------------------------
# All 5 model species run. Zea_mays.cover.txt is in place (Public/HiTE/EDTA/RM2
# rows), so its de novo coverage is available; the 4 RLB variants have NO
# coverage row in ANY <sp>.cover.txt yet -> dimD_inform.py records their
# Genome_cov / Cov_efficiency as NA (loud WARN), the plots label them "NA".
# To fill those in, mask each genome with each variant library and append the
# variant's <key> row to the matching <sp>.cover.txt, then re-run.
SPECIES=(
  "Arabidopsis_thaliana|A. thaliana"
  "Danio_rerio|D. rerio"
  "Drosophila_melanogaster|D. melanogaster"
  "Oryza_sativa|O. sativa"
  "Zea_mays|Z. mays"
)

mkdir -p "$REDUN" "$PLOT"

# ---- per-species: inform then redundancy -----------------------------------
plot_args=()
for entry in "${SPECIES[@]}"; do
  sp="${entry%%|*}"          # directory-name token
  label="${entry##*|}"       # italic figure label

  echo "=================================================================="
  echo "[species] $sp"
  echo "=================================================================="

  cover="$INFORM/$sp.cover.txt"
  if [[ ! -s "$cover" ]]; then
    echo "[SKIP] $cover missing or empty -- skipping $sp" >&2
    continue
  fi

  # 1) inform  (instant)
  python "$SCRIPTS/dimD_inform.py" \
    --te_lib   "$TE_LIB" \
    --species  "$sp" \
    --coverage "$cover" \
    --out      "$INFORM/$sp.inform.tsv"

  # 2) redundancy  (cd-hit-est -- the only heavy step)
  sp_redun="$REDUN/$sp"
  mkdir -p "$sp_redun"
  python "$SCRIPTS/redun_eval.py" \
    --te_lib   "$TE_LIB" \
    --species  "$sp" \
    --outdir   "$sp_redun/cdhit_out" \
    --summary  "$sp_redun/redun_summary.tsv" \
    --threads  "$THREADS"

  plot_args+=( -s "$label=$sp" )
done

# ---- combined figure --------------------------------------------------------
if [[ ${#plot_args[@]} -eq 0 ]]; then
  echo "[ERROR] no species processed -- nothing to plot." >&2
  exit 1
fi

echo "=================================================================="
echo "[plot] dimension D CORE figure (HiTE/EDTA/RM2/RLB)"
echo "=================================================================="
python "$SCRIPTS/plot_dimD_combined.py" \
  --evald "$EVALD" \
  "${plot_args[@]}" \
  --out "$PLOT/Fig_dimD_core_all_species"

echo "=================================================================="
echo "[plot] dimension D ABLATION figure (RLB 2x2: full/rep/clu/raw)"
echo "=================================================================="
python "$SCRIPTS/plot_dimD_ablation.py" \
  --evald "$EVALD" \
  "${plot_args[@]}" \
  --out "$PLOT/FigS_dimD_ablation_all_species"

echo
echo "[ALL DONE]  figures ->"
echo "   CORE     : $PLOT/Fig_dimD_core_all_species.{png,pdf}"
echo "   ABLATION : $PLOT/FigS_dimD_ablation_all_species.{png,pdf}"

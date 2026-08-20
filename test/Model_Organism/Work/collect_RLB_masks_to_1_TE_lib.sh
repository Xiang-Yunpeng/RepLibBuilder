#!/usr/bin/env bash
# =============================================================================
# Collect the 4 RLB variant libraries (repair/norepair × cluster/nocluster) and
# their mask results into Work/1_TE_lib/<n>_<variant>/<species>/
#
# Layout convention = mirror the existing de novo libraries
# (1_Public/2_HiTE/3_EDTA/4_RM2):
#   2 files per species per library = library fasta + genome <G>.fa.out
#
# Copies only, never deletes the source; the full mask output
# (.tbl/.align/.gff/.masked/...) still lives in
#   <species>/RM/<n>_<variant>_RM/result/  and can be fetched separately when needed.
# =============================================================================
set -euo pipefail

ROOT=/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism
cd "$ROOT"

SPECIES=(Arabidopsis_thaliana Oryza_sativa Zea_mays Drosophila_melanogaster Danio_rerio)

# species -> library prefix
declare -A PFX=(
  [Arabidopsis_thaliana]=At
  [Oryza_sativa]=Os
  [Zea_mays]=Zm
  [Drosophila_melanogaster]=Dm
  [Danio_rerio]=Dr
)

# species -> genome basename (sets the .fa.out filename; maize is _normalized)
declare -A GENOME=(
  [Arabidopsis_thaliana]=Arabidopsis_thaliana.fa
  [Oryza_sativa]=Oryza_sativa.fa
  [Zea_mays]=Zea_mays_normalized.fa
  [Drosophila_melanogaster]=Drosophila_melanogaster.fa
  [Danio_rerio]=Danio_rerio.fa
)

# index -> variant name (matches the RM directory <n>_<variant>_RM and the
# target Work directory <n>_<variant>)
declare -A VAR=(
  [5]=repair_cluster
  [6]=repair_nocluster
  [7]=norepair_cluster
  [8]=norepair_nocluster
)

ok=0; miss=0
for n in 5 6 7 8; do
  v=${VAR[$n]}
  for sp in "${SPECIES[@]}"; do
    pfx=${PFX[$sp]}; g=${GENOME[$sp]}
    lib_src="$sp/TE_lib/RLB/libs/$v/${pfx}_${v}.fa"
    out_src="$sp/RM/${n}_${v}_RM/result/${g}.out"
    dst="Work/1_TE_lib/${n}_${v}/$sp"

    err=0
    [ -s "$lib_src" ] || { echo "MISSING: lib $lib_src"; err=1; }
    [ -s "$out_src" ] || { echo "MISSING: out $out_src"; err=1; }
    if [ $err -ne 0 ]; then miss=$((miss+1)); continue; fi

    mkdir -p "$dst"
    cp -f "$lib_src" "$dst/"
    cp -f "$out_src" "$dst/"
    echo "OK: [$n $v] $sp : ${pfx}_${v}.fa  +  ${g}.out"
    ok=$((ok+1))
  done
done

echo
echo "===== Done: $ok succeeded / 20 expected ; $miss missing ====="
echo "--- spot-check of the target layout (5_repair_cluster / Arabidopsis_thaliana) ---"
ls -lh "Work/1_TE_lib/5_repair_cluster/Arabidopsis_thaliana/" 2>/dev/null || true

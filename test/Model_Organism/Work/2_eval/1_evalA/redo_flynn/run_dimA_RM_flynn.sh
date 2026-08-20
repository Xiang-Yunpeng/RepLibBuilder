#!/bin/bash
# =============================================================================
# Dimension A (BM_RM2) -- RepeatMasker driver, FLYNN DIRECTION.
#
# For every (species x test-library): use the GOLD library as -lib to mask the
# TEST library FASTA.  i.e.  query = test consensus,  matching repeat = gold.
# This is the direction of Flynn (2020) get_family_summary_paper.sh / HiTE
# module/benchmarking.py, and the ONLY direction on which the Perfect
# single-line mutual-coverage test can be reproduced faithfully.
#
#     RepeatMasker -engine ncbi -pa N -lib <gold> -nolow -dir <out> <test_lib>
#
# Minimal Flynn parameters: -nolow only.  DROPPED vs the old driver:
#   -s -no_is -norna -div 40 -cutoff 225 -gff -a -xsmall
# (kept -engine ncbi/rmblast + -pa, which are harmless; see spec sec 4.)
#
# Output: <OUT_ROOT>/<species>/<lib>/<test_lib_basename>.out  (+ .cat .masked ..)
# NEVER touches the old 1_RM/<sp>/<lib>_RM/<gold>.out tree.
# Re-runnable: a species/lib whose .out already exists is skipped.
#
# Run inside `conda activate repeat`.  Edit ONLY: ROOT, THREADS, SPECIES, arrays.
# =============================================================================
set -euo pipefail
shopt -s nullglob

# ROOT points at the tree that actually holds the data (the .bak_20260702 tree).
ROOT=/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Model_Organism/Work
LIB_ROOT=$ROOT/1_TE_lib
OUT_ROOT=$ROOT/2_eval/1_evalA/redo_flynn/RM
THREADS=${THREADS:-8}

SPECIES=(Arabidopsis_thaliana Danio_rerio Drosophila_melanogaster Oryza_sativa Zea_mays)

declare -A LIB_DIR=(  [HiTE]=2_HiTE  [EDTA]=3_EDTA  [RM2]=4_RM2 \
                      [repair_cluster]=5_repair_cluster \
                      [repair_nocluster]=6_repair_nocluster \
                      [norepair_cluster]=7_norepair_cluster \
                      [norepair_nocluster]=8_norepair_nocluster )
declare -A LIB_GLOB=( [HiTE]="all_TE.normalized.fa" \
                      [EDTA]="*.EDTA.TElib.normalized.fa" \
                      [RM2]="*_db-families.normalized.fa" \
                      [repair_cluster]="*_repair_cluster.fa" \
                      [repair_nocluster]="*_repair_nocluster.fa" \
                      [norepair_cluster]="*_norepair_cluster.fa" \
                      [norepair_nocluster]="*_norepair_nocluster.fa" )
LIB_ORDER=(HiTE EDTA RM2 repair_cluster repair_nocluster norepair_cluster norepair_nocluster)

# Restrict to a subset for the validation round via env, e.g.:
#   SPECIES_ONLY="Drosophila_melanogaster" LIB_ONLY="HiTE repair_cluster" sh run_dimA_RM_flynn.sh
[[ -n "${SPECIES_ONLY:-}" ]] && SPECIES=($SPECIES_ONLY)
[[ -n "${LIB_ONLY:-}"     ]] && LIB_ORDER=($LIB_ONLY)

resolve_one() {
    local matches=( $1 )
    if [[ ${#matches[@]} -ne 1 || ! -f ${matches[0]} ]]; then
        echo "    [ERR] expected exactly 1 file for: $1 (found ${#matches[@]})" >&2
        return 1
    fi
    printf '%s\n' "${matches[0]}"
}

for sp in "${SPECIES[@]}"; do
    gold=$(resolve_one "$LIB_ROOT/1_Public/$sp/*.normalized.fa") \
        || { echo "[SKIP] $sp: no gold library"; continue; }
    echo "=== $sp  (gold = $(basename "$gold")) ==="

    for lib in "${LIB_ORDER[@]}"; do
        sp_dir=$LIB_ROOT/${LIB_DIR[$lib]}/$sp
        [[ -d $sp_dir ]] || { echo "  [skip] $lib: $sp_dir missing"; continue; }

        test_lib=$(resolve_one "$sp_dir/${LIB_GLOB[$lib]}") \
            || { echo "  [skip] $lib: cannot resolve test lib"; continue; }
        test_base=$(basename "$test_lib")

        out_dir=$OUT_ROOT/$sp/$lib
        mkdir -p "$out_dir"

        if [[ -f "$out_dir/query.fa.out" ]]; then
            echo "  [done] $lib -> $out_dir/query.fa.out (skip)"
            continue
        fi

        # RepeatMasker 4.2.1 rejects QUERY sequence ids longer than 50 chars.
        # Test libraries (HiTE coord-names / RLB prefixes) exceed this, so rename
        # the query sequences to short serial ids (q1, q2, ...).  Counts are keyed
        # on the GOLD family (the -lib side, left intact) and renaming preserves
        # sequence lengths, so neither the alignments nor test-coverage change.
        # A q<N> -> original-header map is kept for traceability.
        query_fa=$out_dir/query.fa
        awk '/^>/{n++; print ">q"n; next}{print}'          "$test_lib" > "$query_fa"
        awk '/^>/{n++; print "q"n"\t"substr($0,2)}'        "$test_lib" > "$out_dir/query.map.tsv"

        echo "  [$(date '+%F %T')] $lib : mask TEST ($test_base, renamed) with GOLD -lib ..."
        RepeatMasker \
            -engine ncbi \
            -pa "$THREADS" \
            -lib "$gold" \
            -nolow \
            -dir "$out_dir" \
            "$query_fa"
        echo "  [$(date '+%F %T')] $lib done -> $out_dir/query.fa.out"
    done
done

echo "All Dimension-A (Flynn-direction) RepeatMasker runs complete."

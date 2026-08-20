#!/bin/bash
# =============================================================================
# T* re-verification under NEW Flynn-aligned dimension-A scoring.
# Flynn-direction RepeatMasker for the threshold-select candidates:
#     RepeatMasker -engine ncbi -pa N -lib <gold> -nolow -dir <out> <test_lib>
# query = candidate consensus (renamed q1,q2,..), matching repeat = gold family.
#
# Candidates:
#   no_cluster      = step1/with_repair/03.merge_db/step1_combined_raw.fa   (up-bound)
#   strat_80-95-95  = step2/with_repair/strat_80-95-95/02.cluster/step2_clustered_final.fa
#   strat_80-80-80  = step2/with_repair/strat_80-80-80/02.cluster/step2_clustered_final.fa
#     -> ONLY run for Drosophila as a pipeline self-check (byte-identical to
#        5_repair_cluster; other 4 species reuse redo_flynn/§5 numbers).
#
# Non-destructive: writes only under redo_flynn_Tstar/RM. Skips existing .out.
# =============================================================================
set -uo pipefail
shopt -s nullglob
source /home/xiangyunpeng/anaconda3/etc/profile.d/conda.sh
conda activate repeat
echo "[env] $CONDA_DEFAULT_ENV  RM=$(command -v RepeatMasker)  $(date)"

ROOT=/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Model_Organism
LIB_ROOT=$ROOT/Work/1_TE_lib
OUT_ROOT=$ROOT/Work/2_eval/0_threshold_select/redo_flynn_Tstar/RM
THREADS=${THREADS:-8}
SPECIES=(Arabidopsis_thaliana Danio_rerio Drosophila_melanogaster Oryza_sativa Zea_mays)

resolve_one() {
    local matches=( $1 )
    if [[ ${#matches[@]} -ne 1 || ! -f ${matches[0]} ]]; then
        echo "    [ERR] expected exactly 1 file for: $1 (found ${#matches[@]})" >&2
        return 1
    fi
    printf '%s\n' "${matches[0]}"
}

test_lib_path() {  # $1=species $2=lib_label
    local sp=$1 lib=$2
    case "$lib" in
      no_cluster)     echo "$ROOT/$sp/TE_lib/RLB/step1/with_repair/03.merge_db/step1_combined_raw.fa" ;;
      strat_80-95-95) echo "$ROOT/$sp/TE_lib/RLB/step2/with_repair/strat_80-95-95/02.cluster/step2_clustered_final.fa" ;;
      strat_80-80-80) echo "$ROOT/$sp/TE_lib/RLB/step2/with_repair/strat_80-80-80/02.cluster/step2_clustered_final.fa" ;;
      *) echo "" ;;
    esac
}

for sp in "${SPECIES[@]}"; do
    gold=$(resolve_one "$LIB_ROOT/1_Public/$sp/*.normalized.fa") \
        || { echo "[SKIP] $sp: no gold"; continue; }
    echo "=== $sp  (gold = $(basename "$gold")) ==="

    LIBS=(no_cluster strat_80-95-95)
    [[ "$sp" == "Drosophila_melanogaster" ]] && LIBS+=(strat_80-80-80)   # self-check

    for lib in "${LIBS[@]}"; do
        test_lib=$(test_lib_path "$sp" "$lib")
        [[ -f "$test_lib" ]] || { echo "  [skip] $lib: test lib missing ($test_lib)"; continue; }
        out_dir=$OUT_ROOT/$sp/$lib
        mkdir -p "$out_dir"
        if [[ -f "$out_dir/query.fa.out" ]]; then
            echo "  [done] $lib -> query.fa.out (skip)"; continue
        fi
        query_fa=$out_dir/query.fa
        awk '/^>/{n++; print ">q"n; next}{print}'   "$test_lib" > "$query_fa"
        awk '/^>/{n++; print "q"n"\t"substr($0,2)}'  "$test_lib" > "$out_dir/query.map.tsv"
        nq=$(grep -c '^>' "$query_fa")
        echo "  [$(date '+%F %T')] $lib : mask $nq test seqs with GOLD -lib ($(basename "$gold")) ..."
        RepeatMasker -engine ncbi -pa "$THREADS" -lib "$gold" -nolow -dir "$out_dir" "$query_fa"
        echo "  [$(date '+%F %T')] $lib done -> $out_dir/query.fa.out"
    done
done
echo "All T* Flynn-direction RepeatMasker runs complete. $(date)"

#!/usr/bin/env bash
# Run the LINE containment test once for each of the five species (is an EDTA/RM2 LINE contained within a single HiTE LINE under 80-80-80?).
# The input is read-only, the merged library from RLB step1; no existing directory is modified.
set -euo pipefail

BASE=/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB
ROOT=$BASE/7_containment_LINE
BIN=$ROOT/0_bin

for entry in 1:Arabidopsis 2:Rice 3:Zebrafish 4:Corn 5:Fruitfly; do
    idx=${entry%%:*}
    sp=${entry##*:}
    dir=$ROOT/${idx}_${sp}
    fa=$BASE/$sp/1_RLB/step1/step1_result/03.merge_db/step1_combined_raw.fa

    echo "==================== $sp ===================="
    mkdir -p "$dir/0_extract" "$dir/1_blastn" "$dir/2_result"

    python3 "$BIN/extract_line.py" \
        "$fa" \
        "$dir/0_extract"

    bash "$BIN/run_blastn_containment.sh" \
        "$dir/0_extract/query_EDTA_RM2.fa" \
        "$dir/0_extract/subject_HiTE.fa" \
        "$dir/1_blastn"

    python3 "$BIN/containment.py" \
        "$dir/0_extract/query_EDTA_RM2.fa" \
        "$dir/1_blastn/query_vs_HiTE.m6" \
        "$dir/2_result"
    echo
done

echo "OK: five species finished"

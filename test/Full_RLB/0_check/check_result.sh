#!/bin/bash
# After running RLB, check the per-source entry counts and the final library
# All five sources must be non-zero; any one of them being zero or abnormally small means a fake five-source library

BASE="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB"

for sp in Arabidopsis Rice Corn Fruitfly Zebrafish; do
    echo "===== $sp ====="
    M="$BASE/$sp/1_RLB/step1/step1_result/04.report/merge_stats.json"
    F="$BASE/$sp/1_RLB/step2/step2_result/02.cluster/step2_clustered_final.fa"

    if [ -f "$M" ]; then
        grep -E '"(Repbase|Dfam|Total_Sequences|families_parsed|families_kept)"' "$M"
    else
        echo "missing merge_stats.json"
    fi

    if [ -f "$F" ]; then
        echo -n "final library entries: "
        grep -c "^>" "$F"
        echo "final library source composition:"
        grep "^>" "$F" | sed 's/^>//' | cut -d_ -f1 | sort | uniq -c | sort -rn
    else
        echo "missing final library"
    fi
    echo
done

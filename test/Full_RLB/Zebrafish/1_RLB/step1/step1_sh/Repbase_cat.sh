#!/bin/bash
# Concatenate the Repbase sub-libraries needed for zebrafish
# zebrep.ref 2473 entries + appendix/zebapp.ref 168 entries = 2641 entries

set -e

SRC="/data02/xiangyunpeng/Database/RepBase/RepBase30.07.fasta"
OUT="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB/Zebrafish/1_RLB/step1/step1_sh/Repbase_zebrafish.fa"

cat "$SRC/zebrep.ref" \
    "$SRC/appendix/zebapp.ref" \
    > "$OUT"

echo "output: $OUT"
echo "entries: $(grep -c '^>' "$OUT")  (expected 2641)"

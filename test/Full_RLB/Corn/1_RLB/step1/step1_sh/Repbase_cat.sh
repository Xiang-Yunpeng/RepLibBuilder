#!/bin/bash
# Concatenate the Repbase sub-libraries needed for maize
# grasrep.ref 6510 entries + appendix/grasapp.ref 150 entries = 6660 entries

set -e

SRC="/data02/xiangyunpeng/Database/RepBase/RepBase30.07.fasta"
OUT="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB/Corn/1_RLB/step1/step1_sh/Repbase_corn.fa"

cat "$SRC/grasrep.ref" \
    "$SRC/appendix/grasapp.ref" \
    > "$OUT"

echo "output: $OUT"
echo "entries: $(grep -c '^>' "$OUT")  (expected 6660)"

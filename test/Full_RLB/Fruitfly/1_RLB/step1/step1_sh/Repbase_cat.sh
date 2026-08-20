#!/bin/bash
# Concatenate the Repbase sub-libraries needed for fruit fly
# drorep.ref 327 entries + appendix/droapp.ref 68 entries = 395 entries

set -e

SRC="/data02/xiangyunpeng/Database/RepBase/RepBase30.07.fasta"
OUT="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB/Fruitfly/1_RLB/step1/step1_sh/Repbase_fruitfly.fa"

cat "$SRC/drorep.ref" \
    "$SRC/appendix/droapp.ref" \
    > "$OUT"

echo "output: $OUT"
echo "entries: $(grep -c '^>' "$OUT")  (expected 395)"

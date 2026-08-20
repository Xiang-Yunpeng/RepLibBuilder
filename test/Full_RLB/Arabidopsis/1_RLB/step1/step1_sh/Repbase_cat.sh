#!/bin/bash
# Concatenate the Repbase sub-libraries needed for Arabidopsis
# athrep.ref 1136 entries + appendix/athapp.ref 104 entries = 1240 entries

set -e

SRC="/data02/xiangyunpeng/Database/RepBase/RepBase30.07.fasta"
OUT="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB/Arabidopsis/1_RLB/step1/step1_sh/Repbase_arabidopsis.fa"

cat "$SRC/athrep.ref" \
    "$SRC/appendix/athapp.ref" \
    > "$OUT"

echo "output: $OUT"
echo "entries: $(grep -c '^>' "$OUT")  (expected 1240)"

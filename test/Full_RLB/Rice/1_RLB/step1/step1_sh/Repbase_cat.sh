#!/bin/bash
# Concatenate the Repbase sub-libraries needed for rice
# oryrep.ref 3464 entries + appendix/oryapp.ref 228 entries = 3692 entries

set -e

SRC="/data02/xiangyunpeng/Database/RepBase/RepBase30.07.fasta"
OUT="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB/Rice/1_RLB/step1/step1_sh/Repbase_rice.fa"

cat "$SRC/oryrep.ref" \
    "$SRC/appendix/oryapp.ref" \
    > "$OUT"

echo "output: $OUT"
echo "entries: $(grep -c '^>' "$OUT")  (expected 3692)"

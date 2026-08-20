#!/bin/bash
# RLB Step1 -- fruit fly (animal -> use db rexdb-metazoa)

RLB="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/RepLibBuilder.py"
BASE="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Drosophila_melanogaster/TE_lib"

EDTA="$BASE/EDTA/Drosophila_melanogaster.fa.mod.EDTA.TElib.normalized.fa"
HITE="$BASE/HiTE/all_TE.normalized.fa"
RM2="$BASE/RM2/Drosophila_melanogaster_db-families.normalized.fa"

WITH="$BASE/RLB/step1/with_repair"
WITHOUT="$BASE/RLB/step1/without_repair"

# with_repair: RLB evaluate (wipe the directory first, otherwise TEsorter reuses a stale cache and errors out)
rm -rf "$WITH"; mkdir -p "$WITH"
python "$RLB" evaluate --edta "$EDTA" --hite "$HITE" --rm2 "$RM2" \
    -o "$WITH" -t 24 -db rexdb-metazoa

# without_repair: add the tool prefix, then merge. awk terminates every line, so a missing newline on the last line cannot glue two records together
mkdir -p "$WITHOUT"
awk '/^>/{print ">EDTA_" substr($0,2); next} {print}' "$EDTA" >  "$WITHOUT/cat_merged.fa"
awk '/^>/{print ">HiTE_" substr($0,2); next} {print}' "$HITE" >> "$WITHOUT/cat_merged.fa"
awk '/^>/{print ">RM2_"  substr($0,2); next} {print}' "$RM2"  >> "$WITHOUT/cat_merged.fa"

# Verification: the header count after merging must equal the sum of the three inputs; any mismatch means records got glued together
exp=$(( $(grep -c '^>' "$EDTA") + $(grep -c '^>' "$HITE") + $(grep -c '^>' "$RM2") ))
got=$(grep -c '^>' "$WITHOUT/cat_merged.fa")
echo "headers: expect $exp, got $got"

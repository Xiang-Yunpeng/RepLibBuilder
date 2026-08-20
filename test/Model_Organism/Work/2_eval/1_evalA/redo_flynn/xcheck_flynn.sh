#!/bin/bash
# Cross-check wrapper: run Flynn's ORIGINAL get_family_summary_paper.sh on a
# given Flynn-direction .out and print the four exclusive category counts.
#
#   usage: xcheck_flynn.sh <label> <out_file> <gold_fasta> <workdir>
#
# Flynn's shell emits (cumulative / raw):
#   perfect.families        -> P
#   good.families           -> G   (already perfect-excluded, comm -23)
#   good.perfect.families   -> GP  (div<5 union>0.95, includes perfect)
#   present.all.families    -> Present_all (div<20 union>0.8, cumulative)
# Map to the paper's four EXCLUSIVE buckets:
#   Perfect   = P
#   Good      = G
#   Present   = Present_all - GP
#   Not_found = n_gold - Present_all      (n_gold = #families in gold FASTA)
set -euo pipefail
label=$1; out=$2; gold=$3; wd=$4
FLYNN=/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Model_Organism/Work/2_eval/1_evalA/redo_flynn/flynn_shell/get_family_summary_paper.sh

rm -rf "$wd"; mkdir -p "$wd"; cd "$wd"
cp "$out" ./input.out
bash "$FLYNN" ./input.out > flynn_stdout.log 2>&1 || { echo "[ERR] Flynn shell failed for $label"; tail -20 flynn_stdout.log; exit 1; }

P=$(wc -l < perfect.families)
G=$(wc -l < good.families)
GP=$(wc -l < good.perfect.families)
Pres=$(wc -l < present.all.families)
ngold=$(grep -c '^>' "$gold")
present_excl=$(( Pres - GP ))
notfound=$(( ngold - Pres ))

printf '%s\tRAW  P=%s Good=%s good_perfect=%s Present_all=%s n_gold=%s\n' "$label" "$P" "$G" "$GP" "$Pres" "$ngold"
printf '%s\tEXCL Perfect=%s Good=%s Present=%s Not_found=%s (sum=%s)\n' \
       "$label" "$P" "$G" "$present_excl" "$notfound" "$(( P + G + present_excl + notfound ))"

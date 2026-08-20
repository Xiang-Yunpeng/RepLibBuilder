#!/usr/bin/env bash
# Five-step driver for a single species: extract LINE -> bidirectional blastn -> triage -> gold-side aggregation -> independent verification.
# One step more than the SINE version: the reverse m6 produced by the SINE version is read by nothing in the whole
# repository, whereas the LINE version turns it into an aggregate table of "one row per gold standard LINE", which is
# the most direct form of evidence for measuring truncation.
# When the gold standard library holds no entry whose class is LINE, the guard in classify_line.py aborts (exit code 1);
# this script records that fact, returns normally, and the species is recorded as "not evaluable".
#
# Usage: run_species.sh <merged.fa> <gold.fa> <species_dir>
set -uo pipefail

BIN=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
MERGED=$1
GOLD=$2
SP=$3

mkdir -p "$SP/0_extract" "$SP/1_blastn" "$SP/2_classify" "$SP/3_gold_side" "$SP/4_verify"

echo "merged library: $MERGED"
echo "        md5=$(md5sum "$MERGED" | awk '{print $1}')  entries=$(grep -c '>' "$MERGED")"
echo "gold standard:  $GOLD"
echo "        md5=$(md5sum "$GOLD" | awk '{print $1}')  entries=$(grep -c '>' "$GOLD")"

echo "[1/5] extract LINE"
python3 "$BIN/extract_line.py" \
    "$MERGED" \
    "$SP/0_extract/LINE_query.fa" \
    "$SP/0_extract/LINE_query.tsv"

NQ=$(grep -c '>' "$SP/0_extract/LINE_query.fa" || true)
if [ "$NQ" -eq 0 ]; then
    echo "WARNING: the merged library holds no sequence whose class is LINE, the query set is empty, skipping blastn."
else
    echo "[2/5] bidirectional blastn ($NQ query entries)"
    bash "$BIN/run_blastn.sh" \
        "$GOLD" \
        "$SP/0_extract/LINE_query.fa" \
        "$SP/1_blastn"
fi

echo "[3/5] triage (the guard aborts when the gold standard holds 0 LINE entries)"
python3 "$BIN/classify_line.py" \
    "$SP/1_blastn/LINE_vs_gold.m6" \
    "$SP/0_extract/LINE_query.tsv" \
    "$GOLD" \
    "$SP/2_classify"
RC=$?
echo "classify_line.py exit code: $RC"
if [ "$RC" -ne 0 ]; then
    echo "Conclusion: this species is not evaluable, the guard fired, no triage result is produced."
    exit 0
fi

echo "[4/5] gold-side aggregation (reverse m6: how much of each gold standard LINE the test library covers)"
python3 "$BIN/gold_side_table.py" \
    "$SP/1_blastn/gold_vs_LINE.m6" \
    "$SP/0_extract/LINE_query.tsv" \
    "$GOLD" \
    "$SP/3_gold_side"

echo "[5/5] independent verification"
python3 "$BIN/verify_line.py" \
    "$SP" \
    "$MERGED" \
    "$GOLD" | tee "$SP/4_verify/verify.log"
echo "verify_line.py exit code: ${PIPESTATUS[0]}"

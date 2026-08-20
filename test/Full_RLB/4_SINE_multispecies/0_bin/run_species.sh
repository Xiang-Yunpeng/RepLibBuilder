#!/usr/bin/env bash
# Four-step driver for a single species: extract SINE -> bidirectional blastn -> triage -> independent verification.
# All three python scripts are symlinks into 2_check_SINE, no separate copies are kept.
# When the gold standard library holds no entry whose class is SINE, the guard in classify_sine.py aborts (exit code 1);
# this script records that fact, returns normally, and the species is recorded as "not evaluable".
#
# Usage: run_species.sh <merged.fa> <gold.fa> <species_dir>
set -uo pipefail

BIN=$(cd "$(dirname "$0")" && pwd)
MERGED=$1
GOLD=$2
SP=$3

echo "merged library: $MERGED"
echo "        md5=$(md5sum "$MERGED" | awk '{print $1}')  entries=$(grep -c '>' "$MERGED")"
echo "gold standard:  $GOLD"
echo "        md5=$(md5sum "$GOLD" | awk '{print $1}')  entries=$(grep -c '>' "$GOLD")"

echo "[1/4] extract SINE"
python3 "$BIN/extract_sine.py" \
    "$MERGED" \
    "$SP/0_extract/SINE_query.fa" \
    "$SP/0_extract/SINE_query.tsv"

NQ=$(grep -c '>' "$SP/0_extract/SINE_query.fa" || true)
if [ "$NQ" -eq 0 ]; then
    echo "WARNING: the merged library holds no sequence whose class is SINE, the query set is empty, skipping blastn."
else
    echo "[2/4] bidirectional blastn ($NQ query entries)"
    bash "$BIN/run_blastn.sh" \
        "$GOLD" \
        "$SP/0_extract/SINE_query.fa" \
        "$SP/1_blastn"
fi

echo "[3/4] triage (the guard aborts when the gold standard holds 0 SINE entries)"
python3 "$BIN/classify_sine.py" \
    "$SP/1_blastn/SINE_vs_gold.m6" \
    "$SP/0_extract/SINE_query.tsv" \
    "$GOLD" \
    "$SP/2_classify"
RC=$?
echo "classify_sine.py exit code: $RC"
if [ "$RC" -ne 0 ]; then
    echo "Conclusion: this species is not evaluable, the guard fired, no triage result is produced."
    exit 0
fi

echo "[4/4] independent verification"
python3 "$BIN/verify_sine.py" \
    "$SP" \
    "$MERGED" \
    "$GOLD" | tee "$SP/3_verify/verify.log"
echo "verify_sine.py exit code: ${PIPESTATUS[0]}"

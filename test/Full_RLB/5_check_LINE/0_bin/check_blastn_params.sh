#!/usr/bin/env bash
# Verify that the blastn/makeblastdb algorithm parameters of the LINE version of run_blastn.sh are byte-for-byte identical to the original SINE version.
#
# ★ How this differs from the check script in 4_SINE_multispecies, and why it has to:
#   That one compares "every line starting with spaces followed by -", because the
#   cross-species SINE version keeps even the file names of the original
#   (sine_query / SINE_vs_gold.m6), so a byte-for-byte comparison passes. The LINE
#   version has to rename the database and the outputs to line_query /
#   LINE_vs_gold.m6, so those lines are bound to differ -- copying the original
#   criterion over unchanged would make this check fail forever and leave it
#   meaningless. So here only the **algorithm parameters** are compared (-task/-evalue/
#   -word_size/-num_threads/-outfmt/-dbtype) together with the four tool definition
#   lines, while the path and file name lines are excluded explicitly.
#   The excluded lines are listed separately in the second step for the reader to eyeball, they are not quietly skipped.
set -uo pipefail

BIN=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ORIG=$BIN/../../2_check_SINE/1_blastn/run_blastn.sh
NEW=$BIN/run_blastn.sh

algo() {
    grep -E '^ +-(task|evalue|word_size|num_threads|outfmt|dbtype)|^(FMT|THREADS|BLASTN|MAKEBLASTDB)=' "$1"
}

paths() {
    grep -E '^ +-(in|out|db|query)' "$1"
}

echo "[1/2] algorithm parameter comparison (should show zero differences)"
if diff <(algo "$ORIG") <(algo "$NEW"); then
    echo "OK: algorithm parameters are byte-for-byte identical to $ORIG"
else
    echo "ERROR: algorithm parameters differ from the SINE original, the diff is shown above"
    exit 1
fi

echo
echo "[2/2] excluded path / file name lines (eyeball these, only the sine->line renaming should show up)"
diff <(paths "$ORIG") <(paths "$NEW") || true

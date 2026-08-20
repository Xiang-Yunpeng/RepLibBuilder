#!/usr/bin/env bash
# Verify that the blastn/makeblastdb parameters of the parameterised run_blastn.sh are byte-for-byte identical to the original in 2_check_SINE.
# Only the parameter lines and the tool/thread/outfmt definition lines are compared; the variable names of the two versions were deliberately kept identical, so the difference should be empty.
set -uo pipefail

BIN=$(cd "$(dirname "$0")" && pwd)
ORIG=$BIN/../../2_check_SINE/1_blastn/run_blastn.sh
NEW=$BIN/run_blastn.sh

extract() {
    grep -E '^ +-|^(FMT|THREADS|BLASTN|MAKEBLASTDB)=' "$1"
}

if diff <(extract "$ORIG") <(extract "$NEW"); then
    echo "OK: parameter block is byte-for-byte identical to $ORIG"
else
    echo "ERROR: parameter block differs from the original, the diff is shown above"
    exit 1
fi

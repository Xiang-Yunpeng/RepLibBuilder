#!/usr/bin/env bash
# Run run_species.sh for each species listed in species.tsv, one run.log per species.
# Usage: run_all.sh [species_name ...]      With no argument, every species in the table is run.
set -uo pipefail

BIN=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$BIN/.." && pwd)
LIST=$BIN/species.tsv
WANT="$*"

while IFS=$'\t' read -r sp dir merged gold note; do
    if [ -n "$WANT" ] && [[ " $WANT " != *" $sp "* ]]; then
        continue
    fi
    echo "================ $sp ================"
    bash "$BIN/run_species.sh" \
        "$merged" \
        "$gold" \
        "$ROOT/$dir" 2>&1 | tee "$ROOT/$dir/run.log"
    echo
done < <(tail -n +2 "$LIST")

echo "OK: all species finished"

#!/bin/bash
# merge_repbase.sh
# Simple merge of the rep + app files for the five target species in Repbase
# Usage: bash merge_repbase.sh

# Path configuration
SRC="/data02/xiangyunpeng/Database/RepBase/RepBase30.07.fasta"
DST="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Repbase"

# species -> file prefix mapping
declare -A SPECIES=(
    ["Rice"]="ory"
    ["Fruitfly"]="dro"
    ["Thalecress"]="ath"
    ["Corn"]="gras"
    ["Zebrafish"]="zeb"
)

for species in "${!SPECIES[@]}"; do
    prefix="${SPECIES[$species]}"
    rep_file="${SRC}/${prefix}rep.ref"
    app_file="${SRC}/appendix/${prefix}app.ref"
    out_file="${DST}/${species}/${prefix}_repbase_merged.ref"

    echo ">>> Merging ${species} (${prefix})..."

    if [[ -f "$rep_file" && -f "$app_file" ]]; then
        cat "$rep_file" "$app_file" > "$out_file"
        echo "    OK -> $out_file"
    elif [[ -f "$rep_file" ]]; then
        cat "$rep_file" > "$out_file"
        echo "    [Warn] app file missing, only rep merged -> $out_file"
    else
        echo "    [Error] $rep_file not found, skipped."
    fi
done

echo ""
echo "All done."

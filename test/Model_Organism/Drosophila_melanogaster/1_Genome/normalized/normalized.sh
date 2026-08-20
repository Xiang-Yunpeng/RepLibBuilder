#!/bin/bash

# Enable strict mode
set -euo pipefail

# --- [Path configuration] ---
SPECIES_NAME="Drosophila_melanogaster"

INPUT_GENOME="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Drosophila_melanogaster/1_Genome/Drosophila_melanogaster.fa"
INPUT_GFF="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Drosophila_melanogaster/1_Genome/L14.Chr.gff"

OUTPUT_DIR="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Drosophila_melanogaster/1_Genome/normalized"

# Output files
FINAL_FA="${OUTPUT_DIR}/${SPECIES_NAME}.fa"
FINAL_GFF="${OUTPUT_DIR}/${SPECIES_NAME}.gff"
ID_MAPPING="${OUTPUT_DIR}/id_mapping.tsv"

# --- [ID mapping table] ---
# Format: original ID -> new ID (based on the statistics from the preceding step)
declare -A ID_MAP=(
    ["CM113948.1"]="ChrX"
    ["CM113949.1"]="Chr02L"
    ["CM113950.1"]="Chr02R"
    ["CM113951.1"]="Chr03L"
    ["CM113952.1"]="Chr03R"
    ["CM113953.1"]="Chr04"
    ["CM113954.1"]="ChrY"
    ["JBMFZO010000008.1"]="Contig1"
    ["JBMFZO010000009.1"]="Contig2"
    ["JBMFZO010000010.1"]="Contig3"
    ["JBMFZO010000011.1"]="Contig4"
    ["JBMFZO010000012.1"]="Contig5"
)

# --- [Preparation] ---
mkdir -p "${OUTPUT_DIR}"
echo "Output directory: ${OUTPUT_DIR}"

# Write out the mapping table (for provenance & for use by downstream steps)
echo ""
echo "--- Generating ID mapping table ---"
> "${ID_MAPPING}"
printf "old_id\tnew_id\n" >> "${ID_MAPPING}"
for old_id in "${!ID_MAP[@]}"; do
    printf "%s\t%s\n" "${old_id}" "${ID_MAP[$old_id]}" >> "${ID_MAPPING}"
done
cat "${ID_MAPPING}"

# --- [Step 1 + Step 2] Rename sequence IDs + normalize bases ---
# Use ^(\S+).* to match the whole line, but look up only the first ID (the captured group)
# as the key in the mapping table.
# After substitution the entire verbose description is replaced by a clean short ID.
# seqkit seq -u converts to uppercase at the same time, and -w 60 caps the line width
echo ""
echo "--- [Step 1+2] Renaming FASTA sequence IDs and normalizing bases ---"

seqkit replace \
    -p '^(\S+).*' \
    -r '{kv}' \
    -k <(tail -n +2 "${ID_MAPPING}") \
    -K \
    "${INPUT_GENOME}" \
    | seqkit seq -u -w 60 -o "${FINAL_FA}"

echo "FASTA processing complete: ${FINAL_FA}"

echo ""
echo "--- Sequence IDs after normalization ---"
grep ">" "${FINAL_FA}"

# --- [Step 3] Check and update the GFF file ---
echo ""
echo "--- [Step 3] Checking and updating the GFF file ---"

awk -v mapping_file="${ID_MAPPING}" '
BEGIN {
    FS = OFS = "\t"
    while ((getline line < mapping_file) > 0) {
        if (line ~ /^old_id/) continue
        split(line, a, "\t")
        map[a[1]] = a[2]
    }
    close(mapping_file)
}
{
    if ($0 ~ /^##sequence-region/) {
        n = split($0, parts, " ")
        if (parts[2] in map) {
            parts[2] = map[parts[2]]
        }
        out = parts[1]
        for (i = 2; i <= n; i++) out = out " " parts[i]
        print out
        next
    }
    if ($0 ~ /^#/) { print; next }
    if ($1 in map) {
        $1 = map[$1]
    }
    print
}
' "${INPUT_GFF}" > "${FINAL_GFF}"

echo "GFF processing complete: ${FINAL_GFF}"

# --- [Result checks] ---
echo ""
echo "=================================="
echo "--- FASTA statistics ---"
seqkit stats "${FINAL_FA}"

echo ""
echo "--- Sequence IDs in the FASTA ---"
grep ">" "${FINAL_FA}"

echo ""
echo "--- Chromosome IDs present in the GFF ---"
awk '!/^#/ {print $1}' "${FINAL_GFF}" | sort -u

echo ""
echo "--- All output files ---"
ls -lh "${OUTPUT_DIR}"

echo ""
echo "OK: all done."

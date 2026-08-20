#!/bin/bash

# Enable strict mode
set -euo pipefail

# --- [Path configuration] ---
SPECIES_NAME="Oryza_sativa"

INPUT_GENOME="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Oryza_sativa/1_Genome/ncbi_dataset/data/GCF_034140825.1/GCF_034140825.1_ASM3414082v1_genomic.fna"
INPUT_GFF="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Oryza_sativa/1_Genome/ncbi_dataset/data/GCF_034140825.1/genomic.gff"

OUTPUT_DIR="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Oryza_sativa/1_Genome/normalized"

# Output files
FINAL_FA="${OUTPUT_DIR}/${SPECIES_NAME}.fa"
FINAL_GFF="${OUTPUT_DIR}/${SPECIES_NAME}.gff"
ID_MAPPING="${OUTPUT_DIR}/id_mapping.tsv"

# --- [ID mapping table] ---
# Format: original ID -> new ID
declare -A ID_MAP=(
    ["NC_089035.1"]="chr1"
    ["NC_089036.1"]="chr2"
    ["NC_089037.1"]="chr3"
    ["NC_089038.1"]="chr4"
    ["NC_089039.1"]="chr5"
    ["NC_089040.1"]="chr6"
    ["NC_089041.1"]="chr7"
    ["NC_089042.1"]="chr8"
    ["NC_089043.1"]="chr9"
    ["NC_089044.1"]="chr10"
    ["NC_089045.1"]="chr11"
    ["NC_089046.1"]="chr12"
    ["NC_011033.1"]="chrM"
    ["NC_001320.1"]="chrC"
    ["NC_001751.1"]="chrMp"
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
echo ""
echo "--- [Step 1+2] Renaming FASTA sequence IDs and normalizing bases ---"

seqkit replace \
    -p '^(\S+)' \
    -r '{kv}' \
    -k <(tail -n +2 "${ID_MAPPING}") \
    -K \
    "${INPUT_GENOME}" \
    | seqkit seq -i -u -w 60 -o "${FINAL_FA}"

echo "FASTA processing complete: ${FINAL_FA}"

echo ""
echo "--- Sequence IDs after normalization ---"
grep ">" "${FINAL_FA}"

# --- [Step 3] Update the GFF file accordingly ---
echo ""
echo "--- [Step 3] Updating chromosome IDs in the GFF file ---"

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

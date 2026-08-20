#!/bin/bash

# Enable strict mode
set -euo pipefail

# --- [Path configuration] ---
SPECIES_NAME="Arabidopsis_thaliana"

INPUT_GENOME="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Arabidopsis_thaliana/1_Genome/ncbi_dataset/data/GCF_000001735.4/GCF_000001735.4_TAIR10.1_genomic.fna"
INPUT_GFF="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Arabidopsis_thaliana/1_Genome/ncbi_dataset/data/GCF_000001735.4/genomic.gff"

OUTPUT_DIR="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Arabidopsis_thaliana/1_Genome/normalized"

# Output files
FINAL_FA="${OUTPUT_DIR}/${SPECIES_NAME}.fa"
FINAL_GFF="${OUTPUT_DIR}/${SPECIES_NAME}.gff"
ID_MAPPING="${OUTPUT_DIR}/id_mapping.tsv"

# --- [ID mapping table] ---
# Format: original ID -> new ID
# To switch to another species later, only this mapping table needs editing
declare -A ID_MAP=(
    ["NC_003070.9"]="chr1"
    ["NC_003071.7"]="chr2"
    ["NC_003074.8"]="chr3"
    ["NC_003075.7"]="chr4"
    ["NC_003076.8"]="chr5"
    ["NC_037304.1"]="chrM"
    ["NC_000932.1"]="chrC"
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

# Three-stage pipeline:
# 1) seqkit replace: substitute IDs using the mapping table
#    -p '^(\S+)'     capture the ID before the first space as the key
#    -r '{kv}'       substitute with the value from the mapping table
#    -k              specify the key-value mapping table
#    -K              keep IDs absent from the mapping table unchanged (safety net)
# 2) seqkit seq -i:  keep the ID only, discard the description after the space in the header
# 3) seqkit seq -u -w 60: uppercase the bases + 60 bp per line

seqkit replace \
    -p '^(\S+)' \
    -r '{kv}' \
    -k <(tail -n +2 "${ID_MAPPING}") \
    -K \
    "${INPUT_GENOME}" \
    | seqkit seq -i \
    | seqkit seq -u -w 60 -o "${FINAL_FA}"

echo "FASTA processing complete: ${FINAL_FA}"

# Verification: inspect the new sequence IDs
echo ""
echo "--- Sequence IDs after normalization ---"
grep ">" "${FINAL_FA}"

# --- [Step 3] Update the GFF file accordingly ---
echo ""
echo "--- [Step 3] Updating chromosome IDs in the GFF file ---"

awk -v mapping_file="${ID_MAPPING}" '
BEGIN {
    FS = OFS = "\t"
    # Read the mapping table
    while ((getline line < mapping_file) > 0) {
        if (line ~ /^old_id/) continue
        split(line, a, "\t")
        map[a[1]] = a[2]
    }
    close(mapping_file)
}
{
    # Handle ##sequence-region lines (space-delimited)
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
    # Pass all other comment lines through unchanged
    if ($0 ~ /^#/) { print; next }
    # Data lines: substitute the first column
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

#!/bin/bash

# Enable strict mode: exit immediately if any command fails
set -euo pipefail

# --- [Path configuration] ---

# 1. Input file: Zea mays genome assembly
INPUT_GENOME="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Zea_mays/1_Genome/Zea_mays.fa"

# 2. Output directory: the normalized folder
OUTPUT_DIR="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Zea_mays/1_Genome/normalized"

# 3. Final output file
FINAL_OUTPUT_FILE="${OUTPUT_DIR}/Zea_mays_normalized.fa"

# --- [Start processing] ---

# Make sure the output directory exists
if [ ! -d "${OUTPUT_DIR}" ]; then
    mkdir -p "${OUTPUT_DIR}"
    echo "Created output directory: ${OUTPUT_DIR}"
fi

echo "--- Normalizing genome format ---"
echo "Input file: ${INPUT_GENOME}"
echo "Operations: uppercase the sequence + 60 bp per line"

# Core command: seqkit seq
# -u: convert all bases to uppercase
# -w 60: write 60 bases per line (width)
seqkit seq -u -w 60 "${INPUT_GENOME}" -o "${FINAL_OUTPUT_FILE}"

echo "--- Processing complete ---"
echo "Result saved to: ${FINAL_OUTPUT_FILE}"

# --- [Result checks] ---
echo ""
echo "--- File statistics ---"
seqkit stats "${FINAL_OUTPUT_FILE}"

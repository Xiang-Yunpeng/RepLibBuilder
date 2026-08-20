#!/bin/bash

# --- Script robustness settings ---
set -euo pipefail

# --- File and directory path definitions ---

# Input: Zea mays (maize) genome FASTA file
MERGED_GENOME_FASTA="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Zea_mays/1_Genome/normalized/Zea_mays_normalized.fa"

# Output: directory holding the database files
DATABASE_RESULT_DIR="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Zea_mays/5_RM2_mask/1_RM2/1_build_db/build_db_result"

# Define the database name
DATABASE_NAME="Zea_mays_db"

# --- Main body ---

echo "--- Building the RepeatModeler database for Zea mays ---"
echo "Input genome: ${MERGED_GENOME_FASTA}"
echo "Output directory: ${DATABASE_RESULT_DIR}"
echo "Database name: ${DATABASE_NAME}"

# Make sure the output directory exists
mkdir -p "${DATABASE_RESULT_DIR}"

# Run the BuildDatabase command
# Note: BuildDatabase writes its files into the current working directory, so change into the target directory first
cd "${DATABASE_RESULT_DIR}"

BuildDatabase -name "${DATABASE_NAME}" "${MERGED_GENOME_FASTA}"

echo ""
echo "--- RepeatModeler database for Zea mays built ---"

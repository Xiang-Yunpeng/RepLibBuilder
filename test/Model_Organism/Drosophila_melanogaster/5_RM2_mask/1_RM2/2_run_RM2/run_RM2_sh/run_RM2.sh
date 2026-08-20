#!/bin/bash
#SBATCH --job-name=Dm_RM2
#SBATCH --partition=computer
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err

# --- Script robustness settings ---
set -euo pipefail

# --- File and directory path definitions ---

# Input: path and name of the database built in the previous step (must match the output of the build_db script)
DATABASE_PATH_AND_NAME="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Drosophila_melanogaster/5_RM2_mask/1_RM2/1_build_db/build_db_result/Drosophila_melanogaster_db"

# Output: the RepeatModeler result directory
RUN_RESULT_DIR="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Drosophila_melanogaster/5_RM2_mask/1_RM2/2_run_RM2/run_RM2_result"

# Set the number of threads (kept consistent with SBATCH --cpus-per-task)
THREADS=20

# --- Main body ---

echo "--- Starting the RepeatModeler main program (species: Drosophila melanogaster) ---"
echo "Input database: ${DATABASE_PATH_AND_NAME}"
echo "Output directory: ${RUN_RESULT_DIR}"
echo "Threads used: ${THREADS}"

# Make sure the output directory exists
mkdir -p "${RUN_RESULT_DIR}"

# Run the RepeatModeler command
# Note: RepeatModeler likewise writes a large number of files into the current directory, so change into the result directory first
cd "${RUN_RESULT_DIR}"

# Parameters kept unchanged: -LTRStruct
RepeatModeler -database "${DATABASE_PATH_AND_NAME}" -threads "${THREADS}" -LTRStruct

echo ""
echo "--- RepeatModeler main program finished (species: Drosophila melanogaster) ---"

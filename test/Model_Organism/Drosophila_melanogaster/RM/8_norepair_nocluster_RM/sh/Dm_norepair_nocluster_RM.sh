#!/bin/bash
#SBATCH --job-name=Dm_RM_norepair_nocluster
#SBATCH --partition=computer
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err

set -euo pipefail

# --- Parameter settings ---

# 1. Whole-genome file path (Drosophila melanogaster)
GENOME_INPUT="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Drosophila_melanogaster/1_Genome/normalized/Drosophila_melanogaster.fa"

# 2. RLB library (norepair_nocluster : one of the 2x2 in the Stage-2 main figure)
FINAL_LIBRARY="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Drosophila_melanogaster/TE_lib/RLB/libs/norepair_nocluster/Dm_norepair_nocluster.fa"

# 3. Output directory path
OUTPUT_DIR="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Drosophila_melanogaster/RM/8_norepair_nocluster_RM/result"

# 4. Number of parallel jobs (total cores used by RMBlast = 4 * 4 = 16, matching cpus-per-task)
PARALLEL_JOBS=4

# --- RepeatMasker command ---

echo "=================================================="
echo "Annotating the Drosophila melanogaster genome with the norepair_nocluster library..."
echo "Input genome: ${GENOME_INPUT}"
echo "Custom library: ${FINAL_LIBRARY}"
echo "Output directory: ${OUTPUT_DIR}"
echo "Parallel jobs: ${PARALLEL_JOBS} (will use $((${PARALLEL_JOBS}*4)) CPU cores)"
echo "=================================================="

# Make sure the output directory exists
mkdir -p "${OUTPUT_DIR}"

RepeatMasker \
  -engine ncbi \
  -pa ${PARALLEL_JOBS} \
  -lib "${FINAL_LIBRARY}" \
  -s \
  -gff \
  -alignments \
  -poly \
  -html \
  -xsmall \
  -dir "${OUTPUT_DIR}" \
  "${GENOME_INPUT}"

echo "=================================================="
echo "Drosophila melanogaster (norepair_nocluster library): annotation complete"
echo "Results saved in: ${OUTPUT_DIR}"
echo "=================================================="

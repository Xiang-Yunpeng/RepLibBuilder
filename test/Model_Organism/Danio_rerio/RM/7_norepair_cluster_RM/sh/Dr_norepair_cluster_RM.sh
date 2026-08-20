#!/bin/bash
#SBATCH --job-name=Dr_RM_norepair_cluster
#SBATCH --partition=computer
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err

set -euo pipefail

# --- Parameter settings ---

# 1. Whole-genome file path (Danio rerio)
GENOME_INPUT="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Danio_rerio/1_Genome/Danio_rerio.fa"

# 2. RLB library (norepair_cluster : one of the 2x2 in the Stage-2 main figure)
FINAL_LIBRARY="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Danio_rerio/TE_lib/RLB/libs/norepair_cluster/Dr_norepair_cluster.fa"

# 3. Output directory path
OUTPUT_DIR="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Danio_rerio/RM/7_norepair_cluster_RM/result"

# 4. Number of parallel jobs (total cores used by RMBlast = 4 * 4 = 16, matching cpus-per-task)
PARALLEL_JOBS=4

# --- RepeatMasker command ---

echo "=================================================="
echo "Annotating the Danio rerio genome with the norepair_cluster library..."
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
echo "Danio rerio (norepair_cluster library): annotation complete"
echo "Results saved in: ${OUTPUT_DIR}"
echo "=================================================="

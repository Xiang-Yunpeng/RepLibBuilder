#!/bin/bash
#SBATCH --job-name=EDTA_Zma
#SBATCH --partition=computer
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err

# --- Script robustness settings ---
set -euo pipefail

# --- File and directory path definitions ---

# Input: the normalized genome FASTA file
GENOME_FASTA="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Zea_mays/1_Genome/normalized/Zea_mays_normalized.fa"

# Output: the EDTA result directory
EDTA_RESULT_DIR="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Zea_mays/4_EDTA_mask/1_EDTA/EDTA_result"

# Set the number of threads (kept consistent with the SLURM --cpus-per-task setting)
THREADS=${SLURM_CPUS_PER_TASK:-20}

# --- Main body ---

echo "--- Starting EDTA (Zea mays) ---"
echo "Job ID: ${SLURM_JOB_ID:-N/A}"
echo "Compute node: $(hostname)"
echo "Start time: $(date)"
echo "Input genome: ${GENOME_FASTA}"
echo "Output directory: ${EDTA_RESULT_DIR}"
echo "Threads used: ${THREADS}"

# Make sure the output directory exists
mkdir -p "${EDTA_RESULT_DIR}"

# EDTA writes its results into the current working directory, so change into the result directory first
cd "${EDTA_RESULT_DIR}"

# Run de novo prediction directly, uniformly with --species others so the comparison with the other tools (HiTE/RepeatModeler2) is fair
# Note: the maize genome (~2.3 Gb) is large, so the run will take considerably longer than for the other species
EDTA.pl \
  --genome "${GENOME_FASTA}" \
  --species others \
  --anno 1 \
  -t "${THREADS}"

echo ""
echo "--- EDTA finished (Zea mays) ---"
echo "End time: $(date)"

#!/bin/bash
#SBATCH --job-name=Zma_HiTE
#SBATCH --partition=computer
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err

# ================= Configuration =================
# Path to the SIF image
SIF_IMAGE="/data02/xiangyunpeng/HiTE/HiTE.sif"

# Input genome path: maize (Zea mays)
INPUT_GENOME="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Zea_mays/1_Genome/normalized/Zea_mays_normalized.fa"

# Output directory: the HiTE_result folder of the maize project
OUTPUT_DIR="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Zea_mays/3_HiTE_mask/1_HiTE/HiTE_result"

# Bind path stays unchanged
BIND_PATH="/data02/xiangyunpeng:/data02/xiangyunpeng"

# Define and create the temporary directory
TEMP_DIR="${OUTPUT_DIR}/temp_work"
mkdir -p $TEMP_DIR

# ================= Run logic =================
echo "Job started at $(date)"
echo "Species: Zea mays (plant)"
echo "Genome: $INPUT_GENOME"
echo "Output: $OUTPUT_DIR"
echo "Temp Dir: $TEMP_DIR"
echo "Threads: $SLURM_CPUS_PER_TASK"

# Run Singularity
# --plant 1 because maize is a plant
# Note: the maize genome (~2.3 Gb) is large, so HiTE will take considerably longer than for the other species
singularity run -B $BIND_PATH $SIF_IMAGE python /HiTE/main.py \
    --genome $INPUT_GENOME \
    --out_dir $OUTPUT_DIR \
    --work_dir $TEMP_DIR \
    --thread $SLURM_CPUS_PER_TASK \
    --plant 1 \
    --annotate 1 \
    --domain 1 \
    --miu 1.3e-08

echo "Job finished at $(date)"

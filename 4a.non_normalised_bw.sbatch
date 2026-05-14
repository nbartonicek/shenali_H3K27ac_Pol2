#!/bin/bash
#SBATCH -J H3K27ac_bw
#SBATCH --partition=rhel_short
#SBATCH --time=0-06:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --array=0-5
#SBATCH -o logs/%A_%a.out
#SBATCH -e logs/%A_%a.err
#SBATCH --mail-type=FAIL

module load samtools
#module load deeptools/3.0.0

PROJECT_NAME="RNAPol2"
PROJECT_DIR="/scratch/users/nbartonicek/projects/shenali_scratch/"${PROJECT_NAME}"_ChIP"

BAM_DIR="${PROJECT_DIR}/results/bowtie2_bam"

# ----------------------------
# Separate output directories
# ----------------------------
BW_CPM_DIR="${PROJECT_DIR}/results/bigwig_CPM_normalised"

mkdir -p \
    "${BW_CPM_DIR}" \
    logs

# ----------------------------
# Get BAM for this array task
# ----------------------------
shopt -s nullglob

BAMS=("${BAM_DIR}"/*.sorted.rmdup.bam)

BAM=${BAMS[$SLURM_ARRAY_TASK_ID]}

BASENAME=$(basename "${BAM}" ".sorted.rmdup.bam")

echo "Processing sample: ${BASENAME}"
echo "BAM: ${BAM}"


# ----------------------------
# 1. dm6-normalised bigWig
# ----------------------------
#bamCoverage \
#    -b "${BAM}" \
#    --normalizeUsing None \
#    --scaleFactor "${SCALE_FACTOR}" \
#    --smoothLength 150 \
#    --binSize 50 \
#    -e 200 \
#    -p "${SLURM_CPUS_PER_TASK}" \
#    -o "${BW_DM6_DIR}/${BASENAME}.dm6norm.bw"

# ----------------------------
# 2. CPM-normalised bigWig
# ----------------------------
bamCoverage \
    -b "${BAM}" \
    --normalizeUsing CPM \
    --smoothLength 150 \
    --binSize 50 \
    -e 200 \
    -p "${SLURM_CPUS_PER_TASK}" \
    -o "${BW_CPM_DIR}/${BASENAME}.CPM.bw"

echo "Finished ${BASENAME}"
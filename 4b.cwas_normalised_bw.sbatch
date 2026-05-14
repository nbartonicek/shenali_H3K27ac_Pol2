#!/bin/bash
#SBATCH -J H3K27ac_csaw_bw
#SBATCH --partition=rhel_short
#SBATCH --time=0-06:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --array=0-5
#SBATCH -o logs/%A_%a.out
#SBATCH -e logs/%A_%a.err
#SBATCH --mail-type=FAIL


module load samtools
# module load deeptools

PROJECT_NAME="RNAPol2"
PROJECT_DIR="/scratch/users/nbartonicek/projects/shenali_scratch/${PROJECT_NAME}_ChIP"

BAM_DIR="${PROJECT_DIR}/results/bowtie2_bam"
BW_DIR="${PROJECT_DIR}/results/bigwig_csaw_normalised"

CSAW_FACTORS="${PROJECT_DIR}/results/csaw_normalisation/${PROJECT_NAME}_ChIP_csaw_norm_factors.tsv"

mkdir -p "${BW_DIR}" logs

# ----------------------------
# Get BAM for this array task
# ----------------------------
shopt -s nullglob
BAMS=("${BAM_DIR}"/*.sorted.rmdup.bam)

BAM="${BAMS[$SLURM_ARRAY_TASK_ID]}"
BASENAME=$(basename "${BAM}" ".sorted.rmdup.bam")

echo "Processing sample: ${BASENAME}"
echo "BAM: ${BAM}"
echo "CSAW factors: ${CSAW_FACTORS}"

# ----------------------------
# Get csaw normalisation factor
# ----------------------------
SCALE_FACTOR=$(awk -v s="${BASENAME}" '
    NR > 1 && $2 == s {
        print $5
    }
' "${CSAW_FACTORS}")

if [ -z "${SCALE_FACTOR}" ]; then
    echo "ERROR: Could not find csaw norm_factor for sample ${BASENAME}"
    exit 1
fi

echo "csaw scale factor: ${SCALE_FACTOR}"

# ----------------------------
# Generate csaw-normalised bigWig
# ----------------------------
bamCoverage \
    -b "${BAM}" \
    --normalizeUsing None \
    --scaleFactor "${SCALE_FACTOR}" \
    --smoothLength 150 \
    --binSize 50 \
    -e 200 \
    -p "${SLURM_CPUS_PER_TASK}" \
    -o "${BW_DIR}/${BASENAME}.csawnorm.bw"

echo "Finished ${BASENAME}"
echo "Output: ${BW_DIR}/${BASENAME}.csawnorm.bw"
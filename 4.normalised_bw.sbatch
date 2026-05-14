#!/bin/bash
#SBATCH -J H3K27ac_dm6_bw
#SBATCH --partition=rhel_short
#SBATCH --time=0-06:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --array=0-5
#SBATCH -o logs/%A_%a.out
#SBATCH -e logs/%A_%a.err
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=nenad.bartonicek@petermac.org


module load samtools

PROJECT_NAME="RNAPol2"
PROJECT_DIR="/scratch/users/nbartonicek/projects/shenali_scratch/"${PROJECT_NAME}"_ChIP"

BAM_DIR="${PROJECT_DIR}/results/bowtie2_bam"
BW_DIR="${PROJECT_DIR}/results/bigwig_dm6_normalised"
DM6_COUNTS="${PROJECT_DIR}/results/dm6/all_samples_human_dm6_counts_"${PROJECT_NAME}".tsv"

mkdir -p "${BW_DIR}" logs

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
# Get sample dm6 count
# ----------------------------
SAMPLE_DM6=$(awk -v s="${BASENAME}" 'NR > 1 && $1 == s {print $3}' "${DM6_COUNTS}")

if [ -z "${SAMPLE_DM6}" ]; then
    echo "ERROR: Could not find dm6 count for sample ${BASENAME}"
    exit 1
fi

# ----------------------------
# Get reference dm6 count
# using minimum dm6 count across samples
# ----------------------------
REF_DM6=$(awk 'NR > 1 {print $3}' "${DM6_COUNTS}" | sort -n | head -n 1)

# ----------------------------
# Compute spike-in scale factor
# ----------------------------
SCALE_FACTOR=$(awk -v ref="${REF_DM6}" -v sample="${SAMPLE_DM6}" 'BEGIN {print ref / sample}')

echo "Sample dm6 reads: ${SAMPLE_DM6}"
echo "Reference dm6 reads: ${REF_DM6}"
echo "Scale factor: ${SCALE_FACTOR}"

# ----------------------------
# Generate dm6 spike-in-normalised bigWig
# ----------------------------
bamCoverage \
    -b "${BAM}" \
    --normalizeUsing None \
    --scaleFactor "${SCALE_FACTOR}" \
    --smoothLength 150 \
    --binSize 50 \
    -e 200 \
    -p "${SLURM_CPUS_PER_TASK}" \
    -o "${BW_DIR}/${BASENAME}.dm6norm.bw"

echo "Finished ${BASENAME}"
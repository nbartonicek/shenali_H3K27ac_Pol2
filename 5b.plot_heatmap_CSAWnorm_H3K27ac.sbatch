#!/bin/bash
#SBATCH -J H3K27ac_csaw_summits
#SBATCH --partition=rhel_short
#SBATCH --time=0-04:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH -o logs/%x_%j.out
#SBATCH -e logs/%x_%j.err
#SBATCH --mail-type=FAIL

# module load deeptools/3.0.0

set -euo pipefail

PROJECT_NAME="H3K27ac"
PROJECT_DIR="/scratch/users/nbartonicek/projects/shenali_scratch/${PROJECT_NAME}_ChIP"

BW_DIR="${PROJECT_DIR}/results/bigwig_csaw_normalised"

ANNOTATION_DIR="/scratch/users/nbartonicek/projects/shenali_scratch/annotation"
BED="${ANNOTATION_DIR}/THP1_ATACseq_6hr_SR_DMSO_summits.bed"

OUT_DIR="${PROJECT_DIR}/results/deeptools_metagene_csaw_normalised"

mkdir -p "${OUT_DIR}" logs

echo "Project: ${PROJECT_NAME}"
echo "BigWig directory: ${BW_DIR}"
echo "BED file: ${BED}"
echo "Output directory: ${OUT_DIR}"

if [ ! -f "${BED}" ]; then
    echo "ERROR: BED file not found: ${BED}"
    exit 1
fi

shopt -s nullglob
BIGWIGS=("${BW_DIR}"/*.csawnorm.bw)

if [ ${#BIGWIGS[@]} -eq 0 ]; then
    echo "ERROR: No csaw-normalised bigWig files found in ${BW_DIR}"
    exit 1
fi

echo "Found ${#BIGWIGS[@]} bigWig files:"
printf '%s\n' "${BIGWIGS[@]}"

# ----------------------------
# Compute matrix over ATAC summits
# +/- 1.5 kb from summit center
# ----------------------------
computeMatrix reference-point \
    --referencePoint center \
    -S "${BIGWIGS[@]}" \
    -R "${BED}" \
    -o "${OUT_DIR}/${PROJECT_NAME}_THP1_ATAC_summits_csawnorm_matrix.gz" \
    -a 1500 \
    -b 1500 \
    --binSize 100 \
    -p "${SLURM_CPUS_PER_TASK}" \
    --missingDataAsZero

# ----------------------------
# Heatmap
# ----------------------------
plotHeatmap \
    -m "${OUT_DIR}/${PROJECT_NAME}_THP1_ATAC_summits_csawnorm_matrix.gz" \
    -o "${OUT_DIR}/${PROJECT_NAME}_THP1_ATAC_summits_csawnorm_heatmap.pdf" \
    --sortUsing mean \
    --heatmapHeight 12 \
    --heatmapWidth 6 \
    --colorMap viridis

# ----------------------------
# Average profile
# ----------------------------
plotProfile \
    -m "${OUT_DIR}/${PROJECT_NAME}_THP1_ATAC_summits_csawnorm_matrix.gz" \
    -o "${OUT_DIR}/${PROJECT_NAME}_THP1_ATAC_summits_csawnorm_profile.pdf" \
    --plotTitle "${PROJECT_NAME} csaw-normalised signal over THP1 ATAC summits" \
    --perGroup \
    --plotHeight 10 \
    --plotWidth 14

echo "Finished deepTools csaw-normalised metagene analysis"
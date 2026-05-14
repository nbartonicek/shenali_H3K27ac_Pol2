#!/bin/bash
#SBATCH -J RNAPol2_metagene_csaw
#SBATCH --partition=rhel_short
#SBATCH --time=0-04:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH -o logs/%x_%j.out
#SBATCH -e logs/%x_%j.err
#SBATCH --mail-type=FAIL

set -euo pipefail

# module load deeptools/3.0.0

SAMPLE_NAME="RNAPol2_ChIP"
PROJECT_DIR="/scratch/users/nbartonicek/projects/shenali_scratch/${SAMPLE_NAME}"

BW_DIR="${PROJECT_DIR}/results/bigwig_csaw_normalised"
ANNOTATION_DIR="/scratch/users/nbartonicek/projects/shenali_scratch/annotation"
BED="${ANNOTATION_DIR}/THP1_4sUseq.bed"

OUT_DIR="${PROJECT_DIR}/results/deeptools_metagene_csaw_normalised"

mkdir -p "${OUT_DIR}" logs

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
# Compute matrix over THP1 ATAC summits
# +/- 1.5 kb from summit center
# ----------------------------
computeMatrix scale-regions \
    -S "${BIGWIGS[@]}" \
    -R "${BED}" \
    -o "${OUT_DIR}/RNAPol2_THP1_4sUseq_gene_body_CPM_matrix.gz" \
    -m 2000 \
    -a 1000 \
    -b 1000 \
    --binSize 50 \
    -p "${SLURM_CPUS_PER_TASK}" \
    --missingDataAsZero

# ----------------------------
# Heatmap
# ----------------------------
plotHeatmap \
    -m "${OUT_DIR}/RNAPol2_THP1_4sUseq_gene_body_CPM_matrix.gz" \
    -o "${OUT_DIR}/RNAPol2_THP1_ATAC_summits_csawnorm_heatmap.pdf" \
    --sortUsing mean \
    --heatmapHeight 12 \
    --heatmapWidth 6 \
    --colorMap viridis

# ----------------------------
# Average profile
# ----------------------------
plotProfile \
    -m "${OUT_DIR}/RNAPol2_THP1_4sUseq_gene_body_CPM_matrix.gz" \
    -o "${OUT_DIR}/RNAPol2_THP1_ATAC_summits_csawnorm_profile.pdf" \
    --plotTitle "RNAPol2 csaw-normalised signal over THP1 ATAC summits" \
    --perGroup \
    --plotHeight 10 \
    --plotWidth 18

echo "Finished deepTools csaw-normalised metagene analysis"
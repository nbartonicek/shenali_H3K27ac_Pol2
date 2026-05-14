#!/bin/bash
#SBATCH -J H3K27ac_summits_dm6
#SBATCH --partition=rhel_short
#SBATCH --time=0-04:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH -o logs/%x_%j.out
#SBATCH -e logs/%x_%j.err
#SBATCH --mail-type=FAIL

# If using module:
# module load deeptools/3.0.0

# If using your mamba env:
#source ~/.bashrc
#conda activate deeptools_env

SAMPLE_NAME="H3K27ac_ChIP"
PROJECT_DIR="/scratch/users/nbartonicek/projects/shenali_scratch/$SAMPLE_NAME"

BW_DIR="${PROJECT_DIR}/results/bigwig_dm6_normalised"
ANNOTATION_DIR="/scratch/users/nbartonicek/projects/shenali_scratch/annotation"
BED="${ANNOTATION_DIR}/THP1_ATACseq_6hr_SR_DMSO_summits.bed"

OUT_DIR="${PROJECT_DIR}/results/deeptools_metagene_dm6_normalised"

mkdir -p "${OUT_DIR}" logs

echo "BigWig directory: ${BW_DIR}"
echo "BED file: ${BED}"
echo "Output directory: ${OUT_DIR}"

if [ ! -f "${BED}" ]; then
    echo "ERROR: BED file not found: ${BED}"
    exit 1
fi

shopt -s nullglob
BIGWIGS=("${BW_DIR}"/*.dm6norm.bw)

if [ ${#BIGWIGS[@]} -eq 0 ]; then
    echo "ERROR: No bigWig files found in ${BW_DIR}"
    exit 1
fi

echo "Found ${#BIGWIGS[@]} bigWig files:"
printf '%s\n' "${BIGWIGS[@]}"

# ----------------------------
# Compute matrix across expressed THP1 genes
# gene body scaled to 2 kb
# plus 1 kb upstream/downstream
# ----------------------------
#computeMatrix scale-regions \
#    -S "${BIGWIGS[@]}" \
#    -R "${BED}" \
#    -o "${OUT_DIR}/H3K27ac_THP1_4sUseq_gene_body_dm6norm_matrix.gz" \
#    -m 2000 \
#    -a 1000 \
#    -b 1000 \
#    --binSize 50 \
#    -p "${SLURM_CPUS_PER_TASK}" \
#    --missingDataAsZero


computeMatrix reference-point \
    --referencePoint center \
    -S "${BIGWIGS[@]}" \
    -R "${BED}" \
    -o "${OUT_DIR}/H3K27ac_THP1_ATAC_summits_dm6norm_matrix.gz" \
    -a 1500 \
    -b 1500 \
    --binSize 100 \
    -p "${SLURM_CPUS_PER_TASK}" \
    --missingDataAsZero


# ----------------------------
# Heatmap
# ----------------------------
plotHeatmap \
    -m "${OUT_DIR}/H3K27ac_THP1_ATAC_summits_dm6norm_matrix.gz" \
    -o "${OUT_DIR}/H3K27ac_THP1_ATAC_summits_dm6norm_heatmap.pdf" \
    --sortUsing mean \
    --heatmapHeight 12 \
    --heatmapWidth 6 \
    --colorMap viridis

# ----------------------------
# Average profile
# ----------------------------
plotProfile \
    -m "${OUT_DIR}/H3K27ac_THP1_ATAC_summits_dm6norm_matrix.gz" \
    -o "${OUT_DIR}/H3K27ac_THP1_ATAC_summits_dm6norm_profile.pdf" \
    --plotTitle "H3K27ac dm6-normalised signal over expressed THP1 genes" \
    --perGroup \
    --plotHeight 10 \
    --plotWidth 14

echo "Finished deepTools metagene analysis"
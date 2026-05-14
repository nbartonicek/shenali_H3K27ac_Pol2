#!/bin/bash
#SBATCH -J H3K27ac_chip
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
module load 
# ----------------------------
# Paths
# ----------------------------
#PROJECT_DIR="/scratch/users/nbartonicek/projects/shenali_scratch/H3K27ac_ChIP"
PROJECT_DIR="/scratch/users/nbartonicek/projects/shenali_scratch/RNAPol2_ChIP"

RAW_DIR="${PROJECT_DIR}"
TRIM_DIR="${PROJECT_DIR}/results/trimgalore"
BAM_DIR="${PROJECT_DIR}/results/bowtie2_bam"
BW_DIR="${PROJECT_DIR}/results/bigwig"

INDEX_DIR="/team_folders/johnstone_lab/reference/fasta/hg19_dm6/bowtie2_index"
PREFIX="hg19_dm6"
BOWTIE_INDEX="${INDEX_DIR}/${PREFIX}"

mkdir -p "${TRIM_DIR}" "${BAM_DIR}" "${BW_DIR}" logs

# ----------------------------
# Get FASTQ for this array task
# ----------------------------
FILES=(${RAW_DIR}/*_R1_001.fastq.gz)

FASTQ=${FILES[$SLURM_ARRAY_TASK_ID]}

BASENAME=$(basename "${FASTQ}" "_R1_001.fastq.gz")

echo "Processing sample: ${BASENAME}"

# ----------------------------
# 1. Trim Galore
# ----------------------------
trim_galore \
    --cores ${SLURM_CPUS_PER_TASK} \
    --fastqc \
    --gzip \
    --quality 20 \
    --length 16 \
    --output_dir "${TRIM_DIR}" \
    "${FASTQ}"

TRIMMED="${TRIM_DIR}/${BASENAME}_R1_001_trimmed.fq.gz"

# ----------------------------
# 2. Bowtie2 alignment
# ----------------------------
bowtie2 \
    -p ${SLURM_CPUS_PER_TASK} \
    -x "${BOWTIE_INDEX}" \
    -U "${TRIMMED}" \
    -S "${BAM_DIR}/${BASENAME}.sam"

cd "${BAM_DIR}"

# ----------------------------
# 3. BAM processing
# ----------------------------
samtools view \
    -@ ${SLURM_CPUS_PER_TASK} \
    -b \
    -q 30 \
    -F 4 \
    "${BASENAME}.sam" \
    -o "${BASENAME}.q30.bam"

samtools sort \
    -@ ${SLURM_CPUS_PER_TASK} \
    -o "${BASENAME}.sorted.bam" \
    "${BASENAME}.q30.bam"

samtools markdup \
    -@ ${SLURM_CPUS_PER_TASK} \
    -r \
    "${BASENAME}.sorted.bam" \
    "${BASENAME}.sorted.rmdup.bam"

samtools index \
    -@ ${SLURM_CPUS_PER_TASK} \
    "${BASENAME}.sorted.rmdup.bam"
# ----------------------------
# 4. bigWig generation
# ----------------------------
#bamCoverage \
#    -b "${BASENAME}.sorted.rmdup.bam" \
#    --normalizeUsing CPM \
#    --smoothLength 150 \
#    --binSize 50 \
#    -e 200 \
#    -p ${SLURM_CPUS_PER_TASK} \
#    -o "${BW_DIR}/${BASENAME}.CPM.bw"
#
#echo "Finished ${BASENAME}"
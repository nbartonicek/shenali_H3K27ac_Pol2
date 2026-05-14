#!/bin/bash
#SBATCH -J H3K27ac_bwa_dm6
#SBATCH --partition=rhel_short
#SBATCH --time=0-06:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --array=0-5
#SBATCH -o logs/%A_%a.out
#SBATCH -e logs/%A_%a.err
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=nenad.bartonicek@petermac.org

module purge
module load bwa
module load samtools

# ----------------------------
# Paths
# ----------------------------
PROJECT_DIR="/scratch/users/nbartonicek/projects/shenali_scratch/H3K27ac_ChIP"

TRIM_DIR="${PROJECT_DIR}/results/trimgalore"
BAM_DIR="${PROJECT_DIR}/results/bwa_bam"
DM6_DIR="${PROJECT_DIR}/results/dm6"

INDEX_DIR="/team_folders/johnstone_lab/reference/indices/hg19_dm6/bwa"
PREFIX="hg19_dm6"
BWA_INDEX="${INDEX_DIR}/${PREFIX}"

mkdir -p "${BAM_DIR}" "${DM6_DIR}" logs

# ----------------------------
# Get trimmed FASTQ for this array task
# ----------------------------
FILES=("${TRIM_DIR}"/*_R1_001_trimmed.fq.gz)

FASTQ="${FILES[$SLURM_ARRAY_TASK_ID]}"
BASENAME=$(basename "${FASTQ}" "_R1_001_trimmed.fq.gz")

echo "Processing sample: ${BASENAME}"
echo "Trimmed FASTQ: ${FASTQ}"
echo "BWA index: ${BWA_INDEX}"

# ----------------------------
# 1. BWA alignment, filter, sort
# ----------------------------
bwa mem \
  -t "${SLURM_CPUS_PER_TASK}" \
  "${BWA_INDEX}" \
  "${FASTQ}" \
  | samtools view \
      -@ "${SLURM_CPUS_PER_TASK}" \
      -b \
      -q 30 \
      -F 4 \
      - \
  | samtools sort \
      -@ "${SLURM_CPUS_PER_TASK}" \
      -o "${BAM_DIR}/${BASENAME}.sorted.bam" \
      -

# ----------------------------
# 2. Index BAM
# ----------------------------
samtools index \
  -@ "${SLURM_CPUS_PER_TASK}" \
  "${BAM_DIR}/${BASENAME}.sorted.bam"

# ----------------------------
# 3. Count human vs dm6 mapped reads for this sample
# ----------------------------
OUT="${DM6_DIR}/${BASENAME}.human_dm6_counts.tsv"

echo -e "sample\thuman_mapped_reads\tdm6_mapped_reads" > "${OUT}"

samtools idxstats "${BAM_DIR}/${BASENAME}.sorted.bam" \
  | awk -v sample="${BASENAME}" '
      BEGIN {
          dm_reads = 0
          human_reads = 0
      }

      /^dm_/ {
          dm_reads += $3
      }

      !/^dm_/ && $1 != "*" {
          human_reads += $3
      }

      END {
          print sample "\t" human_reads "\t" dm_reads
      }
  ' >> "${OUT}"

echo "Finished ${BASENAME}"
echo "BAM: ${BAM_DIR}/${BASENAME}.sorted.bam"
echo "Counts: ${OUT}"
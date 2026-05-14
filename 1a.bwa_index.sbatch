#!/bin/bash
#SBATCH -J bwa_index                          # set name for job
#SBATCH --partition=rhel_short               # set partition
#SBATCH --time=0-06:00                       # set walltime
#SBATCH --cpus-per-task=8                    # number of CPUs
#SBATCH --mem=128G                           # total memory
#SBATCH -o logs/%j.out                       # stdout
#SBATCH -e logs/%j.err                       # stderr
#SBATCH --mail-type=ALL                      # email notifications

# ----------------------------
# Load environment
# ----------------------------
# mamba activate bwa

module load bwa

# ----------------------------
# Paths
# ----------------------------
REF_DIR="/team_folders/johnstone_lab/reference/fasta/hg19_dm6"
FASTA="${REF_DIR}/Homo_sapiens.GRCh37.73.dna.toplevel_dm6.fa"

INDEX_DIR="/team_folders/johnstone_lab/reference/indices/hg19_dm6/bwa"
PREFIX="hg19_dm6"

mkdir -p "${INDEX_DIR}"
mkdir -p logs

# ----------------------------
# Check bwa
# ----------------------------
which bwa
bwa 2>&1 | head

# ----------------------------
# Build index
# ----------------------------
bwa index \
  -p "${INDEX_DIR}/${PREFIX}" \
  "${FASTA}"

echo "BWA index completed."
echo "Index files located in: ${INDEX_DIR}"
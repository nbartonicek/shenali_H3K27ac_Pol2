#!/bin/bash
#SBATCH -J bowtie2_index                      # set name for job
#SBATCH --partition=rhel_short               # set partition
#SBATCH --time=0-06:00                       # set walltime
#SBATCH --cpus-per-task=8                    # number of CPUs
#SBATCH --mem=128G                            # total memory
#SBATCH -o logs/%j.out                       # stdout
#SBATCH -e logs/%j.err                       # stderr
#SBATCH --mail-type=ALL                      # email notifications
#SBATCH --mail-user=nenad.bartonicek@petermac.org

# ----------------------------
# Load environment
# ----------------------------
#mamba activate bowtie2

# ----------------------------
# Paths
# ----------------------------
REF_DIR="/team_folders/johnstone_lab/reference/fasta/hg19_dm6"
FASTA="${REF_DIR}/Homo_sapiens.GRCh37.73.dna.toplevel_dm6.fa"

INDEX_DIR="${REF_DIR}/bowtie2_index"
PREFIX="hg19_dm6"

mkdir -p "${INDEX_DIR}"
mkdir -p logs

# ----------------------------
# Check bowtie2
# ----------------------------
which bowtie2
bowtie2-build --version

# ----------------------------
# Build index
# ----------------------------
bowtie2-build \
  --threads ${SLURM_CPUS_PER_TASK} \
  "${FASTA}" \
  "${INDEX_DIR}/${PREFIX}"

echo "Bowtie2 index completed."
echo "Index files located in: ${INDEX_DIR}"

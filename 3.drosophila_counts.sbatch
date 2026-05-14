#!/bin/bash

module load samtools

PROJECT_NAME="H3K27ac"
PROJECT_DIR="/scratch/users/nbartonicek/projects/shenali_scratch/"${PROJECT_NAME}"_ChIP"
#PROJECT_DIR="/scratch/users/nbartonicek/projects/shenali_scratch/H3K27ac_ChIP"

BAM_DIR="${PROJECT_DIR}/results/bowtie2_bam"
DM6_DIR="${PROJECT_DIR}/results/dm6"

mkdir -p "${DM6_DIR}"

OUT="${DM6_DIR}/all_samples_human_dm6_counts_"${PROJECT_NAME}".tsv"

echo -e "sample\thuman_mapped_reads\tdm6_mapped_reads" > "${OUT}"

shopt -s nullglob

BAMS=("${BAM_DIR}"/*.sorted.rmdup.bam)

echo "Found ${#BAMS[@]} BAM files"

for BAM in "${BAMS[@]}"; do
    BASENAME=$(basename "${BAM}" ".sorted.rmdup.bam")

    echo "Processing: ${BASENAME}"
    echo "BAM: ${BAM}"

    if [ ! -f "${BAM}.bai" ]; then
        echo "Index missing. Creating index..."
        samtools index "${BAM}"
    fi

    samtools idxstats "${BAM}" \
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

done

echo "Done."
echo "Counts written to: ${OUT}"
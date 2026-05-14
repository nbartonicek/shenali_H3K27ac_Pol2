#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(csaw)
  library(edgeR)
  library(Rsamtools)
  library(dplyr)
  library(readr)
  library(tibble)
})

# -----------------------------
# Project paths
# -----------------------------
base_dir <- "/Volumes/bioinf_scratch/users/nbartonicek/projects/shenali_scratch"

projects <- c(
  "H3K27ac_ChIP",
  "RNAPol2_ChIP"
)

# -----------------------------
# Function to calculate csaw norm factors
# -----------------------------
calc_csaw_norm_factors <- function(project_name) {
  
  message("Processing project: ", project_name)
  
  project_dir <- file.path(base_dir, project_name)
  bam_dir <- file.path(project_dir, "results", "bowtie2_bam")
  out_dir <- file.path(project_dir, "results", "csaw_normalisation")
  
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  bam.files <- list.files(
    bam_dir,
    pattern = "\\.sorted\\.rmdup\\.bam$",
    full.names = TRUE
  )
  
  if (length(bam.files) == 0) {
    warning("No deduplicated BAMs found for: ", project_name)
    return(NULL)
  }
  
  names(bam.files) <- basename(bam.files) |>
    sub("\\.sorted\\.rmdup\\.bam$", "", x = _)
  
  message("Found ", length(bam.files), " BAM files")
  
  # Ensure BAM indexes exist
  for (bam in bam.files) {
    bai1 <- paste0(bam, ".bai")
    bai2 <- sub("\\.bam$", ".bai", bam)
    
    if (!file.exists(bai1) && !file.exists(bai2)) {
      message("Indexing missing BAM index: ", bam)
      indexBam(bam)
    }
  }
  
  # -----------------------------
  # csaw parameters
  # -----------------------------
  # Set pe = "none" for single-end ChIP-seq.
  # If these are paired-end BAMs, change to pe = "both".
  param <- readParam(
    minq = 30,
    dedup = FALSE,
    pe = "none"
  )
  
  # -----------------------------
  # Count large genomic bins
  # -----------------------------
  binned <- windowCounts(
    bam.files,
    bin = TRUE,
    width = 10000,
    param = param
  )
  
  # -----------------------------
  # Calculate normalisation factors
  # -----------------------------
  binned <- normFactors(binned)
  
  norm_df <- tibble(
    project = project_name,
    sample = names(bam.files),
    bam = unname(bam.files),
    total_reads = binned$totals,
    norm_factor = binned$norm.factors,
    effective_library_size = binned$totals * binned$norm.factors
  )
  
  out_file <- file.path(out_dir, paste0(project_name, "_csaw_norm_factors.tsv"))
  write_tsv(norm_df, out_file)
  
  message("Written: ", out_file)
  
  return(norm_df)
}

# -----------------------------
# Run for both projects
# -----------------------------
all_norm_factors <- bind_rows(
  lapply(projects, calc_csaw_norm_factors)
)

# -----------------------------
# Write combined table
# -----------------------------
combined_out <- file.path(
  base_dir,
  "combined_H3K27ac_RNAPol2_csaw_norm_factors.tsv"
)

write_tsv(all_norm_factors, combined_out)

message("Combined output written to: ", combined_out)

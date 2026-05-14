#devtools::load_all("/scratch/users/nbartonicek/macpie_vignettes/")
#library(macpie)
suppressPackageStartupMessages(
  library(enrichR)
)
#library(randomForest)
#library(AUCell)
library(limma)
library(gtools)
library(purrr)
#library(fuzzyjoin)
#library(seqgendiff)
library(ggrepel)
library(patchwork)
#library(UpSetR)
#remotes::install_github("immunogenomics/LISI")
library(reticulate)
#library(harmony)
library(cowplot)
#library(scIntegrationMetrics)
library(fgsea)
library(dplyr)
library(tidyr)
library(data.table)
library(pheatmap)
library(RColorBrewer)
library(future)
library(future.apply)
library(progressr)
library(edgeR)
library(R.utils)
library(Seurat)
library(tibble)
## R Markdown

### 1.1 Directory structure

project_name <- "PMC283"
table_dir<-paste0("../results/tables/",project_name,"/")
system(paste0("mkdir -p ",table_dir))
figure_dir<-paste0("../results/figures/",project_name,"/")
system(paste0("mkdir -p ",figure_dir))
robjects_dir<-paste0("../result/robjects/",project_name,"/")

system(paste0("mkdir -p ",robjects_dir))

### 1.2 Import data

load("../result/robjects/mac_sct_harmony.Rdata")


mac <- mac_sct_harmony
mac@meta.data  <- mac@meta.data %>%
  dplyr::mutate(combined_id=gsub("2'_Deoxy_5_Fluorocytidine","2_Deoxy_5_Fluorocytidine",combined_id))
mac$epi_inhibitors <- as.character(mac$epi_inhibitors)

mac$epi_inhibitors[
  grepl("2_Deoxy_5_Fluorocytidine", mac$combined_id)
] <- "2_Deoxy_5_Fluorocytidine"

# -------------------------
# 0) Define what "condition" is
# -------------------------
# We'll model at the combined_id level (pseudo-bulk).
# Make sure combined_id exists and has DMSO etc.
stopifnot("combined_id" %in% colnames(mac@meta.data))

# -------------------------
# 1) Pseudobulk counts per combined_id
# -------------------------
# Sum raw counts across cells within each combined_id
pb <- AggregateExpression(
  mac,
  group.by = "combined_id",
  assays = "RNA",
  slot = "counts",
  return.seurat = FALSE
)

counts <- pb$RNA  # genes x combined_id
counts <- as.matrix(counts)
colnames(counts)<-gsub("-","_",colnames(counts))
# -------------------------
# 2) Build sample-level metadata aligned to counts columns
# -------------------------
meta <- mac@meta.data %>%
  as.data.frame() %>%
  rownames_to_column("cell_id") %>%
  filter(!is.na(combined_id)) %>%
  group_by(combined_id) %>%
  summarise(
    epi_inhibitors  = first(epi_inhibitors),
    CDK_inhibitors  = first(CDK_inhibitors),
    Treatment_1     = gsub("'", "", first(Treatment_1)),
    Concentration_1 = first(Concentration_1),
    .groups = "drop"
  ) %>%
  mutate(
    combined_id = gsub("-", "_", combined_id),

    # clean concentration string (prevents 0.5000000 formatting)
    conc_str = format(Concentration_1, trim = TRUE, scientific = FALSE),

    # fold concentration into epi_factor (dose-specific epi levels)
    epi_factor = ifelse(
      is.na(epi_inhibitors),
      "None",
      paste0(as.character(epi_inhibitors), "_", conc_str)
    ),

    # CDK factor unchanged
    cdk_factor = ifelse(
      is.na(CDK_inhibitors),
      "None",
      as.character(CDK_inhibitors)
    ),

    epi_factor = factor(epi_factor),
    cdk_factor = factor(cdk_factor)
  )

# Keep only columns present in counts
meta <- meta %>% dplyr::filter(gsub("-","_",combined_id) %in% gsub("-","_",colnames(counts)))
counts <- counts[, meta$combined_id, drop = FALSE]

# -------------------------
# 3) Define factors: epi and cdk (including "None" for single agents and DMSO)
# -------------------------
# "None" means absent.
meta$epi_factor <- ifelse(is.na(meta$epi_factor), "None", as.character(meta$epi_factor))
meta$cdk_factor <- ifelse(is.na(meta$cdk_factor), "None", as.character(meta$cdk_factor))

meta$epi_factor <- factor(meta$epi_factor)
meta$cdk_factor <- factor(meta$cdk_factor)

# Optionally: restrict to DMSO + singles + combos only (recommended)
# Keep rows where (epi=None or cdk=None or both present) plus DMSO
# If you have other weird controls, filter them out here.
# meta <- meta %>% filter(Treatment_1 != "Staurosporine") # example
# counts <- counts[, meta$combined_id, drop=FALSE]


# -------------------------
# 4) Fit ONE global edgeR QL model
# -------------------------

synergy_fit <- "../result/robjects/synergy_global_edgeR_fit_perConc.Rdata"
if(!file.exists(synergy_fit)){
  meta <- meta %>%
  mutate(
    cdk_factor = relevel(cdk_factor, "None"),
    epi_factor = relevel(epi_factor, "None")
  )

  design <- model.matrix(~ epi_factor * cdk_factor, data = meta)

  y <- DGEList(counts = counts)
  keep <- filterByExpr(y, design = design)
  y <- y[keep, , keep.lib.sizes = FALSE]
  
  y <- calcNormFactors(y)
  y <- estimateDisp(y, design, robust=T)
  fit <- glmQLFit(y, design,robust=T)
  
  # Save the fitted model too (useful later)
  dir.create("../results/robjects", recursive = TRUE, showWarnings = FALSE)
  save(fit, y, design, meta, file =synergy_fit)
} else {
  load(synergy_fit)
}
# -------------------------
# 5) Extract synergy tests for every EPI x CDK interaction term
# -------------------------
coef_names <- colnames(fit$coefficients)

# Interaction terms look like: epi_factorX:cdk_factorY
int_idx <- grep("epi_factor.*:cdk_factor", coef_names)

i <- as.integer(commandArgs(trailingOnly=TRUE)[1])

system(paste0("mkdir -p ",paste0(robjects_dir,"/glmQLFTest/")))
  
temp_file<-paste0(robjects_dir,"/glmQLFTest/",i,".Rdata")
#if(!file.exists(temp_file)){
  cat(i)
  cat("\n")
  coef_name <- coef_names[int_idx[i]]                 # e.g. "epi_factorX:cdk_factorY"
  parts     <- strsplit(coef_name, ":", fixed = TRUE)[[1]]
  epi_term  <- parts[1]                      # "epi_factorX"
  cdk_term  <- parts[2]   

  contrast <- rep(0, ncol(design))
  names(contrast) <- colnames(design)
  contrast[epi_term]  <- 1
  contrast[cdk_term]  <- 1
  contrast[coef_name] <- 1


  qlf <- glmQLFTest(fit, contrast = contrast)

  top_table <- topTags(qlf, n = Inf)$table %>%
      rownames_to_column("gene")

  colnames(top_table) <- c("gene", "log2FC", "logCPM", "F", "PValue", "p_value_adj")

  save(top_table, file = temp_file)
#}


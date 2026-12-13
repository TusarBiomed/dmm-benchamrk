
library(EpiDISH)
library(TOAST)
library(CARseq)
library(csSAM)
library(lrcde)
library(CDSeq)

library(DESeq2)

# DESeq2 reference on sorted-cell pseudobulk

run_deseq2 <- function(counts, coldata, ref_level = "IPMN") {

  dds <- DESeq2::DESeqDataSetFromMatrix(counts, coldata, ~ class)
  
  dds$class <- relevel(dds$class, ref = ref_level)
  dds <- DESeq2::DESeq(dds)
  DESeq2::results(dds)
}

# Subset gene-level counts to samples of a given cell type
prepare_sorted_counts <- function(gCounts, subGroup, cell_type) {
  
  ids <- subGroup$Source.Name[
    subGroup$condition %in% c("PDAC", "IPMN") &
      subGroup$cell.type == cell_type
  ]
  
  gCounts[, colnames(gCounts) %in% ids, drop = FALSE]
}


# CARseq wrapper

run_carseq <- function(counts, cell_matrix, groups, cores = 4) {
  
  CARseq::run_CARseq(
    count_matrix = counts,
    cellular_proportions = t(cell_matrix),
    groups = groups,
    formula = NULL,
    data = NULL,
    cores = cores
  )
}

# TOAST wrapper — returns csTest output for monocytes and neutrophils

run_toast <- function(counts, prop_matrix, group_vec) {
  
  design <- data.frame(disease = as.factor(group_vec))
  
  d_out <- TOAST::makeDesign(design, prop_matrix)
  fit <- TOAST::fitModel(d_out, counts)
  
  list(
    mono = TOAST::csTest(fit, coef = "disease", cell_type = "Monocytes"),
    neu  = TOAST::csTest(fit, coef = "disease", cell_type = "Neutrophils")
  )
}

# csSAM — returns full csSam object

run_cssam <- csSamWrapper(
  t(counts), t(cell_matrix), sam_group,
  nperms = nperms,
  standardize = TRUE,
  medianCenter = TRUE,
  fileName = NULL
)

# LRCDE wrapper — returns estimated proportions and DE results

run_lrcde <- function(counts, ref, sam_group) {
  
  cp_est <- decon.cell.props(t(counts), 
                             t(ref))
  
  res <- lrcde(
    t(counts), 
    cp_est, 
    sam_group,
    output.file = NULL,
    VERBOSE = FALSE,
    method = "dual",
    direction = "two.sided"
  )
  
  list(props = cp_est, results = res)
}

# EpiDISH — returns RPC proportions

run_epidish <- function(counts, ref, nmarker = 1000) {
  
  refinx <- findRefinx(counts, nmarker = nmarker)
  
  Y      <- counts[refinx, , drop = FALSE]
  refM   <- as.matrix(exp(ref[refinx, , drop = FALSE]))
  
  EpiDISH::epidish(beta.m = Y, ref.m = refM, method = "RPC")$estF
}


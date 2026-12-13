
# Load the reference data
load_reference <- function(ref_path = "~/ctDyn/refProf.RData",
                           tab_path = "~/ctDyn/fullTab.csv") {
  env <- new.env()
  
  load(ref_path, envir = env)
  
  sar <- read.csv(tab_path, stringsAsFactors = FALSE)
  list(refProf = env$refProf, sar = sar)
}

# Build coldata for PDAC + IPMN (monocytes and LDN only)

build_coldata <- function(sar, root = "/home/tusar/ctDyn") {
  pick <- function(cond) {
    
    ids <- sar$Source.Name[
      
      (sar$condition == cond & sar$cell.type == "Monocyte") |
        (sar$condition == cond & sar$cell.type == "LDN")
    ]
    
    ids <- gsub("\\ ", "_", ids)
    
    data.frame(
      files = file.path(root, paste0("Quant", cond), ids, "quant.sf"),
      names = ids,
      class = cond,
      stringsAsFactors = FALSE
    )
    
  }
  
  rbind(pick("IPMN"), pick("PDAC"))
}

# Quantify with tximeta and aggregate to gene level, restricted to refProf genes

quantify_gene_counts <- function(coldata, refProf) {
  require_pkg("tximeta")
  require_pkg("SummarizedExperiment")
  
  se     <- tximeta::tximeta(coldata)
  
  gse    <- tximeta::summarizeToGene(se)
  
  counts <- round(SummarizedExperiment::assay(gse, 1))
  
  counts[rownames(counts) %in% rownames(refProf), 
         , drop = FALSE]
}

library(dplyr)

# Filter paired samples (Monocyte + LDN both present)

filter_paired_samples <- function(sar, conds = c("IPMN", "PDAC")) {

  sar %>%
    filter(
      condition %in% conds,
      cell.type %in% c("Monocyte", "LDN")
    ) %>%
    group_by(individual) %>%
    filter(all(c("Monocyte", "LDN") %in% cell.type)) %>%
    ungroup()
}

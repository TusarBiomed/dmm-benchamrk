# Shared settings. Run all scripts from the project root.

DATA_FILE    <- "data/all.RData"
RESULTS_DIR  <- "results"
FIGURE_DIR   <- file.path(RESULTS_DIR, "figures")
TABLE_DIR    <- file.path(RESULTS_DIR, "tables")
PSEUDO_FILE  <- file.path(RESULTS_DIR, "pseudobulk.RData")
METHODS_FILE <- file.path(RESULTS_DIR, "benchmark_methods.RData")

FDR_CUTOFF <- 0.1
SEED       <- 2024
CELL_TYPES <- c("Monocytes", "Neutrophils")   # column order of refProf
WONG       <- c(Monocytes = "#0072B2", Neutrophils = "#E69F00")

dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR,  recursive = TRUE, showWarnings = FALSE)

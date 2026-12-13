# Quantification import and pseudo-bulk mixtures (PDAC vs IPMN).

source("setup.R")
library(tximeta)
library(SummarizedExperiment)
library(dplyr)
library(rBeta2009)

load("data/refProf.RData")
sar <- read.csv("data/fullTab.csv")

sel <- sar %>%
  filter(condition %in% c("IPMN", "PDAC"), cell.type %in% c("Monocyte", "LDN")) %>%
  arrange(condition)

names_ <- gsub(" ", "_", sel$Source.Name)
coldata_IPPD <- data.frame(
  files = file.path("data/quant", sel$condition, names_, "quant.sf"),
  names = names_,
  class = sel$condition
)
stopifnot(all(file.exists(coldata_IPPD$files)))

se  <- tximeta(coldata_IPPD)
gse <- summarizeToGene(se)

# Same genes in the same order as the reference profile
gCountsIPPD <- round(assay(gse, "counts"))[rownames(refProf), ]

# Keep individuals that have both cell types
subGroup <- sel %>%
  mutate(Source.Name = gsub(" ", "_", Source.Name)) %>%
  group_by(individual) %>%
  filter(all(c("Monocyte", "LDN") %in% cell.type)) %>%
  ungroup()

# Mix the two pure profiles of each individual with random proportions
set.seed(SEED)
individuals <- unique(subGroup$individual)
true_prop   <- matrix(NA_real_, 2, length(individuals),
                      dimnames = list(CELL_TYPES, individuals))
IPPD_counts <- matrix(NA_real_, nrow(gCountsIPPD), length(individuals),
                      dimnames = list(rownames(gCountsIPPD), individuals))

for (pid in individuals) {
  own <- subGroup[subGroup$individual == pid, ]
  ids <- own$Source.Name[match(c("Monocyte", "LDN"), own$cell.type)]
  p   <- as.numeric(rdirichlet(1, c(1, 1)))
  pure <- gCountsIPPD[, ids]
  cpm  <- sweep(pure, 2, colSums(pure), "/")
  IPPD_counts[, pid] <- round(as.vector(cpm %*% p) * 2e7)
  true_prop[, pid]   <- p
}

modelDat <- data.frame(
  pid   = individuals,
  class = subGroup$condition[match(individuals, subGroup$individual)]
)

save(gCountsIPPD, IPPD_counts, true_prop, modelDat, subGroup, coldata_IPPD,
     refProf, file = PSEUDO_FILE)

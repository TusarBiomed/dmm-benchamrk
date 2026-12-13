
source("Data Preparation/setup.R")
library(EpiDISH)
library(TOAST)
library(CARseq)
library(csSAM)
library(lrcde)
library(CDSeq)
load(PSEUDO_FILE)

library(DESeq2)
load(PSEUDO_FILE)

des <- list()
for (type in c("Monocyte", "LDN")) {
  ids <- subGroup$Source.Name[subGroup$cell.type == type]
  cd  <- coldata_IPPD[coldata_IPPD$names %in% ids, ]
  cd$class <- factor(cd$class, 
                     levels = c("IPMN", "PDAC"))
  
  dds <- DESeqDataSetFromMatrix(gCountsIPPD[, cd$names], 
                                cd, ~ class)
  
  des[[type]] <- results(DESeq(dds))
}

dseq_IPPD_mono <- des[["Monocyte"]]
dseq_IPPD_LDN  <- des[["LDN"]]

save(dseq_IPPD_mono, dseq_IPPD_LDN, file = file.path(RESULTS_DIR, "deseq2.RData"))

set.seed(SEED)
ref_linear <- exp(refProf) # refProf is on the log scale
group <- ifelse(modelDat$class == "PDAC", 2, 1)

## Cell-type proportions
markers <- findRefinx(IPPD_counts, nmarker = 1000)

epi_prop <- t(epidish(beta.m = IPPD_counts[markers, ],
                      ref.m = ref_linear[markers, ], method = "RPC")$estF)

lrc_fit <- decon.cell.props(t(IPPD_counts), t(ref_linear))

cds <- CDSeq(bulk_data = IPPD_counts, cell_type_number = 2, beta = 0.5,
             alpha = 5, mcmc_iterations = 700, cpu_number = 4,
             dilution_factor = 10, reference_gep = ref_linear)

## Cell-type-specific differential expression 
design <- makeDesign(data.frame(disease = factor(group)), t(epi_prop))

toast  <- csTest(fitModel(design, IPPD_counts), coef = "disease", cell_type = NULL)

carseq <- run_CARseq(count_matrix = IPPD_counts,
                     cellular_proportions = t(true_prop),
                     groups = group, formula = NULL, data = NULL, cores = 4)

cssam <- csSamWrapper(t(IPPD_counts), t(true_prop), factor(group),
                      nperms = 300, standardize = TRUE, medianCenter = TRUE,
                      fileName = file.path(FIGURE_DIR, "csSAM.pdf"))

lrc_de <- lrcde(t(IPPD_counts), lrc_fit, factor(group),
                output.file = file.path(TABLE_DIR, "lrcde.csv"),
                method = "dual", direction = "two.sided")

# Proportion matrices: cell types in rows, samples in columns
prop_est <- list(EpiDISH = epi_prop, LRCDE = t(lrc_fit), CDSeq = cds$estProp)

save(prop_est, toast, carseq, cssam, lrc_de, file = METHODS_FILE)

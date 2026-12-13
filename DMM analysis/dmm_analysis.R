# Fit DMM and run Wald tests.

source("Data Preparation/setup.R")
library(tensorflow)
source("DMM/dmm_model.R")
load(PSEUDO_FILE)

ippdCall <- newOptDMM(IPPD_counts, modelDat, refProf, design = ~ class)
ippdMod  <- newDMM(ncol(IPPD_counts), modelDat, refProf, ~ class)


x <- tf$constant(t(IPPD_counts), dtype = "float64")
with(tf$GradientTape() %as% tape1, {
  with(tf$GradientTape() %as% tape2, {
    loss_value <- ippdMod(x)
  })
  
  grad <- tape2$gradient(loss_value, ippdMod$trainable_variables)

})

ippdDerivs <- lapply(tape1$gradient(grad, 
                                    ippdMod$trainable_variables), 
                     function(h) {
                       se <- sqrt(1 / as.array(h))
                       se[!is.finite(se)] <- NA
                       se
})

# Row 2 of the coefficient array is the disease effect (PDAC vs IPMN)
ippdRes <- list(lapply(1:2, 
                       function(k) {
                         est  <- ippdCall[[1]][2, , k]
                         se   <- ippdDerivs[[1]][2, , k]
                         stat <- est / se
                         pval <- 2 * pnorm(-abs(stat))
                         data.frame(genes = rownames(refProf), L2FC = est / log(2),
                                    lfcse = se / log(2), stat = stat,
                                    pvalue = pval, padj = p.adjust(pval, "BH"))
}))

save(ippdCall, ippdRes, file = file.path(RESULTS_DIR, "dmm_fit.RData"))

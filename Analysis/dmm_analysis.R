
# Construct pseudobulk mixtures with random Dirichlet proportions

construct_mixtures <- function(gCounts, subGroup,
                               total_reads = 2e7, seed = 42) {
  require_pkg("rBeta2009")
  
  set.seed(seed)
  
  cellPropList <- list()
  
  ipSamp <- sapply(unique(subGroup$individual), function(pid) {
    
    cellProps <- as.numeric(rBeta2009::rdirichlet(1, c(1, 1)))
    cellPropList[[pid]] <<- cellProps
    
    ids <- subGroup$Source.Name[subGroup$individual == pid]
    
    tmp <- t(gCounts[, ids, drop = FALSE])
    sc  <- rowSums(tmp)
    tmp <- tmp / sc * total_reads * cellProps
    round(colSums(tmp))
    
  })
  
  list(counts = ipSamp, props = cellPropList)
}

# Compute DMM derivatives (Laplace-approximation SEs)

dIn <- function(mod, countDa) {
  loss <- function(design, counts) design(counts)
  countDa <- tensorflow::tf$constant(t(countDa), dtype = "float64")
  
  with(tensorflow::tf$GradientTape() %as% tape1, {
    with(tensorflow::tf$GradientTape() %as% tape2, {
      loss_value <- loss(mod, countDa)
    })
    
    grad <- tape2$gradient(loss_value, mod$trainable_variables)
  })
  dd <- lapply(tape1$gradient(grad, mod$trainable_variables), as.array)
  
  lapply(dd, function(x) {
    res <- sqrt(1 / x)
    res[!is.finite(res)] <- NA
    res
  })
}

# Full DMM pipeline: fit model, compute Wald results and cell proportions

run_dmm_pipeline <- function(ipSamp, subGroup, refProf) {
  
  indID2class <- tapply(subGroup$condition, 
                        subGroup$individual,
                        function(x) 
                          x[1])
  
  modelDat <- data.frame(
    pid   = colnames(ipSamp),
    class = indID2class[colnames(ipSamp)],
    stringsAsFactors = FALSE
  )
  
  mod <- newDMM(ncol(ipSamp), modelDat, refProf, ~ class)
  derivs <- dIn(mod, ipSamp)
  res    <- lfc_results(mod$estimates, derivs, rownames(refProf))
  
  list(
    modelDat  = modelDat,
    estimates = mod$estimates,
    derivs    = derivs,
    results   = res,
    ctp       = cell_tp(mod$estimates)
  )
}


# Build a long-format DE table across all methods and cell types

build_de_table <- function(dseq, dmm, car, toast, cssam, lrcd, refProf,
                           fdr = 0.10) {
  genes <- rownames(refProf)
  
  dseq_list <- list(
    mono = data.frame(genes = genes, 
                      stat = dseq$mono$stat,
                      padj = dseq$mono$padj, 
                      stringsAsFactors = FALSE),
    neu  = data.frame(genes = genes, stat = dseq$neu$stat,
                      padj = dseq$neu$padj, 
                      stringsAsFactors = FALSE)
  )
  
  dmm_list <- list(
    mono = dmm$results[[1]][[1]],
    neu  = dmm$results[[1]][[2]]
  )
  
  car_list <- lapply(seq_len(2), 
                     function(i) {
                       
                       data.frame(
                         genes = genes,
                         stat  = as.numeric(car$lfc[, i]),
                         padj  = car$padj[, i],
                         stringsAsFactors = FALSE
                       )
  })
  
  toast_list <- lapply(list(mono = toast$mono, neu = toast$neu), 
                       function(x) {
                         data.frame(genes = genes, 
                                    stat = x$beta, padj = x$fdr,
                                    stringsAsFactors = FALSE)
                         
  })
  
  cs_list <- lapply(seq_len(2), 
                    function(i) {
                      data.frame(
                        genes = genes,
                        stat = cssam$sigGene.csSAM[, i],
                        padj = p.adjust(cssam$sigGene.csSAM$P.Value, method = "fdr"),
                        stringsAsFactors = FALSE
                      )
  })
  
  lrcd_list <- lapply(seq_len(2), 
                      function(i) {
                        data.frame(
                          genes = genes,
                          stat = lrcd$results$stat[, i],
                          padj = lrcd$results$p.adj[, i],
                          stringsAsFactors = FALSE
                        )
  })
  
  out <- list()
  
  for (ct in c("mono", "neu")) {
    
    idx <- switch(ct, mono = 1L, neu = 2L)
    
    methods_here <- list(
      DESeq2 = dseq_list[[ct]],
      DMM = dmm_list[[ct]],
      CARseq = car_list[[idx]],
      TOAST = toast_list[[ct]],
      csSAM = cs_list[[idx]],
      LRCDE = lrcd_list[[idx]]
    )
    
    for (m in names(methods_here)) {
      df <- methods_here[[m]]
      df$method <- m
      df$cell_type <- ct
      out[[length(out) + 1]] <- df
    }
  }
  
  do.call(rbind, out) %>%
    dplyr::mutate(
      direction = dplyr::case_when(
        padj < fdr & stat > 0 ~ "up",
        padj < fdr & stat < 0 ~ "down",
        TRUE ~ "ns"
      )
    )
}

# Compute confusion matrix and classifier metrics for one method vs DESeq2

evaluate_method <- function(de_tab, method, ct) {
  ref <- de_tab %>%
    dplyr::filter(method == "DESeq2", cell_type == ct) %>%
    dplyr::select(genes, ref_dir = direction)
  
  alt <- de_tab %>%
    dplyr::filter(method == !!method, cell_type == ct) %>%
    dplyr::select(genes, alt_dir = direction)
  
  joined <- dplyr::inner_join(ref, alt, by = "genes") %>%
    dplyr::filter(ref_dir %in% c("up", "down"),
                  alt_dir %in% c("up", "down"))
  
  if (nrow(joined) == 0) return(list(cm = NULL, metrics = NULL))
  
  cm <- table(
    factor(joined$ref_dir, levels = c("up", "down")),
    factor(joined$alt_dir, levels = c("up", "down"))
  )
  
  TP <- cm["up",   "up"]
  FN <- cm["up",   "down"]
  FP <- cm["down", "up"]
  TN <- cm["down", "down"]
  
  metrics <- data.frame(
    method  = method,
    cell_type = ct,
    sensitivity = TP / (TP + FN),
    specificity = TN / (TN + FP),
    precision = TP / (TP + FP),
    fpr = FP / (FP + TN),
    accuracy = (TP + TN) / (TP + TN + FP + FN),
    
    TP = TP, 
    FN = FN, 
    FP = FP, 
    TN = TN,
    
    stringsAsFactors = FALSE
  )
  list(cm = cm, metrics = metrics)
}

# Compute ROC for a method using numerical statistic vs DESeq2 up-label

compute_roc <- function(de_tab, method, ct) {
  
  ref <- de_tab %>%
    dplyr::filter(method == "DESeq2", cell_type == ct) %>%
    dplyr::select(genes, ref_dir = direction) %>%
    dplyr::filter(ref_dir %in% c("up", "down")) %>%
    dplyr::mutate(label = as.integer(ref_dir == "up"))
  
  alt <- de_tab %>%
    dplyr::filter(method == !!method, cell_type == ct) %>%
    dplyr::select(genes, stat)
  
  joined <- dplyr::inner_join(ref, alt, by = "genes") %>%
    dplyr::filter(!is.na(stat))
  
  if (length(unique(joined$label)) < 2) return(NULL)
  
  pROC::roc(joined$label, joined$stat, quiet = TRUE)
  
}

dmm <- run_dmm_pipeline(mix$counts, subGroup, ref$refProf)

coldata_mono <- subset(coldata, 
                       names %in% colnames(prepare_sorted_counts(gCounts, 
                                                                 subGroup, "Monocyte")))

coldata_neu  <- subset(coldata, names %in% colnames(
  prepare_sorted_counts(gCounts, subGroup, "LDN")))


dseq_mono <- run_deseq2(
  prepare_sorted_counts(gCounts, subGroup, "Monocyte"), coldata_mono)

dseq_neu  <- run_deseq2(
  prepare_sorted_counts(gCounts, subGroup, "LDN"), coldata_neu)

# Cell-type-specific methods 
cellMatrix <- matrix(unlist(mix$props),
                     ncol = length(mix$props), byrow = FALSE)

sam_group  <- as.factor(c(rep(2, 9), rep(1, 6)))

car <- run_carseq(mix$counts, cellMatrix, sam_group)

toast <- run_toast(mix$counts, t(cellMatrix), sam_group)

cssam <- run_cssam(mix$counts, cellMatrix, sam_group)

lrcd  <- run_lrcde(mix$counts, ref$refProf, sam_group)

epi   <- run_epidish(mix$counts, ref$refProf)

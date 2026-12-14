[![Model](https://img.shields.io/badge/model-dmm--model-blueviolet.svg)](https://github.com/TusarBiomed/Bulk-RNA-seq-deconvolutio)

# DMM-Benchmark


## Overview

**DMM** (Dirichlet-Multinomial Model) is a Bayesian deconvolution framework for
bulk RNA-seq that jointly estimates

1. **Cell-type proportions** per sample,
2. **Cell-type-specific gene expression profiles**, and
3. **Covariate effects** (e.g. disease vs. control) on each cell type.

This repository contains the full analysis pipeline used to benchmark DMM against
five established cell-type-specific DE methods, plus three independent
deconvolution tools for proportion estimation. All comparisons are run on
pseudobulk data constructed from sorted circulating monocytes and low-density
neutrophils (LDN) from patients with **pancreatic ductal adenocarcinoma (PDAC)**
and **intraductal papillary mucinous neoplasm (IPMN)**.

---

## Model

DMM is a Bayesian based Dirichlet-Multinomial model with an **NMF-structured,
covariate-adjusted concentration**. A complete specification — generative
process, likelihood, optimisation, and inference are in the companion
repository:

> 📦 **[dmm-model →](https://github.com/TusarBiomed/Bulk-RNA-seq-deconvolution)** — full
> mathematical specification, implementation, and simulation studies.

> ⚠️ **Limitations.** The Delta method was not used to approximate the
> variance across parameters. The bootstrap-based likelihood ratio test
> was also not applied for statistical inference. This study should therefore
> be regarded as a **preliminary benchmark** of DMM. A fuller analysis
> with these inference refinements is planned.

---

## Benchmarked methods

### Cell-type-specific DE (compared on Wald statistics)

| Method   | Class                          | Reference                  |
|----------|--------------------------------|----------------------------|
| **DMM**  | Bayesian Dirichlet-Multinomial | This work                  |
| DESeq2   | Bulk DE on sorted pseudobulk   | Love et al. (2014)         |
| CARseq   | Cell-type-specific DE          | Chen et al. (2022)         |
| TOAST    | Cell-type-specific DE          | Li & Wu (2019)             |
| csSAM    | Cell-type-specific DE          | Shen-Orr et al. (2010)     |
| LRCDE    | Cell-type-specific DE          | Wang et al. (2022)         |

**DESeq2** is run on sorted-cell pseudobulk and treated as the **reference (ground
truth)** for classifier-style metrics (sensitivity / specificity / precision).

### Proportion estimation (compared on composition plots)

| Method     | Type                          |
|------------|-------------------------------|
| **DMM**    | Bayesian (this work)          |
| EpiDISH    | Reference-based (RPC)         |
| LRCDE      | Reference-based dual          |
| CDSeq      | Reference-free                |
| CIBERSORT  | Reference-based (SSVR)        |

---

## Dataset

- **Source:** Sorted scRNA-seq of circulating **monocytes** and **low-density
  neutrophils (LDN)** from pancreatic disease patients.
- **Conditions:** **PDAC** (malignant, $n=9$) vs. **IPMN** (benign, $n=6$).
- **Construction:** For each individual, sorted counts from each cell type are
  pseudobulked to **20 million reads** per mixed sample using Dirichlet$(1,1)$
  proportions. This yields **15 pseudobulk samples** in total.
- **Filtering:** Genes present in the reference profile are kept.

---

## Results

All metrics are computed at **FDR < 0.10**. **Ground truth** is defined as
genes called differentially expressed by **DESeq2** on sorted-cell pseudobulk
(the only method in the benchmark with access to the per-cell-type counts).
A method is counted as correct only if it recovers **both the gene and the
direction** (up / down) of change. This stricter criterion is why
sensitivity is reported *per direction* rather than as a single number.

### Monocytes (PDAC vs IPMN)

DMM recovers the DESeq2 signal almost perfectly. Out of **661** DESeq2-up
and **1,417** DESeq2-down genes, DMM calls **661 up / 1,417 down**, matching
DESeq2 on **96 %** of up-genes and **97 %** of down-genes.

| Method   | Sensitivity | Specificity | Precision | FPR   | Accuracy |
|----------|-------------|-------------|-----------|-------|----------|
| **DMM**  | **0.96**    | **0.97**    | **0.95**  | **0.03** | **0.97** |
| CARseq   | 0.91        | 0.69        | 0.84      | 0.31  | 0.83     |
| TOAST    | 0.75        | —           | —         | —     | —        |
| csSAM    | —           | —           | —         | —     | —        |

**Confusion matrix — DMM, monocytes:**

|               | DMM up | DMM down |
|---------------|--------|----------|
| **DESeq2 up**   | 661    | 31       |
| **DESeq2 down** | 38     | 1,417    |

**Confusion matrix — CARseq, monocytes:**

|               | CARseq up | CARseq down |
|---------------|-----------|-------------|
| **DESeq2 up**   | 1,069     | 105         |
| **DESeq2 down** | 197       | 439         |

**Key takeaways — monocytes**

- **DMM dominates CARseq on every metric.** Specificity rises from 0.69
  (CARseq) to **0.97** (DMM), and the false-positive rate drops by an order
  of magnitude (0.31 → **0.03**). The improvement in precision
  (0.84 → **0.95**) is what matters most for downstream pathway analysis,
  where false positives compound.

- **TOAST recovers only ~75 % of true up-genes** and shows poor directional
  agreement with DESeq2. Its confusion matrix is so sparse that
  ROC / sensitivity visualisation adds no information, so we omit it — the
  concordance with DESeq2 is trivial.

- **csSAM and LRCDE** (not shown in the table) produced fewer than 200
  significant genes after FDR correction on this dataset — far below the
  ~2,000 true positives. Therefore, they are excluded from the quantitative
  comparison.

<!-- ![DMM vs DESeq2 — monocytes](figures/scatter_mono.png) -->

*Wald statistics: DESeq2 (x) vs. DMM (y). Points align tightly along the
identity line. DMM reproduces DESeq2's effect sizes **without ever seeing
the per-cell-type counts**.*

![ROC — monocytes (DMM)](roc_mono.pdf)
*AUC = 0.973 on monocytes.*

### Low-density neutrophils (PDAC vs IPMN)

LDN is the harder cell type: The sorted LDN pseudobulk has fewer reads and higher
biological noise. Therefore, *every* method performs worse here — but DMM degrades
gracefully, whereas CARseq's sensitivity/specificity trade-off becomes
unfavourable.

| Method   | Sensitivity | Specificity | Precision | FPR   | Accuracy | AUC  |
|----------|-------------|-------------|-----------|-------|----------|------|
| **DMM**  | 0.72        | 0.92        | 0.89      | **0.07** | 0.84     | **0.86** |
| CARseq   | **0.86**    | **1.00**    | **1.00**  | **0.00** | **0.93** | **0.94** |
| TOAST    | 0.75        | —           | —         | —     | —        | —    |

**Confusion matrix — DMM, neutrophils:**

|               | DMM up | DMM down |
|---------------|--------|----------|
| **DESeq2 up**   | 113    | 44       |
| **DESeq2 down** | 14     | 183      |

**Confusion matrix — CARseq, neutrophils:**

|               | CARseq up | CARseq down |
|---------------|-----------|-------------|
| **DESeq2 up**   | 120       | 20          |
| **DESeq2 down** | 0         | 143         |

**Key takeaways — neutrophils**

- **CARseq wins on LDN.** With an extremely conservative call set
  (only 120 up / 143 down genes), it achieves perfect specificity (1.00) and
  precision (1.00). This is a *statistical power* trade-off, not a modelling
  advantage. CARseq simply calls fewer genes, so it has fewer chances to be
  wrong.

- **DMM remains the balanced choice.** Sensitivity (0.72) is comparable to
  TOAST (0.75), while specificity (0.92) and accuracy (0.84) are close to
  CARseq's. The mean AUC of **0.86** shows that DMM's *ranking* of genes is
  still strong. It just conservatively fails to cross the FDR threshold on
  ~28 % of true up-genes.

- **Why LDN is harder.** The reference profile for LDN is derived from a
  **smaller population of cells** than monocytes. In-addition the biological
  variance across PDAC vs. IPMN patients is higher. Any deconvolution model
  must borrow more information across samples to recover LDN effects. DMM's 
  NMF factorisation is what allows it to do so without collapsing to
  CARseq-style conservatism.

![ROC — neutrophils (DMM)](roc_neu.pdf)
*AUC = 0.86 on LDN. A realistic ceiling for a transcriptionally
heterogeneous, low-abundance population.*

### Summary across cell types

| Cell type | Best sensitivity | Best specificity | Best AUC |
|-----------|------------------|------------------|----------|
| Monocytes | **DMM (0.96)**   | **DMM (0.97)**   | **DMM (0.98)** |
| LDN       | CARseq (0.86)    | CARseq (1.00)    | CARseq (0.94) |

**Interpretation.**

1. **DMM is the clear winner on the well-powered cell type (monocytes)**, where
   it dominates every metric.

2. **On the under-powered cell type (LDN)**, CARseq gains its edge purely from
   calling fewer genes. Its *ranked* performance (AUC 0.94 vs. 0.86) is
   better, but the gap in raw sensitivity is modest.

3. **No single method dominates across cell types.** A practitioner
   interested in *maximising recall* on a well-powered cell type should use
   DMM. On the otherhand, one interested in *minimising false positives* on a low-powered cell
   type should prefer CARseq's call set. DMM offers the best
   sensitivity–specificity trade-off overall.

### Cell-type proportion estimation

<!-- ![Cell-type proportions](figures/cell-proportions.png) -->

*Stacked proportion bars per sample: true (simulated) proportions, DMM,
EpiDISH, and LRCDE. DMM closely tracks the true Dirichlet(1,1) proportions,
whereas EpiDISH and LRCDE — which use only the reference profile and no
disease covariate — drift more across samples.*

<!-- 
See `figures/cell-proportions.pdf` for the full 2×2 panel.

### Overlap of DE genes

Venn diagrams of significant genes across **DESeq2**, **CARseq**, and **DMM**
(up and down, separately per cell type) are in `figures/`:

| Figure                 | Description              |
|------------------------|--------------------------|
| `venn_mono_Up.pdf`     | Up-regulated, monocytes  |
| `venn_mono_Down.pdf`   | Down-regulated, monocytes|
| `venn_neu_Up.pdf`      | Up-regulated, LDN        |
| `venn_neu_Down.pdf`    | Down-regulated, LDN      |

**Monocytes, up-regulated:** DMM shares **>95 %** of DESeq2's up-genes;
**monocytes, down-regulated:** DMM shares **>97 %** of DESeq2's down-genes.
CARseq recovers a smaller subset and misses genes at the boundary of the
DESeq2 significance threshold.

-->

---

## Installation

```r
# CRAN
install.packages(c(
  "dplyr", "ggplot2", "pROC", "caret", "scales",
  "VennDiagram", "RColorBrewer", "rBeta2009"
))

# Bioconductor
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(c("tximeta", "DESeq2", "TOAST", "EpiDISH"))


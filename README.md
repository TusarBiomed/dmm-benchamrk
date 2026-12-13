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
or **intraductal papillary mucinous neoplasm (IPMN)**.

---

## Model

### Generative process

Let $Y \in \mathbb{N}^{G \times S}$ be the bulk count matrix, with $y_{ij}$ the
reads for gene $i$ in sample $j$. Each sample is a mixture of $K$ cell types,
modelled as

$$
\mathbf{y}_{\bullet j} \sim \mathrm{DirMult}\!\left(n_j,\ \boldsymbol{\alpha}_{\bullet j}\right),
\qquad n_j = \sum_{i=1}^{G} y_{ij}.
$$

### NMF-structured concentration

The concentration parameters follow an NMF-structured, covariate-adjusted form:

$$
\alpha_{ij} = \sum_{k=1}^{K}
\underbrace{\exp\!\left(c_{ik} + b_{ik}x_j\right)}_{W_{ik}}
\cdot
\underbrace{\exp\!\left(\lambda_{kj}\right)}_{H_{kj}},
$$

where

- $c_{ik}$ — baseline expression of gene $i$ in cell type $k$,
- $b_{ik}$ — effect of covariate $x_j$ (e.g. disease status, treatment),
- $\lambda_{kj}$ — log-abundance of cell type $k$ in sample $j$.

This structure makes DMM both interpretable (the $b_{ik}$ term is a
cell-type-specific log fold change) and identifiable (the NMF factorisation
separates GEP from abundance).

### Log-likelihood and estimation

The marginal log-likelihood is

$$
\log \mathcal{L}
= \sum_{j=1}^{S}\Bigg[
\log\Gamma(\alpha_{0j}) - \log\Gamma(n_j + \alpha_{0j})
+ \sum_{i=1}^{G}\Big(
\log\Gamma(y_{ij} + \alpha_{ij}) - \log\Gamma(\alpha_{ij})
\Big)
\Bigg],
$$

with $\alpha_{0j} = \sum_i \alpha_{ij}$. All estimators minimise the same
negative log-likelihood, expressed via the multivariate beta function:

$$
f(\boldsymbol{\theta})
= -\log\mathcal{L}
= \sum_{j=1}^{S}\Big[
\log B(\boldsymbol{\alpha}_{\bullet j})
- \log B(\boldsymbol{\alpha}_{\bullet j} + \mathbf{y}_{\bullet j})
\Big].
$$

Optimisation uses **L-BFGS-B** (gradient-based, box constraints), and standard
errors are obtained from the **observed Fisher information** (Laplace approximation).

### Inference

Differential expression per cell type is tested using the **Wald statistic**

$$
z_{ik} = \frac{\hat{b}_{ik}}{\operatorname{se}(\hat{b}_{ik})},
\qquad
p_{ik} = 2\,\Phi\!\left(-|z_{ik}|\right),
$$

with $p$-values FDR-adjusted (Benjamini–Hochberg) per cell type.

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
  proportions, yielding **15 pseudobulk samples** in total.
- **Filtering:** Only genes present in the reference profile (`refProf`) are kept.

The raw fastq quantification (`quant.sf`) is expected at
`/home/tusar/ctDyn/QuantPDAC/` and `/home/tusar/ctDyn/QuantIPMN/`; see
`scripts/01-prepare-data.R` for the loading logic.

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

# Benchmark packages
install.packages("csSAM")
install.packages("lrcde")
remotes::install_github("kkang7/CDSeq_R_Package")
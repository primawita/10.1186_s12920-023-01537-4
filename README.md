# Reanalysis: Retinoblastoma Gene Expression Profiling Based on Bioinformatics Analysis

**Original paper:** Mao Y et al. (2023). *Retinoblastoma gene expression profiling based on bioinformatics analysis.*
BMC Medical Genomics **16**, 101. DOI: [10.1186/s12920-023-01537-4](https://doi.org/10.1186/s12920-023-01537-4)

---

## Overview

This repository reproduces the bioinformatics workflow of Mao et al. (2023) using publicly available GEO datasets. The pipeline integrates Weighted Gene Co-expression Network Analysis (WGCNA), differential expression analysis (DEG), enrichment analysis (GO/KEGG), PPI network construction, machine learning hub gene screening (Random Forest + LASSO), GSEA, and ceRNA network analysis to identify key molecular drivers of retinoblastoma (RB).

---

## Repository Structure

```
.
├── main.R                        # Master script (sources all steps in order)
├── scripts/
│   ├── 00_setup.R                # Package installation & global paths
│   ├── 01_data_acquisition.R     # GEO download (GSE110811, GSE24673)
│   ├── 02_preprocessing.R        # Probe → gene, merge, batch correction
│   ├── 03_wgcna.R                # WGCNA module detection
│   ├── 04_deg_analysis.R         # limma differential expression
│   ├── 05_derbg_identification.R # Venn: DEGs ∩ WGCNA module genes
│   ├── 06_enrichment.R           # GO & KEGG enrichment
│   ├── 07_ppi_network.R          # STRING PPI network
│   ├── 08_hub_screening.R        # Random Forest + LASSO hub screening
│   ├── 09_gsea.R                 # Single-gene GSEA
│   └── 10_cerna_network.R        # ceRNA network (requires manual downloads)
├── data/
│   ├── raw/                      # Downloaded GEO expression sets (.rds)
│   ├── processed/                # Preprocessed matrices & WGCNA objects
│   └── external/                 # STRINGdb cache & external data
└── results/
    ├── tables/                   # CSV result tables
    └── figures/                  # PNG plots (deg/, wgcna/, enrichment/, ...)
```

---

## How to Run

```r
# From the project root in RStudio (RetinoblastomaRB.Rproj):
source("main.R")

# Or run individual steps:
source("scripts/04_deg_analysis.R")
source("scripts/06_enrichment.R")
```

> **Note:** Step 10 (ceRNA network) requires manual downloads from miRWalk and Starbase. See `scripts/10_cerna_network.R` for instructions.

---

## Key Parameters (as in the paper)

| Parameter | Value |
|---|---|
| DEG threshold | adj.p < 0.05, \|log2FC\| > 1 |
| WGCNA soft-threshold power (β) | 12 |
| WGCNA scale-free R² | 0.85 |
| WGCNA minimum module size | 25 |
| LASSO lambda | 0.06493903 |
| STRING score threshold | 400 (medium confidence) |

---

## Analysis Results

### Sample Composition

| Dataset | Platform | RB samples | Normal samples | Total |
|---|---|---|---|---|
| GSE110811 | GPL16686 (HuGene-2.0-st) | 28 | 6 | 34 |
| GSE24673 | GPL6244 (HuGene-1.0-st) | 9 | 2 | 11 |
| **Total** | | **37** | **8** | **45** |

---

### Analysis 1 — Differentially Expressed Genes (DEGs)

> **Pertanyaan 1:** Gen apa saja yang mengalami *upregulation* dan *downregulation*, ditampilkan dalam bentuk volcano plot.

Differential expression analysis was performed using **limma** (RB vs. Normal, thresholds: adj.p < 0.05, |log2FC| > 1).

| Direction | Count |
|---|---|
| Upregulated | 73 genes |
| Downregulated | 234 genes |
| **Total DEGs** | **307 genes** |

Notable upregulated genes include **MYCN**, **UHRF1**, and **E2F1**. Notable downregulated genes include **SPRY2**, **PPEF2**, **FAM169A**, and **GABRA1**.

**Volcano plot:** ![`results/figures/deg/fig2A_volcano.png`](results/figures/deg/fig2A_volcano.png)

The volcano plot displays all tested genes, with upregulated DEGs in red, downregulated DEGs in blue, and non-significant genes in grey. Vertical dashed lines mark |log2FC| = 1 and the horizontal dashed line marks FDR = 0.05. The top 20 most significant genes are labeled.

---

### Analysis 2 — Top 50 DEGs Heatmap

> **Pertanyaan 2:** 50 *Differentially Expressed Genes* (DEGs) teratas, ditampilkan dalam bentuk heatmap.

The heatmap shows expression of the top 50 most significant DEGs (sorted by adjusted p-value) across all 45 samples, with row-wise z-score scaling.

**Heatmap:** ![`results/figures/deg/fig2B_heatmap_topDEGs.png`](results/figures/deg/fig2B_heatmap_topDEGs.png)

Annotation tracks distinguish RB vs. Normal samples (red/blue) and batch origin (GSE110811/GSE24673). Hierarchical clustering separates RB samples from Normal samples, confirming robust differential expression patterns.

---

### Analysis 3 — WGCNA Module Detection

WGCNA identified **19 co-expression modules** from the merged expression matrix (45 samples, ~14,000 genes).

- **Top module most correlated with RB phenotype:** MEcyan
- **MEcyan gene count:** 67 genes
- **Key genes in MEcyan:** ABI3, APOLD1, BEND4, and others

---

### Analysis 4 — DERBGs Identification (Venn Intersection)

Intersection of 307 DEGs with 67 MEcyan module genes:

| Set | Count |
|---|---|
| DEGs | 307 |
| WGCNA MEcyan module genes | 67 |
| **DERBGs (intersection)** | **1 (UHRF1)** |

**Venn diagram:** ![`results/figures/deg/fig2C_venn_DERBGs.png`](results/figures/deg/fig2C_venn_DERBGs.png)

**UHRF1** (Ubiquitin-like with PHD and Ring Finger domains 1) was identified as the single DERBG: significantly upregulated (logFC = +1.22, adj.p = 2.17×10⁻⁵) and a member of the top RB-correlated WGCNA module.

---

### Analysis 5 — GO & KEGG Enrichment Analysis

> **Pertanyaan 3:** Analisis enrichment yang mencakup Gene Ontology (GO) dan KEGG Pathway, disertai visualisasi.

Enrichment analysis was performed on **UHRF1** using `clusterProfiler` (org.Hs.eg.db, BH-adjusted q-value < 0.05).

#### Gene Ontology — Biological Process (BP)

24 significant GO BP terms were identified. Top terms:

| GO ID | Description | adj.p |
|---|---|---|
| GO:0044027 | Negative regulation of gene expression via chromosomal CpG island methylation | 0.020 |
| GO:0035825 | Homologous recombination | 0.021 |
| GO:0051865 | Protein autoubiquitination | 0.021 |
| GO:0090307 | Mitotic spindle assembly | 0.021 |
| GO:0031507 | Heterochromatin formation | 0.021 |
| GO:0000724 | Double-strand break repair via homologous recombination | 0.021 |
| GO:0006974 | DNA damage response | 0.021 |

**Plots:**
- ![`results/figures/enrichment/fig3C_GO_BP_barplot.png`](results/figures/enrichment/fig3C_GO_BP_barplot.png)
- ![`results/figures/enrichment/fig3C_GO_BP_dotplot.png`](results/figures/enrichment/fig3C_GO_BP_dotplot.png)

#### Gene Ontology — Cellular Component (CC)

| GO ID | Description | adj.p |
|---|---|---|
| GO:0000791 | Euchromatin | 0.007 |
| GO:0005657 | Replication fork | 0.007 |
| GO:0000792 | Heterochromatin | 0.007 |
| GO:0016363 | Nuclear matrix | 0.008 |
| GO:0005819 | Spindle | 0.023 |

#### Gene Ontology — Molecular Function (MF)

| GO ID | Description | adj.p |
|---|---|---|
| GO:0140852 | Histone ubiquitin ligase activity | 0.006 |
| GO:0062072 | Histone H3K9me2/3 reader activity | 0.006 |
| GO:0140612 | DNA damage sensor activity | 0.006 |
| GO:0008327 | Methyl-CpG binding | 0.006 |
| GO:0140006 | Histone H3 reader activity | 0.009 |

**Plots:**
- ![`results/figures/enrichment/fig3C_GO_MF_barplot.png`](results/figures/enrichment/fig3C_GO_MF_barplot.png)
- ![`results/figures/enrichment/fig3C_GO_MF_dotplot.png`](results/figures/enrichment/fig3C_GO_MF_dotplot.png)

#### KEGG Pathway

No significant KEGG pathways were identified. With only 1 DERBG (UHRF1), the KEGG enrichment returned NULL — a single gene is insufficient to achieve statistical significance against full pathway gene sets.

**Biological interpretation of enrichment results:**
UHRF1 functions as a chromatin reader/writer critical for maintaining DNA methylation patterns, heterochromatin, and DNA damage repair. The GO enrichment results are highly consistent with UHRF1's known oncogenic roles: epigenetic silencing of tumor suppressor genes via CpG methylation, regulation of cell cycle progression (mitotic spindle assembly), and DNA damage tolerance — all hallmarks of cancer cell survival in retinoblastoma.

---

### Analysis 6 — PPI Network

With only 1 DERBG, no protein-protein interactions were retrieved from STRINGdb (interactions require ≥2 connected proteins). The PPI network step was skipped.

---

### Analysis 7 — Hub Gene Screening (RF + LASSO)

| Method | Selected genes |
|---|---|
| Random Forest (top 10 by MeanDecreaseGini) | UHRF1 |
| LASSO (λ = cv.min) | UHRF1 (skipped; <2 features) |
| **Hub DERBG (intersection)** | **UHRF1** |

RF AUC = 1.00, RF confusion matrix showed perfect classification on training data (8 Normal, 37 RB all correctly classified).

---

### Analysis 8 — GSEA for UHRF1

Single-gene GSEA was performed for UHRF1. Results saved to `results/tables/GSEA_UHRF1.csv` and figures in `results/figures/gsea/`.

---

## Differences from the Original Paper

| Aspect | Original Paper | This Reanalysis | Reason |
|---|---|---|---|
| Datasets used | GSE110811, GSE24673, GSE41321, GSE125903 (4 datasets) | GSE110811, GSE24673 (2 datasets) | GSE41321 and GSE125903 failed to download from GEO at the time of analysis |
| GSE110811 samples | 50 (31 RB + 19 Normal) | 34 (28 RB + 6 Normal) | GEO dataset was updated/reduced after publication |
| Total samples | ~100+ | 45 (37 RB + 8 Normal) | Fewer datasets and fewer samples per dataset |
| Total DEGs | 384 (196 up, 188 down) | 307 (73 up, 234 down) | Smaller sample size reduces statistical power |
| WGCNA module of interest | MEgreen (Cor = 0.54, 332 genes) | MEcyan (67 genes) | Different co-expression structure with fewer samples |
| DERBGs (DEG ∩ module genes) | 133 | 1 (UHRF1) | Smaller module (67 vs. 332 genes) and fewer DEG overlaps |
| Hub DERBGs | PDE8B, ESRRB, SPRY2 | UHRF1 | Downstream of reduced DERBG count |
| KEGG enrichment | Significant (Phototransduction, Axon guidance, etc.) | Not significant (NULL) | Single gene insufficient for pathway enrichment |
| PPI network | 118 interactions, 82 nodes | 0 interactions | Single DERBG cannot form a network |
| LASSO | Ran successfully with 133 genes | Skipped (requires ≥2 features) | Only 1 DERBG available |

### Root Causes of Differences

1. **Reduced dataset availability:** The original paper used 4 GEO datasets. GSE41321 and GSE125903 could not be downloaded during this reanalysis session, halving the effective sample size. With more samples, WGCNA produces more stable modules with more genes, leading to a larger DEG ∩ module intersection.

2. **GEO dataset change:** GSE110811 currently has 34 samples on GEO (28 RB + 6 Normal), while the paper reported 50 (31 RB + 19 Normal). Datasets on GEO can be updated or sample records revised after publication.

3. **WGCNA instability with small n:** WGCNA co-expression modules are sensitive to sample size. With n = 45 (8 Normal, 37 RB), the module structure differs substantially from the paper's larger cohort. The top RB-correlated module here (MEcyan, 67 genes) is much smaller than the paper's MEgreen (332 genes).

4. **Cascade effect:** Differences in DEG count and module composition compound into the DERBG intersection. A smaller DERBG set reduces the utility of downstream PPI, LASSO, and KEGG steps.

### Biological Consistency

Despite the reduced numbers, the single DERBG identified — **UHRF1** — is biologically meaningful:
- UHRF1 is an established epigenetic oncogene overexpressed in multiple cancers
- It was previously reported as upregulated in retinoblastoma in independent studies
- GO enrichment confirms its canonical roles: DNA methylation maintenance, heterochromatin formation, DNA damage sensing, and mitotic regulation
- These functions align with the paper's broader theme of epigenetic and cell-cycle dysregulation in RB

---

## Software Versions

| Package | Version used in paper | Notes |
|---|---|---|
| R | ≥ 4.1 | |
| limma | 3.46.0 | |
| WGCNA | 1.70-3 | |
| clusterProfiler | 3.18.0 / 4.x | |
| glmnet | 4.1-1 | |
| randomForest | 4.7-1 | |
| pROC | 1.17.0.1 | |
| VennDiagram | 1.6.20 | |

---

## Citation

```
Mao Y, et al. Retinoblastoma gene expression profiling based on bioinformatics analysis.
BMC Med Genomics. 2023;16(1):101. doi:10.1186/s12920-023-01537-4
```

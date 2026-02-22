# =============================================================================
# 00_setup.R
# Install and load all required packages for reproducing Mao et al. (2023)
# BMC Medical Genomics 16:101 — DOI: 10.1186/s12920-023-01537-4
# =============================================================================

# --- CRAN packages -----------------------------------------------------------
cran_pkgs <- c(
  "tidyverse",       # data wrangling
  "ggplot2",         # plotting
  "pheatmap",        # heatmap
  "ggrepel",         # label repulsion in volcano plot
  "patchwork",       # combine plots
  "randomForest",    # RF screening (v4.7-1 in paper)
  "glmnet",          # LASSO regression (v4.1-1 in paper)
  "pROC",            # ROC curve analysis (v1.17.0.1 in paper)
  "VennDiagram",     # Venn diagram (v1.6.20 in paper)
  "igraph",          # graph/network operations
  "ggraph",          # network visualisation
  "RColorBrewer",    # colour palettes
  "scales",          # axis/colour scaling
  "gridExtra",       # arrange grid graphics
  "ggpubr"           # statistical comparisons on ggplots (used in hub boxplots)
)

# --- Bioconductor packages ---------------------------------------------------
bioc_pkgs <- c(
  "GEOquery",        # download GEO datasets
  "limma",           # differential expression (v3.46.0 in paper)
  "WGCNA",           # weighted gene co-expression network (v1.70-3 in paper)
  "clusterProfiler", # GO/KEGG enrichment (v3.18.0 / v4.x in paper)
  "enrichplot",      # enrichment visualisation
  "org.Hs.eg.db",    # human gene annotation
  "STRINGdb",        # STRING PPI database interface
  "Biobase",                       # ExpressionSet utilities
  "preprocessCore",                # quantile normalisation (used by WGCNA)
  "hugene20sttranscriptcluster.db", # probe → gene mapping for GPL16686 (HuGene-2.0-st)
  "hugene10sttranscriptcluster.db", # probe → gene mapping for GPL6244 (HuGene-1.0-st)
  "AnnotationDbi"                  # mapIds() interface for annotation packages
)

# --- Install missing CRAN packages -------------------------------------------
missing_cran <- cran_pkgs[!cran_pkgs %in% installed.packages()[, "Package"]]
if (length(missing_cran) > 0) {
  message("Installing CRAN packages: ", paste(missing_cran, collapse = ", "))
  install.packages(missing_cran, repos = "https://cloud.r-project.org")
}

# --- Install/update Bioconductor packages ------------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager", repos = "https://cloud.r-project.org")

missing_bioc <- bioc_pkgs[!bioc_pkgs %in% installed.packages()[, "Package"]]
if (length(missing_bioc) > 0) {
  message("Installing Bioconductor packages: ", paste(missing_bioc, collapse = ", "))
  BiocManager::install(missing_bioc, ask = FALSE)
}

# --- Load all packages -------------------------------------------------------
invisible(lapply(c(cran_pkgs, bioc_pkgs), function(pkg) {
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}))

message("All packages loaded successfully.")

# --- Global paths (sourced by all scripts) -----------------------------------
BASE_DIR     <- here::here()   # project root (where .Rproj lives)
DATA_RAW     <- file.path(BASE_DIR, "data", "raw")
DATA_PROC    <- file.path(BASE_DIR, "data", "processed")
DATA_EXT     <- file.path(BASE_DIR, "data", "external")
RES_TABLES   <- file.path(BASE_DIR, "results", "tables")
RES_FIG      <- file.path(BASE_DIR, "results", "figures")

# Sub-figure directories
FIG_WGCNA    <- file.path(RES_FIG, "wgcna")
FIG_DEG      <- file.path(RES_FIG, "deg")
FIG_ENRICH   <- file.path(RES_FIG, "enrichment")
FIG_PPI      <- file.path(RES_FIG, "ppi")
FIG_HUB      <- file.path(RES_FIG, "hub")
FIG_GSEA     <- file.path(RES_FIG, "gsea")
FIG_CERNA    <- file.path(RES_FIG, "cerna")

# Ensure all directories exist
for (d in c(DATA_RAW, DATA_PROC, DATA_EXT, RES_TABLES,
            FIG_WGCNA, FIG_DEG, FIG_ENRICH, FIG_PPI,
            FIG_HUB, FIG_GSEA, FIG_CERNA)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# --- Analysis parameters (as specified in the paper) ------------------------
PARAMS <- list(
  # DEG thresholds (paper: adj.p<0.05, |log2FC|>1)
  deg_adjp     = 0.05,
  deg_lfc      = 1,

  # WGCNA parameters (paper: β=12, R²=0.85, minModuleSize=25)
  wgcna_power  = 12,
  wgcna_r2     = 0.85,
  wgcna_minmod = 25,

  # LASSO lambda (paper: lambda.min = 0.06493903)
  lasso_lambda = 0.06493903,

  # Enrichment thresholds
  enrich_qval  = 0.05,

  # GSEA adjusted p threshold
  gsea_adjp    = 0.05,

  # miRNA prediction thresholds (miRWalk / Starbase)
  mirwalk_p    = 0.95,
  mirwalk_e    = -15
)

message("Global paths and parameters set.")

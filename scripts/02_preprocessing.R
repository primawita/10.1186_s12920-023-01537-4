# =============================================================================
# 02_preprocessing.R
# Data preprocessing: probe → gene, merge GSE110811 + GSE24673, batch correct
#
# Platform info (confirmed from GEO):
#   GSE110811 → GPL16686 (Affymetrix HuGene-2.0-st)
#               fData has NO Gene Symbol → use hugene20sttranscriptcluster.db
#               Samples: 28 Retinoblastoma, 3 Normal retina, 3 Retinocytoma
#
#   GSE24673  → GPL6244  (Affymetrix HuGene-1.0-st)
#               fData has "Gene symbol" (lowercase s) from annot.gz
#               Samples: 9 Retinoblastoma (6 chemo-treated, 3 untreated), 2 Normal
#
# NOTE: GSE110811 currently has 34 samples on GEO (28 RB + 6 Normal/Retinocytoma).
#       The paper reported 50 (31 RB + 19 Normal); the dataset may have changed
#       since publication. Retinocytoma is treated as Normal here (benign precursor).
# =============================================================================

source("scripts/00_setup.R")
library(hugene20sttranscriptcluster.db)
library(AnnotationDbi)

# --- Load raw GEO data -------------------------------------------------------
eset1 <- readRDS(file.path(DATA_RAW, "GSE110811.rds"))[[1]]
eset2 <- readRDS(file.path(DATA_RAW, "GSE24673.rds"))[[1]]

expr1 <- exprs(eset1)
expr2 <- exprs(eset2)
pd1   <- pData(eset1)
pd2   <- pData(eset2)
fd2   <- fData(eset2)

# =============================================================================
# 1) GROUP LABELS — use source_name_ch1 only (NOT all columns)
#    Reason: other pData fields (e.g. extraction_protocol_ch1) mention
#    "Retinoblastoma" even for normal samples, causing false-positive matches.
# =============================================================================

# GSE110811: source_name_ch1 = "Retinoblastoma" / "Matched normal retina" / "Matched retinocytoma"
group1 <- factor(
  ifelse(grepl("retinoblastoma", pd1$source_name_ch1, ignore.case = TRUE),
         "RB", "Normal"),
  levels = c("Normal", "RB")
)

# GSE24673: source_name_ch1 = "Retinoblastoma -Chemotreated" / "Retinoblastoma -NO Chemotreated"
#                              "Retina from healthy adult"
group2 <- factor(
  ifelse(grepl("retinoblastoma", pd2$source_name_ch1, ignore.case = TRUE),
         "RB", "Normal"),
  levels = c("Normal", "RB")
)

message("GSE110811 — Normal: ", sum(group1 == "Normal"),
        "  RB: ", sum(group1 == "RB"))
# Expected with current GEO data: 6 Normal (3 retina + 3 retinocytoma), 28 RB

message("GSE24673  — Normal: ", sum(group2 == "Normal"),
        "  RB: ", sum(group2 == "RB"))
# Expected: 2 Normal, 9 RB

# =============================================================================
# 2) PROBE → GENE SYMBOL MAPPING
# =============================================================================

# --- GSE110811 (GPL16686 / HuGene-2.0-st) ------------------------------------
# fData has no Gene Symbol column; use hugene20sttranscriptcluster.db instead
message("Mapping GSE110811 probes via hugene20sttranscriptcluster.db ...")
sym1 <- mapIds(
  hugene20sttranscriptcluster.db,
  keys    = rownames(expr1),
  column  = "SYMBOL",
  keytype = "PROBEID",
  multiVals = "first"
)

# --- GSE24673 (GPL6244 / HuGene-1.0-st) --------------------------------------
# fData column is "Gene symbol" (lowercase 's') from the .annot.gz file
message("Mapping GSE24673 probes via fData 'Gene symbol' column ...")
sym2 <- fd2[["Gene symbol"]]
names(sym2) <- rownames(fd2)

# =============================================================================
# 3) COLLAPSE PROBES → GENES (mean of probes mapping to the same gene)
# =============================================================================
collapse_to_gene <- function(expr, symbols) {
  keep    <- !is.na(symbols) & nchar(trimws(symbols)) > 0
  expr    <- expr[keep, ]
  symbols <- trimws(symbols[keep])

  as.data.frame(expr) %>%
    mutate(SYMBOL = symbols) %>%
    group_by(SYMBOL) %>%
    summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = "drop") %>%
    column_to_rownames("SYMBOL") %>%
    as.matrix()
}

expr1_g <- collapse_to_gene(expr1, sym1[rownames(expr1)])
expr2_g <- collapse_to_gene(expr2, sym2[rownames(expr2)])

message("GSE110811 — genes after collapse: ", nrow(expr1_g))
message("GSE24673  — genes after collapse: ", nrow(expr2_g))

# =============================================================================
# 4) MERGE ON COMMON GENES
# =============================================================================
common_genes <- intersect(rownames(expr1_g), rownames(expr2_g))
message("Common genes between datasets: ", length(common_genes))

expr1_g <- expr1_g[common_genes, ]
expr2_g <- expr2_g[common_genes, ]

expr_merged <- cbind(expr1_g, expr2_g)
group_all   <- factor(c(as.character(group1), as.character(group2)),
                      levels = c("Normal", "RB"))
batch       <- factor(c(rep("GSE110811", ncol(expr1_g)),
                        rep("GSE24673",  ncol(expr2_g))))

message("Merged matrix: ", nrow(expr_merged), " genes x ", ncol(expr_merged), " samples")
message("Normal: ", sum(group_all == "Normal"), "  RB: ", sum(group_all == "RB"))

# =============================================================================
# 5) BATCH EFFECT CORRECTION (limma::removeBatchEffect)
# =============================================================================
message("Applying batch correction ...")
design_bc <- model.matrix(~group_all)   # tell removeBatchEffect to preserve group effect
expr_bc   <- removeBatchEffect(expr_merged, batch = batch, design = design_bc)

# =============================================================================
# 6) SAVE PROCESSED DATA
# =============================================================================
saveRDS(expr_merged, file.path(DATA_PROC, "expr_merged_raw.rds"))
saveRDS(expr_bc,     file.path(DATA_PROC, "expr_merged_bc.rds"))
saveRDS(group_all,   file.path(DATA_PROC, "group_all.rds"))
saveRDS(batch,       file.path(DATA_PROC, "batch.rds"))
write.csv(
  data.frame(sample = colnames(expr_merged),
             group  = as.character(group_all),
             batch  = as.character(batch)),
  file.path(DATA_PROC, "sample_metadata.csv"), row.names = FALSE
)

message("Preprocessing complete.")
message("  expr_merged_raw.rds  — merged, uncorrected matrix")
message("  expr_merged_bc.rds   — batch-corrected matrix")
message("  group_all.rds        — RB/Normal factor vector")
message("  batch.rds            — GSE batch factor vector")
message("  sample_metadata.csv  — sample annotations")

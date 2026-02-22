# =============================================================================
# 01_data_acquisition.R
# Download all GEO datasets used in Mao et al. (2023)
#
# Datasets:
#   GSE110811 — mRNA, 19 normal retinal tissue + 31 RB samples
#   GSE24673  — mRNA, 2 normal (cadaveric eye) + 9 RB samples
#   GSE41321  — miRNA, used for DEmiRNA identification (ceRNA network)
#   GSE125903 — lncRNA, used for DElncRNA identification (ceRNA network)
# =============================================================================

source("scripts/00_setup.R")

# Fix for macOS download failures: use libcurl and extend timeout
options(timeout = 600)
options(download.file.method = "libcurl")

# Helper: manually download GSE matrix with curl fallback, then parse with GEOquery
download_gse <- function(gse_id, destdir = DATA_RAW) {
  rds_path <- file.path(destdir, paste0(gse_id, ".rds"))
  if (file.exists(rds_path)) {
    message(gse_id, " already downloaded. Loading from cache.")
    return(readRDS(rds_path))
  }

  gz_file <- file.path(destdir, paste0(gse_id, "_series_matrix.txt.gz"))

  # Download the series matrix file directly if not already present
  if (!file.exists(gz_file)) {
    url <- paste0(
      "https://ftp.ncbi.nlm.nih.gov/geo/series/",
      sub("\\d{3}$", "nnn", gse_id), "/", gse_id,
      "/matrix/", gse_id, "_series_matrix.txt.gz"
    )
    message("Downloading ", gse_id, " from NCBI FTP: ", url)

    # Try libcurl first, fall back to curl system command
    status <- tryCatch(
      download.file(url, destfile = gz_file, mode = "wb", method = "libcurl"),
      error = function(e) {
        message("libcurl failed, trying system curl ...")
        system(paste0('curl -L -o "', gz_file, '" "', url, '"'))
      }
    )

    if (!file.exists(gz_file) || file.size(gz_file) < 1000) {
      stop("Download failed for ", gse_id, ". Check your internet connection or download manually from:\n",
           "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", gse_id)
    }
  }

  message("Parsing ", gse_id, " ...")
  gse <- getGEO(filename = gz_file, GSEMatrix = TRUE)
  # getGEO with filename= returns an ExpressionSet directly (not a list)
  if (!is.list(gse)) gse <- list(gse)

  saveRDS(gse, rds_path)
  message(gse_id, " saved to ", rds_path)
  return(gse)
}

# --- Download datasets -------------------------------------------------------
gse_110811 <- download_gse("GSE110811")
gse_24673  <- download_gse("GSE24673")
gse_41321  <- download_gse("GSE41321")   # miRNA — ceRNA step
gse_125903 <- download_gse("GSE125903")  # lncRNA — ceRNA step

# --- Extract and inspect the first (and usually only) ExpressionSet ----------
# mRNA datasets
eset1 <- gse_110811[[1]]
eset2 <- gse_24673[[1]]

message("\n--- GSE110811 ---")
message("Dimensions: ", nrow(eset1), " probes x ", ncol(eset1), " samples")
message("Sample columns: ", paste(head(colnames(pData(eset1))), collapse = ", "))

message("\n--- GSE24673 ---")
message("Dimensions: ", nrow(eset2), " probes x ", ncol(eset2), " samples")
message("Sample columns: ", paste(head(colnames(pData(eset2))), collapse = ", "))

# miRNA dataset
eset_mirna <- gse_41321[[1]]
message("\n--- GSE41321 (miRNA) ---")
message("Dimensions: ", nrow(eset_mirna), " probes x ", ncol(eset_mirna), " samples")

# lncRNA dataset
eset_lnc <- gse_125903[[1]]
message("\n--- GSE125903 (lncRNA) ---")
message("Dimensions: ", nrow(eset_lnc), " probes x ", ncol(eset_lnc), " samples")

# --- Inspect phenotype data to confirm group labels --------------------------
# GSE110811: check which column distinguishes RB from normal
pd1 <- pData(eset1)
message("\nGSE110811 phenotype column names:")
print(colnames(pd1))
message("Unique tissue/source values:")
print(unique(pd1$source_name_ch1))

# GSE24673
pd2 <- pData(eset2)
message("\nGSE24673 phenotype column names:")
print(colnames(pd2))
print(unique(pd2$source_name_ch1))

# GSE41321 (miRNA)
pd_mirna <- pData(eset_mirna)
message("\nGSE41321 phenotype column names:")
print(colnames(pd_mirna))
print(unique(pd_mirna$source_name_ch1))

# GSE125903 (lncRNA)
pd_lnc <- pData(eset_lnc)
message("\nGSE125903 phenotype column names:")
print(colnames(pd_lnc))
print(unique(pd_lnc$source_name_ch1))

# --- Inspect feature (probe) annotation to confirm gene symbol column --------
fd1 <- fData(eset1)
fd2 <- fData(eset2)
message("\nGSE110811 feature column names:")
print(colnames(fd1))
message("\nGSE24673 feature column names:")
print(colnames(fd2))

message("\nData acquisition complete. Review output above to confirm:")
message("  1) Correct phenotype column for RB/Normal labels.")
message("  2) Correct feature column for Gene Symbol.")
message("  => Update SYMBOL_COL1, SYMBOL_COL2 in 02_preprocessing.R if needed.")

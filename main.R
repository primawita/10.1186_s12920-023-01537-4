# =============================================================================
# main.R
# Master script — Mao et al. (2023) BMC Medical Genomics 16:101
# "Retinoblastoma gene expression profiling based on bioinformatics analysis"
# DOI: 10.1186/s12920-023-01537-4
#
# Run this script from the project root (where RetinoblastomaRB.Rproj lives).
# Each step saves intermediate files so individual steps can be re-run.
#
# WORKFLOW:
#   00 → Install & configure packages
#   01 → Download GEO datasets (GSE110811, GSE24673, GSE41321, GSE125903)
#   02 → Preprocessing (probe→gene, merge, batch correction)
#   03 → WGCNA (module detection; MEgreen → 332 genes)
#   04 → DEG analysis (limma; 384 DEGs)
#   05 → DERBG identification (Venn: DEGs ∩ module genes → 133 DERBGs)
#   06 → GO/KEGG enrichment of DERBGs
#   07 → PPI network (STRING; top 10 by MCC)
#   08 → Hub screening (RF top10 + LASSO → PDE8B, ESRRB, SPRY2)
#   09 → Single-gene GSEA for Hub DERBGs
#   10 → ceRNA network (DEmiRNAs, DElncRNAs, miRWalk, Starbase)
#         *** Step 10 requires manual web downloads — see script for instructions ***
# =============================================================================

# Uncomment steps you want to run (or run all sequentially):

message("=== Step 00: Setup ===")
source("scripts/00_setup.R")

message("=== Step 01: Data Acquisition ===")
source("scripts/01_data_acquisition.R")

message("=== Step 02: Preprocessing ===")
source("scripts/02_preprocessing.R")

message("=== Step 03: WGCNA ===")
source("scripts/03_wgcna.R")

message("=== Step 04: DEG Analysis ===")
source("scripts/04_deg_analysis.R")

message("=== Step 05: DERBG Identification ===")
source("scripts/05_derbg_identification.R")

message("=== Step 06: GO/KEGG Enrichment ===")
source("scripts/06_enrichment.R")

message("=== Step 07: PPI Network ===")
source("scripts/07_ppi_network.R")

message("=== Step 08: Hub DERBG Screening (RF + LASSO) ===")
source("scripts/08_hub_screening.R")

message("=== Step 09: Single-gene GSEA ===")
source("scripts/09_gsea.R")

message("=== Step 10: ceRNA Network ===")
message("    NOTE: This step requires manual web downloads.")
message("    See scripts/10_cerna_network.R for instructions before running.")
# source("scripts/10_cerna_network.R")   # uncomment after downloading web-tool files

message("\n=== Analysis complete ===")
message("Results saved in:")
message("  results/tables/   — CSV tables")
message("  results/figures/  — PNG plots organized by analysis step")

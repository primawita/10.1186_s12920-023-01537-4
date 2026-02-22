# =============================================================================
# 05_derbg_identification.R
# Identify Differentially Expressed Retinoblastoma Genes (DERBGs)
#
# Method: Venn diagram intersection of DEGs (step 4) with WGCNA module genes (step 3)
# Paper: 384 DEGs ∩ 332 MEgreen genes = 133 DERBGs (Fig. 2C)
# =============================================================================

source("scripts/00_setup.R")
library(VennDiagram)
library(WGCNA)
cor <- WGCNA::cor

# =============================================================================
# 0) LOAD / REGENERATE WGCNA MODULE GENES
#    If the CSV is missing or empty (from a previous broken run), rebuild it
#    from the saved WGCNA RDS objects — no need to re-run blockwiseModules.
# =============================================================================
module_csv <- file.path(DATA_PROC, "wgcna_module_genes.csv")

needs_regen <- !file.exists(module_csv) ||
               file.size(module_csv) < 10 ||           # effectively empty
               nrow(tryCatch(read.csv(module_csv),
                             error = function(e) data.frame())) == 0

if (needs_regen) {
  message("wgcna_module_genes.csv is missing or empty — regenerating from saved RDS files ...")

  rds_colors <- file.path(DATA_PROC, "wgcna_module_colors.rds")
  rds_MEs    <- file.path(DATA_PROC, "wgcna_MEs.rds")
  rds_expr   <- file.path(DATA_PROC, "expr_merged_bc.rds")
  rds_group  <- file.path(DATA_PROC, "group_all.rds")

  if (!all(file.exists(c(rds_colors, rds_MEs, rds_expr, rds_group)))) {
    stop("Required WGCNA RDS files not found in data/processed/. ",
         "Please re-run scripts/03_wgcna.R first.")
  }

  moduleColors <- readRDS(rds_colors)
  MEs          <- readRDS(rds_MEs)
  expr_bc_tmp  <- readRDS(rds_expr)
  group_tmp    <- readRDS(rds_group)

  datExpr_tmp <- t(expr_bc_tmp)
  trait_tmp   <- data.frame(
    control = as.numeric(group_tmp == "Normal"),
    RB      = as.numeric(group_tmp == "RB"),
    row.names = rownames(datExpr_tmp)
  )

  modTraitCor <- cor(MEs, trait_tmp, use = "p")
  top_mod     <- names(which.max(modTraitCor[, "RB"]))
  mod_name    <- sub("ME", "", top_mod)
  in_mod      <- moduleColors == mod_name

  # Gene names come from rownames(expr_bc_tmp) = colnames(datExpr).
  # names(moduleColors) may be NULL after saveRDS/readRDS in some WGCNA versions.
  gene_names  <- rownames(expr_bc_tmp)
  regen_genes <- gene_names[in_mod]
  regen_genes <- regen_genes[!is.na(regen_genes)]

  message("Top module: ", top_mod, "  Genes: ", length(regen_genes))
  write.csv(data.frame(gene = regen_genes), module_csv, row.names = FALSE)
  message("wgcna_module_genes.csv regenerated.")
}

# --- Load results from previous steps ----------------------------------------
deg_sig      <- read.csv(file.path(RES_TABLES, "DEG_significant.csv"))
module_genes <- read.csv(module_csv)$gene

degs      <- deg_sig$gene[!is.na(deg_sig$gene)]
mod_genes <- module_genes[!is.na(module_genes)]

message("DEGs: ", length(degs))
message("WGCNA module genes: ", length(mod_genes))

# =============================================================================
# 1) VENN DIAGRAM INTERSECTION — Fig. 2C
# =============================================================================
derbgs <- intersect(degs, mod_genes)
message("DERBGs (intersection): ", length(derbgs))
# Expected with paper's data: 133; actual may differ due to fewer samples

venn_plot <- venn.diagram(
  x              = list(DEGs = degs, modGenes = mod_genes),
  category.names = c("DEGs", "modGenes"),
  filename       = NULL,
  fill           = c("#E41A1C", "#4DAF4A"),
  alpha          = 0.5,
  cex            = 2,
  cat.cex        = 1.5,
  main           = "DERBGs: DEGs ∩ WGCNA Module Genes",
  main.cex       = 1.5
)

png(file.path(FIG_DEG, "fig2C_venn_DERBGs.png"),
    width = 1200, height = 900, res = 150)
grid::grid.draw(venn_plot)
dev.off()
message("Venn diagram saved.")

# =============================================================================
# 2) ANNOTATE DERBGs WITH DEG STATISTICS
# =============================================================================
derbg_df <- deg_sig %>%
  filter(gene %in% derbgs) %>%
  arrange(adj.P.Val)

message("DERBGs — Up: ",   sum(derbg_df$status == "Up"))
message("DERBGs — Down: ", sum(derbg_df$status == "Down"))

# =============================================================================
# 3) SAVE
# =============================================================================
write.csv(derbg_df,
          file.path(RES_TABLES, "DERBGs.csv"), row.names = FALSE)

message("\nDERBG identification complete.")
message("  ", nrow(derbg_df), " DERBGs saved to results/tables/DERBGs.csv")

# =============================================================================
# 09_gsea.R
# Single-gene Gene Set Enrichment Analysis (GSEA) for Hub DERBGs
#
# Paper: KEGG gene sets, adj.p < 0.05
# Results (Fig. 5):
#   ESRRB — Cell cycle, DNA replication, Spliceosome, Oocyte meiosis, p53
#   SPRY2  — Cell cycle, DNA replication, p53 signaling, Spliceosome, Oocyte meiosis
#   PDE8B  — DNA replication, Hematopoietic cell lineage, Primary immunodeficiency,
#             Intestinal immune network for IgA, Ubiquitin-mediated proteolysis
# =============================================================================

source("scripts/00_setup.R")

# --- Load data ---------------------------------------------------------------
expr_bc   <- readRDS(file.path(DATA_PROC, "expr_merged_bc.rds"))
group_all <- readRDS(file.path(DATA_PROC, "group_all.rds"))
hub_genes <- readRDS(file.path(DATA_PROC, "hub_genes.rds"))

# Helper: convert gene symbols to Entrez IDs via bitr
sym_to_entrez <- function(symbols) {
  bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID",
       OrgDb = org.Hs.eg.db, drop = TRUE)
}

# All gene Entrez mapping
all_entrez <- sym_to_entrez(rownames(expr_bc))

# =============================================================================
# HELPER: single-gene GSEA
# For each hub gene, rank all other genes by their Pearson correlation with
# the hub gene's expression. Highly correlated genes are positively ranked.
# GSEA is then run on this ranked list using KEGG gene sets.
# =============================================================================
run_single_gene_gsea <- function(hub_gene, expr_mat, group,
                                 entrez_map, n_top = 5) {
  if (!hub_gene %in% rownames(expr_mat)) {
    message("Gene not found in expression matrix: ", hub_gene)
    return(NULL)
  }

  # Compute Pearson correlation of all genes with hub gene
  hub_expr <- as.numeric(expr_mat[hub_gene, ])
  cor_vals  <- apply(expr_mat, 1, function(g) cor(g, hub_expr, use = "complete.obs"))
  cor_vals  <- sort(cor_vals, decreasing = TRUE)

  # Translate to Entrez IDs
  gene_df   <- data.frame(SYMBOL = names(cor_vals), cor = cor_vals,
                          stringsAsFactors = FALSE)
  gene_df   <- merge(gene_df, entrez_map, by = "SYMBOL")
  gene_df   <- gene_df[!duplicated(gene_df$ENTREZID), ]
  gene_rank <- setNames(gene_df$cor, gene_df$ENTREZID)
  gene_rank <- sort(gene_rank, decreasing = TRUE)

  # KEGG GSEA
  gsea_res <- gseKEGG(
    geneList      = gene_rank,
    organism      = "hsa",
    minGSSize     = 10,
    maxGSSize     = 500,
    pvalueCutoff  = 1,       # keep all; filter by adjp later
    pAdjustMethod = "BH",
    verbose       = FALSE
  )

  return(gsea_res)
}

# =============================================================================
# RUN GSEA FOR EACH HUB GENE — Fig. 5A, B, C
# =============================================================================
gsea_results <- list()

for (gene in hub_genes) {
  message("\nRunning GSEA for: ", gene)

  entrez_map_df <- all_entrez  # SYMBOL → ENTREZID

  gsea_res <- run_single_gene_gsea(gene, expr_bc, group_all, entrez_map_df)

  if (is.null(gsea_res) || nrow(gsea_res@result) == 0) {
    message("No GSEA results for ", gene)
    next
  }

  gsea_results[[gene]] <- gsea_res

  # Filter significant pathways
  sig_paths <- gsea_res@result %>%
    filter(p.adjust < PARAMS$gsea_adjp) %>%
    arrange(p.adjust)

  message("Significant KEGG pathways for ", gene, ": ", nrow(sig_paths))
  if (nrow(sig_paths) > 0) print(head(sig_paths[, c("Description", "NES", "p.adjust")], 10))

  # Plot top 5 enrichment plots — Fig. 5
  top5_ids <- head(sig_paths$ID, 5)
  if (length(top5_ids) > 0) {
    p_gsea <- gseaplot2(gsea_res,
                        geneSetID = top5_ids,
                        title     = paste0("GSEA — ", gene),
                        pvalue_table = FALSE)

    ggsave(file.path(FIG_GSEA, paste0("fig5_GSEA_", gene, ".png")),
           p_gsea, width = 10, height = 8, dpi = 300)
    message("GSEA plot saved for: ", gene)
  }

  # Save per-gene results table
  write.csv(gsea_res@result,
            file.path(RES_TABLES, paste0("GSEA_", gene, ".csv")),
            row.names = FALSE)
}

# =============================================================================
# SAVE R OBJECTS
# =============================================================================
saveRDS(gsea_results, file.path(DATA_PROC, "gsea_results.rds"))

message("\nSingle-gene GSEA complete.")
message("  Results saved to results/tables/GSEA_<gene>.csv")
message("  Plots saved to results/figures/gsea/")

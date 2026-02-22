# =============================================================================
# 06_enrichment.R
# GO and KEGG enrichment analysis of DERBGs
#
# Paper results (Fig. 3C–F):
#   GO BP — sensory perception of light stimulus, visual perception,
#            detection of visible light, photoreceptor outer segment, etc.
#   KEGG  — Phototransduction, Axon guidance, Stem cell pluripotency,
#            Ferroptosis, Cocaine addiction
# =============================================================================

source("scripts/00_setup.R")

# --- Load DERBGs -------------------------------------------------------------
derbg_df <- read.csv(file.path(RES_TABLES, "DERBGs.csv"))
derbgs    <- derbg_df$gene

if (length(derbgs) == 0) {
  stop("DERBGs.csv is empty. Re-run scripts 03 → 05 to regenerate DERBGs.\n",
       "Tip: if WGCNA objects are already saved, run the quick-fix snippet\n",
       "     in the console (see README or session notes) to regenerate\n",
       "     wgcna_module_genes.csv without re-running blockwiseModules.")
}

message("DERBGs loaded: ", length(derbgs))

# Convert gene symbols to Entrez IDs (needed for KEGG)
entrez_map <- bitr(derbgs,
                   fromType = "SYMBOL",
                   toType   = "ENTREZID",
                   OrgDb    = org.Hs.eg.db)
message("Genes successfully mapped to Entrez: ",
        nrow(entrez_map), " / ", length(derbgs))

entrez_ids <- entrez_map$ENTREZID

# =============================================================================
# HELPER: save dotplot + barplot + chord diagram
# =============================================================================
save_enrichment_plots <- function(ego, prefix, title, fig_dir,
                                  show_cat = 15) {
  if (is.null(ego) || nrow(ego@result) == 0) {
    message("No significant terms for: ", prefix)
    return(invisible(NULL))
  }

  # Barplot — suppressWarnings: enrichplot passes by="Count" to newer ggplot2 which warns
  p_bar <- suppressWarnings(
    barplot(ego, showCategory = show_cat, title = title)
  ) + theme(axis.text.y = element_text(size = 9))
  ggsave(file.path(fig_dir, paste0(prefix, "_barplot.png")),
         p_bar, width = 10, height = 7, dpi = 300)

  # Dotplot
  p_dot <- suppressWarnings(
    dotplot(ego, showCategory = show_cat, title = title)
  ) + theme(axis.text.y = element_text(size = 9))
  ggsave(file.path(fig_dir, paste0(prefix, "_dotplot.png")),
         p_dot, width = 10, height = 7, dpi = 300)

  # Chord / cnetplot (gene-concept network)
  # colorEdge and circular were removed in newer enrichplot versions
  tryCatch({
    p_cnet <- cnetplot(ego, showCategory = show_cat) +
      ggtitle(title)
    ggsave(file.path(fig_dir, paste0(prefix, "_cnetplot.png")),
           p_cnet, width = 12, height = 10, dpi = 300)
  }, error = function(e) message("cnetplot skipped: ", e$message))
}

# =============================================================================
# 1) GO ENRICHMENT — Biological Process (BP) — Fig. 3C, D
# =============================================================================
message("Running GO BP enrichment ...")
ego_bp <- enrichGO(
  gene          = derbgs,
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",
  ont           = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff  = PARAMS$enrich_qval,
  readable      = TRUE
)
message("GO BP significant terms: ", nrow(ego_bp@result))
save_enrichment_plots(ego_bp, "fig3C_GO_BP", "GO Biological Process — DERBGs", FIG_ENRICH)

# GO CC
message("Running GO CC enrichment ...")
ego_cc <- enrichGO(
  gene          = derbgs,
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",
  ont           = "CC",
  pAdjustMethod = "BH",
  qvalueCutoff  = PARAMS$enrich_qval,
  readable      = TRUE
)
save_enrichment_plots(ego_cc, "fig3C_GO_CC", "GO Cellular Component — DERBGs", FIG_ENRICH)

# GO MF
message("Running GO MF enrichment ...")
ego_mf <- enrichGO(
  gene          = derbgs,
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",
  ont           = "MF",
  pAdjustMethod = "BH",
  qvalueCutoff  = PARAMS$enrich_qval,
  readable      = TRUE
)
save_enrichment_plots(ego_mf, "fig3C_GO_MF", "GO Molecular Function — DERBGs", FIG_ENRICH)

# Combined GO dotplot (all three ontologies)
# dotplot(split="ONTOLOGY") already adds facets internally; do NOT add facet_grid again
tryCatch({
  if (!is.null(ego_bp) && nrow(ego_bp@result) > 0) {
    ego_all <- merge_result(list(BP = ego_bp, CC = ego_cc, MF = ego_mf))
    p_all <- suppressWarnings(
      dotplot(ego_all, showCategory = 5, split = "ONTOLOGY")
    ) + ggtitle("GO enrichment — DERBGs")
    ggsave(file.path(FIG_ENRICH, "fig3C_GO_all_facet.png"),
           p_all, width = 10, height = 12, dpi = 300)
  }
}, error = function(e) message("Combined GO plot skipped: ", e$message))

# =============================================================================
# 2) KEGG PATHWAY ENRICHMENT — Fig. 3E, F
# =============================================================================
message("Running KEGG enrichment ...")
kegg <- enrichKEGG(
  gene          = entrez_ids,
  organism      = "hsa",
  pAdjustMethod = "BH",
  qvalueCutoff  = PARAMS$enrich_qval
)
# Readable gene names
if (is.null(kegg)) {
  message("KEGG enrichment: no pathways found (NULL result — too few mappable genes)")
  kegg_r <- NULL
} else {
  kegg_r <- setReadable(kegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  message("KEGG significant pathways: ", nrow(kegg@result))
  save_enrichment_plots(kegg_r, "fig3E_KEGG", "KEGG Pathway Enrichment — DERBGs", FIG_ENRICH)
}

# =============================================================================
# 3) SAVE ENRICHMENT TABLES
# =============================================================================
if (!is.null(ego_bp) && nrow(ego_bp@result) > 0)
  write.csv(ego_bp@result, file.path(RES_TABLES, "GO_BP_enrichment.csv"), row.names = FALSE)
if (!is.null(ego_cc) && nrow(ego_cc@result) > 0)
  write.csv(ego_cc@result, file.path(RES_TABLES, "GO_CC_enrichment.csv"), row.names = FALSE)
if (!is.null(ego_mf) && nrow(ego_mf@result) > 0)
  write.csv(ego_mf@result, file.path(RES_TABLES, "GO_MF_enrichment.csv"), row.names = FALSE)
if (!is.null(kegg) && nrow(kegg@result) > 0)
  write.csv(kegg@result,   file.path(RES_TABLES, "KEGG_enrichment.csv"),  row.names = FALSE)

# Save R objects for downstream use
saveRDS(ego_bp, file.path(DATA_PROC, "ego_bp.rds"))
saveRDS(kegg,   file.path(DATA_PROC, "kegg.rds"))

message("\nEnrichment analysis complete. Plots saved to results/figures/enrichment/")

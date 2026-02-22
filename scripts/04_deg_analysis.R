# =============================================================================
# 04_deg_analysis.R
# Differential expression analysis with limma
#
# Paper: 384 DEGs total (188 down, 196 up)
#        Threshold: adj.p < 0.05 AND |log2FC| > 1
#        Output: volcano plot (Fig. 2A), heatmap (Fig. 2B)
# =============================================================================

source("scripts/00_setup.R")

# --- Load preprocessed data --------------------------------------------------
expr_bc   <- readRDS(file.path(DATA_PROC, "expr_merged_bc.rds"))
group_all <- readRDS(file.path(DATA_PROC, "group_all.rds"))
batch     <- readRDS(file.path(DATA_PROC, "batch.rds"))

# =============================================================================
# 1) LIMMA DIFFERENTIAL EXPRESSION
# =============================================================================
design <- model.matrix(~0 + group_all)
colnames(design) <- levels(group_all)   # "Normal", "RB"

fit  <- lmFit(expr_bc, design)
cont <- makeContrasts(RBvsNormal = RB - Normal, levels = design)
fit2 <- contrasts.fit(fit, cont)
fit2 <- eBayes(fit2)

deg <- topTable(fit2, number = Inf, adjust.method = "BH", sort.by = "p")
deg$gene <- rownames(deg)

# =============================================================================
# 2) CLASSIFY GENES
# =============================================================================
deg <- deg %>%
  mutate(status = case_when(
    adj.P.Val < PARAMS$deg_adjp & logFC >  PARAMS$deg_lfc ~ "Up",
    adj.P.Val < PARAMS$deg_adjp & logFC < -PARAMS$deg_lfc ~ "Down",
    TRUE ~ "NotSig"
  ))

deg_sig <- deg %>% filter(status %in% c("Up", "Down"))

message("Total DEGs: ", nrow(deg_sig))
message("  Up-regulated:   ", sum(deg_sig$status == "Up"))
message("  Down-regulated: ", sum(deg_sig$status == "Down"))
# Expected: 384 total (196 up, 188 down)

# =============================================================================
# 3) SAVE TABLES
# =============================================================================
write.csv(deg,     file.path(RES_TABLES, "DEG_full.csv"),        row.names = FALSE)
write.csv(deg_sig, file.path(RES_TABLES, "DEG_significant.csv"), row.names = FALSE)

# =============================================================================
# 4) VOLCANO PLOT — Fig. 2A
# =============================================================================
# Label top genes by significance
top_labels <- deg_sig %>%
  arrange(adj.P.Val) %>%
  dplyr::slice(1:20)

status_colors <- c("Up" = "#E41A1C", "Down" = "#377EB8", "NotSig" = "grey70")

p_volcano <- ggplot(deg, aes(x = logFC, y = -log10(adj.P.Val), color = status)) +
  geom_point(size = 1.2, alpha = 0.7) +
  geom_point(data = filter(deg, status != "NotSig"),
             size = 1.4, alpha = 0.8) +
  geom_vline(xintercept = c(-PARAMS$deg_lfc, PARAMS$deg_lfc),
             linetype = "dashed", color = "grey40", linewidth = 0.5) +
  geom_hline(yintercept = -log10(PARAMS$deg_adjp),
             linetype = "dashed", color = "grey40", linewidth = 0.5) +
  ggrepel::geom_text_repel(
    data = top_labels,
    aes(label = gene), size = 2.5, max.overlaps = 20,
    segment.color = "grey50", show.legend = FALSE
  ) +
  scale_color_manual(values = status_colors,
                     labels = c("Up" = paste0("Up (", sum(deg$status=="Up"), ")"),
                                "Down" = paste0("Down (", sum(deg$status=="Down"), ")"),
                                "NotSig" = "Not significant")) +
  theme_classic(base_size = 13) +
  labs(title = "Volcano plot: Retinoblastoma vs Normal",
       x = "log2 Fold Change", y = "-log10(FDR)", color = NULL) +
  theme(legend.position = "top")

ggsave(file.path(FIG_DEG, "fig2A_volcano.png"),
       p_volcano, width = 7, height = 6, dpi = 300)
message("Volcano plot saved.")

# =============================================================================
# 5) HEATMAP OF TOP DEGs — Fig. 2B
#    Paper shows heatmap of DEGs; use top significant genes sorted by adj.P.Val
# =============================================================================
top_n <- min(50, nrow(deg_sig))
top_genes <- deg_sig %>%
  arrange(adj.P.Val) %>%
  dplyr::slice(1:top_n) %>%
  pull(gene)

mat_top <- expr_bc[top_genes, ]

ann_col <- data.frame(
  Group = as.character(group_all),
  Batch = as.character(batch),
  row.names = colnames(mat_top)
)
ann_colors <- list(
  Group = c(Normal = "#377EB8", RB = "#E41A1C"),
  Batch = c(GSE110811 = "#F0E442", GSE24673 = "#56B4E9")
)

pheatmap(
  mat_top,
  scale            = "row",
  annotation_col   = ann_col,
  annotation_colors = ann_colors,
  show_colnames    = FALSE,
  fontsize_row     = 6,
  cluster_rows     = TRUE,
  cluster_cols     = TRUE,
  color            = colorRampPalette(c("#313695", "white", "#A50026"))(100),
  main             = paste("Heatmap — Top", top_n, "DEGs"),
  filename         = file.path(FIG_DEG, "fig2B_heatmap_topDEGs.png"),
  width = 9, height = 10
)
message("Heatmap saved.")

message("\nDEG analysis complete.")
message("  DEG_full.csv        — ", nrow(deg), " genes")
message("  DEG_significant.csv — ", nrow(deg_sig), " significant DEGs")

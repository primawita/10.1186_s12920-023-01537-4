# =============================================================================
# 10_cerna_network.R
# Competing Endogenous RNA (ceRNA) regulatory network
#
# Paper workflow:
#   1) DEmiRNAs — GSE41321 (limma, p<0.05, |logFC|>1); all 54 were upregulated
#   2) miRNA → mRNA predictions from miRWalk (p>0.95, energy<-15)
#      intersected with DEmiRNAs → 9 common miRNAs
#   3) DElncRNAs — GSE125903 (limma, p<0.05, |logFC|>1); 59 up / 24 down
#   4) lncRNA → miRNA predictions from Starbase (p>0.95, energy<-15)
#   5) ceRNA network: Hub DERBGs ← miRNAs ← lncRNAs
#   6) Visualised in Cytoscape (Fig. 6E)
#
# NOTE on web-tool steps:
#   miRWalk and Starbase are web-only tools. Their outputs must be downloaded
#   manually and placed in data/external/ before running the network section.
#   See instructions below.
# =============================================================================

source("scripts/00_setup.R")
library(igraph)
library(ggraph)

# =============================================================================
# 1) DEmiRNA ANALYSIS — GSE41321
# =============================================================================
message("--- DEmiRNA analysis (GSE41321) ---")
eset_mir <- readRDS(file.path(DATA_RAW, "GSE41321.rds"))[[1]]

expr_mir  <- exprs(eset_mir)
pd_mir    <- pData(eset_mir)
fd_mir    <- fData(eset_mir)

# Group labels
group_mir <- {
  x <- apply(pd_mir, 1, paste, collapse = "; ")
  factor(ifelse(grepl("retinoblastoma|\\bRB\\b", x, ignore.case = TRUE),
                "RB", "Normal"), levels = c("Normal", "RB"))
}
message("GSE41321 — Normal: ", sum(group_mir == "Normal"),
        "  RB: ", sum(group_mir == "RB"))

# Map probes to miRNA names (check fData column)
message("GSE41321 feature columns: ")
print(colnames(fd_mir))
# Common column names: "miRNA_ID", "Name", "Transcript ID", etc.
# Adjust MIRNA_COL to match the actual column in your fData
MIRNA_COL <- grep("mirna|name|transcript", colnames(fd_mir), ignore.case = TRUE, value = TRUE)[1]
message("Using column '", MIRNA_COL, "' for miRNA names")

mirna_names <- fd_mir[[MIRNA_COL]]
keep        <- !is.na(mirna_names) & nchar(trimws(mirna_names)) > 0
expr_mir    <- expr_mir[keep, ]
mirna_names <- trimws(mirna_names[keep])

# Aggregate duplicates
expr_mir_df <- as.data.frame(expr_mir) %>%
  mutate(MIRNA = mirna_names) %>%
  group_by(MIRNA) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = "drop") %>%
  column_to_rownames("MIRNA") %>%
  as.matrix()

# limma DEmiRNA
design_mir  <- model.matrix(~0 + group_mir)
colnames(design_mir) <- levels(group_mir)
fit_mir  <- lmFit(expr_mir_df, design_mir)
cont_mir <- makeContrasts(RBvsNormal = RB - Normal, levels = design_mir)
fit_mir2 <- contrasts.fit(fit_mir, cont_mir)
fit_mir2 <- eBayes(fit_mir2)

deg_mir  <- topTable(fit_mir2, number = Inf, adjust.method = "BH")
deg_mir$mirna <- rownames(deg_mir)

deg_mir <- deg_mir %>%
  mutate(status = case_when(
    adj.P.Val < 0.05 & logFC >  1 ~ "Up",
    adj.P.Val < 0.05 & logFC < -1 ~ "Down",
    TRUE ~ "NotSig"
  ))

demiRNAs <- deg_mir %>% filter(status == "Up") %>% pull(mirna)
message("DEmiRNAs (upregulated): ", length(demiRNAs))
# Expected: 54

# Volcano plot for DEmiRNAs — Fig. 6A
p_vol_mir <- ggplot(deg_mir, aes(x = logFC, y = -log10(adj.P.Val), color = status)) +
  geom_point(size = 1.2, alpha = 0.7) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  scale_color_manual(values = c(Up = "#E41A1C", Down = "#377EB8", NotSig = "grey70")) +
  theme_classic(base_size = 12) +
  labs(title = "Volcano — DEmiRNAs (GSE41321)",
       x = "log2 Fold Change", y = "-log10(FDR)", color = NULL)

ggsave(file.path(FIG_CERNA, "fig6A_DEmiRNA_volcano.png"),
       p_vol_mir, width = 7, height = 5, dpi = 300)

write.csv(deg_mir,   file.path(RES_TABLES, "DEmiRNA_full.csv"),        row.names = FALSE)
write.csv(data.frame(mirna = demiRNAs),
          file.path(RES_TABLES, "DEmiRNA_significant.csv"), row.names = FALSE)

# =============================================================================
# 2) DElncRNA ANALYSIS — GSE125903
# =============================================================================
message("\n--- DElncRNA analysis (GSE125903) ---")
eset_lnc <- readRDS(file.path(DATA_RAW, "GSE125903.rds"))[[1]]

expr_lnc  <- exprs(eset_lnc)
pd_lnc    <- pData(eset_lnc)
fd_lnc    <- fData(eset_lnc)

group_lnc <- {
  x <- apply(pd_lnc, 1, paste, collapse = "; ")
  factor(ifelse(grepl("retinoblastoma|\\bRB\\b", x, ignore.case = TRUE),
                "RB", "Normal"), levels = c("Normal", "RB"))
}
message("GSE125903 — Normal: ", sum(group_lnc == "Normal"),
        "  RB: ", sum(group_lnc == "RB"))

# Feature annotation
message("GSE125903 feature columns: ")
print(colnames(fd_lnc))
LNC_COL <- grep("gene.?symbol|name|transcript", colnames(fd_lnc), ignore.case = TRUE, value = TRUE)[1]
message("Using column '", LNC_COL, "' for lncRNA names")

lnc_names <- fd_lnc[[LNC_COL]]
keep_lnc  <- !is.na(lnc_names) & nchar(trimws(lnc_names)) > 0
expr_lnc  <- expr_lnc[keep_lnc, ]
lnc_names <- trimws(lnc_names[keep_lnc])

expr_lnc_df <- as.data.frame(expr_lnc) %>%
  mutate(LNC = lnc_names) %>%
  group_by(LNC) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = "drop") %>%
  column_to_rownames("LNC") %>%
  as.matrix()

design_lnc  <- model.matrix(~0 + group_lnc)
colnames(design_lnc) <- levels(group_lnc)
fit_lnc  <- lmFit(expr_lnc_df, design_lnc)
cont_lnc <- makeContrasts(RBvsNormal = RB - Normal, levels = design_lnc)
fit_lnc2 <- contrasts.fit(fit_lnc, cont_lnc)
fit_lnc2 <- eBayes(fit_lnc2)

deg_lnc  <- topTable(fit_lnc2, number = Inf, adjust.method = "BH")
deg_lnc$lnc <- rownames(deg_lnc)
deg_lnc <- deg_lnc %>%
  mutate(status = case_when(
    adj.P.Val < 0.05 & logFC >  1 ~ "Up",
    adj.P.Val < 0.05 & logFC < -1 ~ "Down",
    TRUE ~ "NotSig"
  ))

delnc_up   <- deg_lnc %>% filter(status == "Up")   %>% pull(lnc)
delnc_down <- deg_lnc %>% filter(status == "Down")  %>% pull(lnc)
message("DElncRNAs up: ", length(delnc_up), "  down: ", length(delnc_down))
# Expected: 59 up, 24 down

# Volcano plot — Fig. 6C
p_vol_lnc <- ggplot(deg_lnc, aes(x = logFC, y = -log10(adj.P.Val), color = status)) +
  geom_point(size = 1.2, alpha = 0.7) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  scale_color_manual(values = c(Up = "#E41A1C", Down = "#377EB8", NotSig = "grey70",
                                 NA = "grey80")) +
  theme_classic(base_size = 12) +
  labs(title = "Volcano — DElncRNAs (GSE125903)",
       x = "log2 Fold Change", y = "-log10(FDR)", color = NULL)

ggsave(file.path(FIG_CERNA, "fig6C_DElncRNA_volcano.png"),
       p_vol_lnc, width = 7, height = 5, dpi = 300)

write.csv(deg_lnc, file.path(RES_TABLES, "DElncRNA_full.csv"), row.names = FALSE)

# =============================================================================
# 3) miRNA TARGET PREDICTION (miRWalk / Starbase)
#    These are web-based tools. Follow the instructions below:
#
#    miRWalk (http://mirwalk.umm.uni-heidelberg.de/):
#      - Input: hub gene names (PDE8B, ESRRB, SPRY2)
#      - Filter: binding p > 0.95, energy < -15
#      - Download results as CSV → place in data/external/mirwalk_predictions.csv
#        Expected columns: miRNA, gene (target)
#
#    Starbase (http://starbase.sysu.edu.cn/):
#      - Input: common miRNAs from step above
#      - Filter: binding p > 0.95, energy < -15
#      - Download lncRNA predictions → data/external/starbase_lnc_predictions.csv
#        Expected columns: miRNA, lncRNA
# =============================================================================

mirwalk_file  <- file.path(DATA_EXT, "mirwalk_predictions.csv")
starbase_file <- file.path(DATA_EXT, "starbase_lnc_predictions.csv")

if (!file.exists(mirwalk_file) || !file.exists(starbase_file)) {
  message("\n========================================================")
  message("MANUAL STEP REQUIRED: Web-tool predictions not found.")
  message("  1) Go to http://mirwalk.umm.uni-heidelberg.de/")
  message("     Input genes: ", paste(readRDS(file.path(DATA_PROC, "hub_genes.rds")), collapse = ", "))
  message("     Filter: p > 0.95, energy < -15")
  message("     Save as: data/external/mirwalk_predictions.csv")
  message("  2) Go to http://starbase.sysu.edu.cn/")
  message("     Input: common miRNAs (see results/tables/DEmiRNA_significant.csv)")
  message("     Filter: p > 0.95, energy < -15")
  message("     Save as: data/external/starbase_lnc_predictions.csv")
  message("  Re-run this script after downloading the files.")
  message("========================================================\n")
  stop("Missing miRWalk / Starbase prediction files. See instructions above.")
}

# =============================================================================
# 4) CONSTRUCT ceRNA NETWORK
# =============================================================================
hub_genes <- readRDS(file.path(DATA_PROC, "hub_genes.rds"))

mirwalk  <- read.csv(mirwalk_file)     # columns: miRNA, gene
starbase <- read.csv(starbase_file)    # columns: miRNA, lncRNA

# Predicted miRNAs for hub genes that overlap DEmiRNAs
hub_mirnas <- mirwalk %>%
  filter(gene %in% hub_genes) %>%
  distinct(miRNA)
common_mirnas <- intersect(hub_mirnas$miRNA, demiRNAs)
message("Common miRNAs (predicted ∩ DEmiRNA): ", length(common_mirnas))
# Expected: 9 miRNAs

# Filter Starbase to common miRNAs and DElncRNAs
all_delncs <- c(delnc_up, delnc_down)
lnc_mirna_pairs <- starbase %>%
  filter(miRNA %in% common_mirnas, lncRNA %in% all_delncs)

# Build edges: lncRNA → miRNA → Hub gene (ceRNA axis)
edges_hub_mir <- mirwalk %>%
  filter(miRNA %in% common_mirnas, gene %in% hub_genes) %>%
  select(from = miRNA, to = gene) %>%
  mutate(type = "miRNA-mRNA")

edges_lnc_mir <- lnc_mirna_pairs %>%
  select(from = lncRNA, to = miRNA) %>%
  mutate(type = "lncRNA-miRNA")

edges_all <- bind_rows(edges_hub_mir, edges_lnc_mir)

# Build igraph
g_cerna <- graph_from_data_frame(edges_all, directed = TRUE)

# Node types
V(g_cerna)$node_type <- case_when(
  V(g_cerna)$name %in% hub_genes       ~ "Hub DERBG",
  V(g_cerna)$name %in% common_mirnas   ~ "miRNA",
  TRUE                                   ~ "lncRNA"
)

# Visualise ceRNA network — Fig. 6E
node_colors <- c("Hub DERBG" = "#E41A1C", "miRNA" = "#377EB8", "lncRNA" = "#4DAF4A")
node_shapes <- c("Hub DERBG" = "ellipse", "miRNA" = "rectangle", "lncRNA" = "diamond")

p_cerna <- ggraph(g_cerna, layout = "stress") +
  geom_edge_arc(aes(color = type), strength = 0.1,
                arrow = arrow(length = unit(2, "mm"), type = "closed"),
                end_cap = circle(3, "mm"), linewidth = 0.5, alpha = 0.7) +
  geom_node_point(aes(color = node_type), size = 6, alpha = 0.9) +
  geom_node_text(aes(label = name), size = 2.8, repel = TRUE) +
  scale_color_manual(values = node_colors) +
  scale_edge_color_manual(values = c("miRNA-mRNA" = "#E41A1C",
                                      "lncRNA-miRNA" = "#377EB8")) +
  theme_void(base_size = 12) +
  labs(title = "ceRNA Regulatory Network — Hub DERBGs",
       color = "Node type", edge_color = "Interaction type") +
  theme(legend.position = "right")

ggsave(file.path(FIG_CERNA, "fig6E_ceRNA_network.png"),
       p_cerna, width = 12, height = 10, dpi = 300)
message("ceRNA network plot saved.")

# miRNA network — Fig. 6B
mir_hub_edges <- edges_hub_mir
g_mir <- graph_from_data_frame(mir_hub_edges, directed = FALSE)
p_mir <- ggraph(g_mir, layout = "star", center = hub_genes[1]) +
  geom_edge_link(color = "grey50") +
  geom_node_point(aes(color = name %in% hub_genes), size = 7) +
  geom_node_text(aes(label = name), size = 3.5, repel = TRUE) +
  scale_color_manual(values = c("TRUE" = "#E41A1C", "FALSE" = "#4393C3"),
                     labels = c("Hub DERBG", "miRNA")) +
  theme_void() +
  labs(title = "DEmiRNA Network", color = NULL)

ggsave(file.path(FIG_CERNA, "fig6B_DEmiRNA_network.png"),
       p_mir, width = 9, height = 8, dpi = 300)

# =============================================================================
# 5) SAVE
# =============================================================================
write.csv(data.frame(miRNA = common_mirnas),
          file.path(RES_TABLES, "common_miRNAs.csv"), row.names = FALSE)
write.csv(edges_all,
          file.path(RES_TABLES, "ceRNA_edges.csv"), row.names = FALSE)
saveRDS(g_cerna, file.path(DATA_PROC, "cerna_graph.rds"))

message("\nceRNA network analysis complete.")
message("  Network: ", vcount(g_cerna), " nodes, ", ecount(g_cerna), " edges")
message("  NOTE: For Cytoscape-style layout, export ceRNA_edges.csv to Cytoscape.")

# =============================================================================
# 07_ppi_network.R
# Protein-Protein Interaction (PPI) network construction via STRINGdb
#
# Paper: 118 interactions among 82 DERBG nodes (Fig. 3A)
# Top 10 by MCC (Cytoscape CytoHubba): RDH8, RGR, CNGA1, ROM1, SAG,
#   RHO, PAX6, RLBP1, CNGB1, RDH12 (Fig. 3B)
# =============================================================================

source("scripts/00_setup.R")
library(STRINGdb)
library(igraph)
library(ggraph)

# --- Load DERBGs -------------------------------------------------------------
derbg_df <- read.csv(file.path(RES_TABLES, "DERBGs.csv"))
derbgs   <- derbg_df$gene

# =============================================================================
# 1) QUERY STRING DATABASE
#    Species: 9606 (Homo sapiens)
#    Score threshold: 400 (medium confidence), consistent with typical settings
# =============================================================================
string_db <- STRINGdb$new(
  version        = "11.5",
  species        = 9606,
  score_threshold = 400,
  network_type   = "full",
  input_directory = DATA_EXT
)

# Map gene symbols to STRING IDs
genes_mapped <- string_db$map(
  data.frame(gene = derbgs, stringsAsFactors = FALSE),
  "gene",
  removeUnmappedRows = TRUE
)
message("Genes mapped to STRING: ", nrow(genes_mapped), " / ", length(derbgs))

# Get interaction network
interactions <- string_db$get_interactions(genes_mapped$STRING_id)
message("Interactions retrieved: ", nrow(interactions))
# Expected: ~118 interactions, 82 nodes

# Filter to include only genes in our DERBG set
interactions_filt <- interactions %>%
  filter(from %in% genes_mapped$STRING_id,
         to   %in% genes_mapped$STRING_id)

# Translate STRING IDs back to gene symbols
id_to_gene <- setNames(genes_mapped$gene, genes_mapped$STRING_id)
interactions_filt$gene_from <- id_to_gene[interactions_filt$from]
interactions_filt$gene_to   <- id_to_gene[interactions_filt$to]
interactions_filt <- interactions_filt %>%
  filter(!is.na(gene_from), !is.na(gene_to))

message("Filtered edges: ", nrow(interactions_filt))

# Guard: PPI network requires at least one interaction
if (nrow(interactions_filt) == 0) {
  message("No interactions found — PPI network requires ≥ 2 connected genes.")
  message("Saving empty result files and skipping network visualisation.")
  write.csv(interactions_filt,
            file.path(RES_TABLES, "PPI_interactions.csv"), row.names = FALSE)
  write.csv(data.frame(gene = character(0), MCC = numeric(0)),
            file.path(RES_TABLES, "PPI_MCC_scores.csv"), row.names = FALSE)
  saveRDS(NULL, file.path(DATA_PROC, "ppi_graph.rds"))
  message("\nPPI network analysis complete (skipped — no interactions).")
  message("  Re-run after obtaining more DERBGs (scripts 03 → 05).")
} else {

# =============================================================================
# 2) BUILD igraph OBJECT
# =============================================================================
g <- graph_from_data_frame(
  interactions_filt[, c("gene_from", "gene_to", "combined_score")],
  directed = FALSE
)
# Use igraph::simplify explicitly — clusterProfiler also exports simplify()
g <- igraph::simplify(g)

message("PPI network: ", vcount(g), " nodes, ", ecount(g), " edges")

# =============================================================================
# 3) MCC (MAXIMUM CLIQUE CENTRALITY) — Proxy via clique-based ranking
#    Note: True MCC requires Cytoscape/CytoHubba; here we approximate using
#    igraph's clique centrality = sum of clique sizes containing each node.
#    For exact MCC results, use CytoHubba in Cytoscape.
# =============================================================================
compute_mcc <- function(g) {
  cliques   <- igraph::cliques(g, min = 2)
  mcc_score <- setNames(rep(0, vcount(g)), V(g)$name)
  for (cl in cliques) {
    n  <- length(cl)
    score <- factorial(n)
    for (v in names(cl)) mcc_score[v] <- mcc_score[v] + score
  }
  sort(mcc_score, decreasing = TRUE)
}

message("Computing MCC scores ...")
mcc_scores <- compute_mcc(g)
top10_mcc  <- names(head(mcc_scores, 10))
message("Top 10 genes by MCC:")
print(top10_mcc)
# Expected: RDH8, RGR, CNGA1, ROM1, SAG, RHO, PAX6, RLBP1, CNGB1, RDH12

# =============================================================================
# 4) VISUALISE PPI NETWORK — Fig. 3A
# =============================================================================
# Node attributes
V(g)$mcc    <- mcc_scores[V(g)$name]
V(g)$top10  <- V(g)$name %in% top10_mcc
V(g)$degree <- degree(g)

p_ppi <- ggraph(g, layout = "fr") +
  geom_edge_link(aes(alpha = combined_score), color = "grey60", linewidth = 0.4) +
  geom_node_point(aes(size = degree, color = top10)) +
  geom_node_text(aes(label = ifelse(top10, name, "")),
                 size = 3, repel = TRUE) +
  scale_color_manual(values = c("FALSE" = "#F0A58F", "TRUE" = "#E41A1C"),
                     labels = c("Other DERBG", "Top 10 MCC")) +
  scale_size_continuous(range = c(2, 8)) +
  theme_void(base_size = 12) +
  labs(title = "PPI Network — DERBGs",
       subtitle = paste0(vcount(g), " nodes, ", ecount(g), " edges"),
       color = NULL, size = "Degree") +
  theme(legend.position = "right")

ggsave(file.path(FIG_PPI, "fig3A_PPI_network.png"),
       p_ppi, width = 12, height = 10, dpi = 300)
message("PPI network plot saved.")

# =============================================================================
# 5) TOP 10 SUBNETWORK — Fig. 3B
# =============================================================================
g_top10 <- induced_subgraph(g, vids = V(g)[V(g)$name %in% top10_mcc])

p_top10 <- ggraph(g_top10, layout = "circle") +
  geom_edge_link(color = "grey50", linewidth = 0.8) +
  geom_node_point(aes(size = degree(g_top10)), color = "#E41A1C") +
  geom_node_text(aes(label = name), size = 4, fontface = "bold") +
  theme_void(base_size = 12) +
  labs(title = "Top 10 Hub DERBGs by MCC", size = "Degree") +
  theme(legend.position = "right")

ggsave(file.path(FIG_PPI, "fig3B_top10_MCC.png"),
       p_top10, width = 8, height = 8, dpi = 300)
message("Top 10 MCC subnetwork saved.")

# =============================================================================
# 6) SAVE RESULTS
# =============================================================================
write.csv(interactions_filt,
          file.path(RES_TABLES, "PPI_interactions.csv"), row.names = FALSE)
write.csv(data.frame(gene = names(mcc_scores), MCC = mcc_scores),
          file.path(RES_TABLES, "PPI_MCC_scores.csv"), row.names = FALSE)
saveRDS(g, file.path(DATA_PROC, "ppi_graph.rds"))

message("\nPPI network analysis complete.")
message("  NOTE: For exact MCC, import PPI_interactions.csv into Cytoscape")
message("        and run CytoHubba with the MCC algorithm.")

} # end if (nrow(interactions_filt) > 0)

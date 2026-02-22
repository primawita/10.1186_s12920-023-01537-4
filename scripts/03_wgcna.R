# =============================================================================
# 03_wgcna.R
# Weighted Gene Co-expression Network Analysis (WGCNA)
#
# Paper parameters:
#   - Soft-threshold power β = 12  (scale-free R² = 0.85)
#   - Adjacency: signed, s_ij = |cor(xi, xj)| * a_ij = s_ij^β
#   - TOM dissimilarity → hierarchical clustering
#   - Dynamic tree cut, minModuleSize = 25
#   - Module of interest: MEgreen (Cor = 0.54 with RB, p = 1.6e-26)
#   - 332 genes from MEgreen module taken forward
# =============================================================================

source("scripts/00_setup.R")
library(WGCNA)
options(stringsAsFactors = FALSE)

# IMPORTANT: mclapply-based parallelism crashes inside RStudio on macOS.
# Disable WGCNA threads to run single-threaded (stable on all platforms).
disableWGCNAThreads()

# Pin WGCNA::cor so tidyverse/ggplot2 don't mask it with stats::cor.
# WGCNA internally calls cor(weights.x=, cosine=) which stats::cor doesn't accept.
cor <- WGCNA::cor

# --- Load preprocessed data --------------------------------------------------
expr_bc   <- readRDS(file.path(DATA_PROC, "expr_merged_bc.rds"))
group_all <- readRDS(file.path(DATA_PROC, "group_all.rds"))

# WGCNA requires samples as rows
datExpr <- t(expr_bc)

# =============================================================================
# 1) SAMPLE OUTLIER DETECTION
#    Hierarchical clustering on samples — Fig. 1A in paper
# =============================================================================
sampleTree <- hclust(dist(datExpr), method = "average")

png(file.path(FIG_WGCNA, "fig1A_sample_dendrogram.png"),
    width = 2000, height = 1000, res = 150)
par(cex = 0.6, mar = c(0, 4, 2, 0))
plot(sampleTree, main = "Sample clustering to detect outliers",
     sub = "", xlab = "", cex.lab = 1.5, cex.axis = 1.5, cex.main = 2)
# Add trait bar (RB = 1, Normal = 0)
trait_colors <- ifelse(group_all == "RB", "red", "blue")
plotColorUnderTree(sampleTree, colors = trait_colors)
legend("topright", legend = c("RB", "Normal"),
       fill = c("red", "blue"), cex = 0.8)
dev.off()

message("Sample dendrogram saved. Check for outliers before proceeding.")

# =============================================================================
# 2) SOFT-THRESHOLD SELECTION — Fig. 1B in paper
#    Paper used β = 12, R² = 0.85
# =============================================================================
powers <- c(1:10, seq(12, 20, 2))
sft    <- pickSoftThreshold(datExpr, powerVector = powers,
                            verbose = 5, networkType = "signed")

png(file.path(FIG_WGCNA, "fig1B_soft_threshold.png"),
    width = 1800, height = 900, res = 150)
par(mfrow = c(1, 2))
cex1 <- 0.9
plot(sft$fitIndices[, 1],
     -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     xlab = "Soft Threshold (power)",
     ylab = "Scale Free Topology Model Fit (signed R²)",
     type = "n",
     main = "Scale independence")
text(sft$fitIndices[, 1],
     -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     labels = powers, cex = cex1, col = "red")
abline(h = PARAMS$wgcna_r2, col = "red", lty = 2)

plot(sft$fitIndices[, 1], sft$fitIndices[, 5],
     xlab = "Soft Threshold (power)", ylab = "Mean Connectivity",
     type = "n", main = "Mean connectivity")
text(sft$fitIndices[, 1], sft$fitIndices[, 5],
     labels = powers, cex = cex1, col = "red")
dev.off()

# Use power from paper (β = 12)
softPower <- PARAMS$wgcna_power
message("Using soft-threshold power = ", softPower)

# =============================================================================
# 3) NETWORK CONSTRUCTION AND MODULE DETECTION — Fig. 1C, D in paper
#    One-step blockwiseModules (handles large gene sets efficiently)
# =============================================================================
message("Building WGCNA network ... (this may take 5-20 minutes)")
net <- blockwiseModules(
  datExpr,
  power             = softPower,
  networkType       = "signed",
  TOMType           = "signed",
  minModuleSize     = PARAMS$wgcna_minmod,
  reassignThreshold = 0,
  mergeCutHeight    = 0.25,
  numericLabels     = TRUE,
  pamRespectsDendro = FALSE,
  saveTOMs          = FALSE,
  verbose           = 3
)

moduleColors <- labels2colors(net$colors)
message("Modules found: ", length(unique(moduleColors)))
print(table(moduleColors))

# Cluster dendrogram — Fig. 1C
png(file.path(FIG_WGCNA, "fig1C_cluster_dendrogram.png"),
    width = 2400, height = 1200, res = 150)
plotDendroAndColors(
  net$dendrograms[[1]],
  moduleColors[net$blockGenes[[1]]],
  "Module colors",
  dendroLabels = FALSE,
  hang         = 0.03,
  addGuide     = TRUE,
  guideHang    = 0.05,
  main         = "Cluster Dendrogram"
)
dev.off()

# =============================================================================
# 4) MODULE-TRAIT CORRELATION — Fig. 1D, E in paper
#    Trait: binary (RB = 1, Normal = 0)
# =============================================================================
trait_df <- data.frame(
  control = as.numeric(group_all == "Normal"),
  RB      = as.numeric(group_all == "RB"),
  row.names = rownames(datExpr)
)

MEs          <- orderMEs(moduleEigengenes(datExpr, moduleColors)$eigengenes)
moduleTraitCor  <- cor(MEs, trait_df, use = "p")
moduleTraitPval <- corPvalueStudent(moduleTraitCor, nrow(datExpr))

# Eigengene dendrogram and heatmap — Fig. 1D
png(file.path(FIG_WGCNA, "fig1D_eigengene_heatmap.png"),
    width = 1600, height = 1200, res = 150)
plotEigengeneNetworks(MEs, "", marHeatmap = c(3, 4, 2, 2),
                      plotDendrograms = TRUE, xLabelsAngle = 90)
dev.off()

# Module-trait relationship heatmap — Fig. 1E
textMatrix <- paste(signif(moduleTraitCor, 2), "\n(",
                    signif(moduleTraitPval, 1), ")", sep = "")
dim(textMatrix) <- dim(moduleTraitCor)

png(file.path(FIG_WGCNA, "fig1E_module_trait_heatmap.png"),
    width = 800, height = 1400, res = 150)
par(mar = c(6, 8.5, 3, 3))
labeledHeatmap(
  Matrix       = moduleTraitCor,
  xLabels      = names(trait_df),
  yLabels      = names(MEs),
  ySymbols     = names(MEs),
  textMatrix   = textMatrix,
  colors       = blueWhiteRed(50),
  main         = "Module-trait relationships",
  cex.text     = 0.5, cex.lab = 0.5, setStdMargins = FALSE
)
dev.off()

# =============================================================================
# 5) IDENTIFY MODULE OF INTEREST
#    Paper: MEgreen has highest correlation with RB (Cor = 0.54, p = 1.6e-26)
#    Automatically pick the module most positively correlated with RB.
# =============================================================================
rb_cor <- moduleTraitCor[, "RB"]
rb_p   <- moduleTraitPval[, "RB"]
top_module <- names(which.max(rb_cor))
message("Module most correlated with RB: ", top_module,
        "  Cor = ", round(rb_cor[top_module], 3),
        "  p = ", signif(rb_p[top_module], 3))
# Expected: MEgreen, Cor ≈ 0.54, p ≈ 1.6e-26

# Scatter plot of module membership vs gene significance — Fig. 1F
module_name <- sub("ME", "", top_module)
mm  <- cor(datExpr, MEs[, top_module], use = "p")
gs  <- cor(datExpr, trait_df$RB, use = "p")
in_module <- moduleColors == module_name

png(file.path(FIG_WGCNA, "fig1F_MM_vs_GS.png"),
    width = 1200, height = 1000, res = 150)
verboseScatterplot(
  abs(mm[in_module, 1]),
  abs(gs[in_module, 1]),
  xlab = paste("Module Membership in", module_name, "module"),
  ylab = "Gene significance for RB",
  main = paste("Module membership vs. gene significance\ncor =",
               signif(cor(abs(mm[in_module,1]), abs(gs[in_module,1])), 3),
               " p =", signif(
                 corPvalueStudent(
                   cor(abs(mm[in_module,1]), abs(gs[in_module,1])),
                   sum(in_module)), 3))
)
dev.off()

# =============================================================================
# 6) EXTRACT MODULE GENES
#    Paper: 332 genes from the MEgreen module
# =============================================================================
# datExpr is samples-as-rows, genes-as-columns → gene names = colnames(datExpr)
# Use colnames(datExpr) directly; names(moduleColors) may be NULL in some WGCNA versions.
module_genes <- colnames(datExpr)[in_module]
message("Genes in ", module_name, " module: ", length(module_genes))
# Expected: ~332

# Save
write.csv(data.frame(gene = module_genes),
          file.path(DATA_PROC, "wgcna_module_genes.csv"), row.names = FALSE)
saveRDS(net,          file.path(DATA_PROC, "wgcna_net.rds"))
saveRDS(moduleColors, file.path(DATA_PROC, "wgcna_module_colors.rds"))
saveRDS(MEs,          file.path(DATA_PROC, "wgcna_MEs.rds"))

message("\nWGCNA complete. Module genes saved to data/processed/wgcna_module_genes.csv")

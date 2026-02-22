# =============================================================================
# 08_hub_screening.R
# Identification and validation of Hub DERBGs
#
# Methods:
#   1) Random Forest (RandomForest v4.7-1) — importance ranking
#      Top 10: PDE8B, FBXO32, ESRRB, RDH8, TAOK3, SPRY2, MCUR1, CASZ1, CABP4, SIK2
#   2) LASSO regression (glmnet v4.1-1) — lambda.min = 0.06493903
#      Selected 3 genes: PDE8B, ESRRB, SPRY2
#   3) Intersection → Hub DERBGs: PDE8B, ESRRB, SPRY2
#   4) ROC curve (pROC v1.17.0.1)
#   5) Expression level validation (boxplots, Fig. 4J)
# =============================================================================

source("scripts/00_setup.R")
library(randomForest)
library(glmnet)
library(pROC)
library(VennDiagram)

set.seed(42)   # for reproducibility

# --- Load data ---------------------------------------------------------------
expr_bc   <- readRDS(file.path(DATA_PROC, "expr_merged_bc.rds"))
group_all <- readRDS(file.path(DATA_PROC, "group_all.rds"))
derbg_df  <- read.csv(file.path(RES_TABLES, "DERBGs.csv"))
derbgs    <- derbg_df$gene

# Subset expression matrix to DERBGs only; samples as rows
# drop=FALSE preserves matrix shape when subsetting a single gene (avoids 1×45 flip)
valid_derbgs <- derbgs[derbgs %in% rownames(expr_bc)]
if (length(valid_derbgs) == 0) {
  stop("No DERBGs found in expression matrix. Re-run scripts 03 → 05.")
}
X <- t(expr_bc[valid_derbgs, , drop = FALSE])
y <- as.factor(group_all)

message("Feature matrix: ", nrow(X), " samples x ", ncol(X), " genes")

# =============================================================================
# 1) RANDOM FOREST — Fig. 4A, B
# =============================================================================
message("Training Random Forest ...")
rf_fit <- randomForest(
  x         = X,
  y         = y,
  ntree     = 500,
  importance = TRUE
)

# Importance plot — Fig. 4A
imp_df <- as.data.frame(importance(rf_fit)) %>%
  tibble::rownames_to_column("gene") %>%
  arrange(desc(MeanDecreaseGini))

top10_rf <- head(imp_df$gene, 10)
message("Top 10 RF genes: ", paste(top10_rf, collapse = ", "))
# Expected: PDE8B, FBXO32, ESRRB, RDH8, TAOK3, SPRY2, MCUR1, CASZ1, CABP4, SIK2

p_imp <- ggplot(head(imp_df, 30),
                aes(x = MeanDecreaseGini, y = reorder(gene, MeanDecreaseGini))) +
  geom_point(size = 2.5, color = "#377EB8") +
  theme_classic(base_size = 12) +
  labs(title = "Random Forest — Gene Importance",
       x = "Mean Decrease Gini", y = NULL)

ggsave(file.path(FIG_HUB, "fig4A_RF_importance.png"),
       p_imp, width = 7, height = 8, dpi = 300)

# RF error plot — Fig. 4B
err_df <- data.frame(
  trees = 1:rf_fit$ntree,
  OOB   = rf_fit$err.rate[, "OOB"],
  Normal = rf_fit$err.rate[, "Normal"],
  RB    = rf_fit$err.rate[, "RB"]
) %>% pivot_longer(-trees, names_to = "type", values_to = "error")

p_err <- ggplot(err_df, aes(x = trees, y = error, color = type)) +
  geom_line() +
  scale_color_manual(values = c(OOB = "black", Normal = "#377EB8", RB = "#E41A1C")) +
  theme_classic(base_size = 12) +
  labs(title = "Random Forest — Error Rate", x = "Trees", y = "Error", color = NULL)

ggsave(file.path(FIG_HUB, "fig4B_RF_error.png"),
       p_err, width = 7, height = 5, dpi = 300)

# --- RF ROC & Confusion Matrix (on training data; paper uses full merged set) ----
rf_pred_prob <- predict(rf_fit, X, type = "prob")[, "RB"]
rf_pred_cls  <- predict(rf_fit, X)

roc_rf  <- roc(y, rf_pred_prob, levels = c("Normal", "RB"), direction = "<", quiet = TRUE)
auc_rf  <- round(auc(roc_rf), 2)
message("RF AUC: ", auc_rf)  # Expected: 0.86

png(file.path(FIG_HUB, "fig4I_RF_ROC.png"), width = 800, height = 800, res = 150)
plot(roc_rf, col = "#E41A1C", lwd = 2,
     main = paste0("RF ROC curve\nAUC = ", auc_rf))
dev.off()

# Confusion matrix — Fig. 4H
conf_rf <- table(True = y, Predicted = rf_pred_cls)
message("RF Confusion Matrix:")
print(conf_rf)

conf_rf_df <- as.data.frame(conf_rf)
p_conf_rf <- ggplot(conf_rf_df, aes(Predicted, True, fill = Freq)) +
  geom_tile(color = "white") +
  geom_text(aes(label = Freq), size = 8, fontface = "bold") +
  scale_fill_gradient(low = "white", high = "#2166AC") +
  theme_minimal(base_size = 13) +
  labs(title = "Random Forest — Confusion Matrix",
       x = "Predicted", y = "True Classification", fill = "Count")

ggsave(file.path(FIG_HUB, "fig4H_RF_confusion.png"),
       p_conf_rf, width = 5, height = 4, dpi = 300)

# =============================================================================
# 2) LASSO REGRESSION — Fig. 4C, D
#    glmnet requires ≥ 2 columns; skip and fall back when only 1 DERBG available
# =============================================================================
X_mat <- as.matrix(X)
y_bin <- as.numeric(y == "RB")   # binary response

if (ncol(X_mat) < 2) {
  message("LASSO skipped: glmnet requires ≥ 2 features (only ", ncol(X_mat), " available).")
  message("Using all available DERBG(s) as LASSO fallback.")
  lasso_genes <- colnames(X_mat)
  cv_lasso    <- NULL
} else {
  message("Running LASSO ...")

  # Cross-validated LASSO
  cv_lasso <- cv.glmnet(X_mat, y_bin,
                        family  = "binomial",
                        alpha   = 1,
                        nfolds  = 10)

  # Use lambda.min (paper: 0.06493903) — if cross-validation gives different value,
  # paper's lambda takes precedence for exact reproduction.
  lambda_use <- PARAMS$lasso_lambda
  if (abs(cv_lasso$lambda.min - lambda_use) > 0.01) {
    message("Note: CV lambda.min = ", round(cv_lasso$lambda.min, 5),
            " differs from paper's ", lambda_use,
            ". Using cv lambda.min.")
    lambda_use <- cv_lasso$lambda.min
  }
  message("LASSO lambda used: ", round(lambda_use, 5))

  # Lambda plot — Fig. 4C
  png(file.path(FIG_HUB, "fig4C_LASSO_lambda.png"), width = 900, height = 700, res = 150)
  plot(cv_lasso, main = "LASSO — Cross-validation (Binomial Deviance)")
  abline(v = log(lambda_use), col = "blue", lty = 2)
  dev.off()

  # Coefficient path — Fig. 4D
  lasso_fit <- glmnet(X_mat, y_bin, family = "binomial", alpha = 1)
  png(file.path(FIG_HUB, "fig4D_LASSO_coef_path.png"), width = 900, height = 700, res = 150)
  plot(lasso_fit, xvar = "lambda", label = TRUE, main = "LASSO — Coefficient Path")
  abline(v = log(lambda_use), col = "blue", lty = 2)
  dev.off()

  # Extract non-zero coefficients at lambda_use
  coef_lasso  <- coef(cv_lasso, s = lambda_use)
  lasso_genes <- rownames(coef_lasso)[which(abs(as.vector(coef_lasso)) > 0)]
  lasso_genes <- lasso_genes[lasso_genes != "(Intercept)"]
  message("LASSO selected genes: ", paste(lasso_genes, collapse = ", "))
  # Expected: PDE8B, ESRRB, SPRY2

  # --- LASSO ROC & Confusion Matrix ---
  lasso_prob <- predict(cv_lasso, X_mat, s = lambda_use, type = "response")[, 1]
  lasso_cls  <- factor(ifelse(lasso_prob > 0.5, "RB", "Normal"),
                       levels = c("Normal", "RB"))

  roc_lasso <- roc(y, lasso_prob, levels = c("Normal", "RB"), direction = "<", quiet = TRUE)
  auc_lasso <- round(auc(roc_lasso), 2)
  message("LASSO AUC: ", auc_lasso)  # Expected: 1.0

  png(file.path(FIG_HUB, "fig4G_LASSO_ROC.png"), width = 800, height = 800, res = 150)
  plot(roc_lasso, col = "#E41A1C", lwd = 2,
       main = paste0("LASSO ROC curve\nAUC = ", auc_lasso))
  dev.off()

  conf_lasso <- table(True = y, Predicted = lasso_cls)
  message("LASSO Confusion Matrix:")
  print(conf_lasso)

  conf_lasso_df <- as.data.frame(conf_lasso)
  p_conf_lasso <- ggplot(conf_lasso_df, aes(Predicted, True, fill = Freq)) +
    geom_tile(color = "white") +
    geom_text(aes(label = Freq), size = 8, fontface = "bold") +
    scale_fill_gradient(low = "white", high = "#2166AC") +
    theme_minimal(base_size = 13) +
    labs(title = "LASSO — Confusion Matrix",
         x = "Predicted", y = "True Classification", fill = "Count")

  ggsave(file.path(FIG_HUB, "fig4F_LASSO_confusion.png"),
         p_conf_lasso, width = 5, height = 4, dpi = 300)
} # end LASSO block

# =============================================================================
# 3) VENN INTERSECTION — Fig. 4E
#    Hub DERBGs = RF top10 ∩ LASSO genes
# =============================================================================
hub_genes <- intersect(top10_rf, lasso_genes)
message("Hub DERBGs (intersection): ", paste(hub_genes, collapse = ", "))
# Expected: PDE8B, ESRRB, SPRY2

venn_hub <- venn.diagram(
  x              = list("Lasso-logistic" = lasso_genes, "RandomForest" = top10_rf),
  category.names = c("Lasso-logistic", "RandomForest"),
  filename       = NULL,
  fill           = c("#E41A1C", "#4DAF4A"),
  alpha          = 0.5,
  cex            = 2, cat.cex = 1.3,
  main           = "Hub DERBGs: LASSO ∩ Random Forest"
)

png(file.path(FIG_HUB, "fig4E_venn_hub.png"), width = 1000, height = 800, res = 150)
grid::grid.draw(venn_hub)
dev.off()

# =============================================================================
# 4) EXPRESSION LEVEL VALIDATION — Fig. 4J (boxplots for hub genes)
# =============================================================================
if (length(hub_genes) == 0) {
  message("No hub genes — expression boxplot skipped.")
} else {
  hub_expr <- as.data.frame(t(expr_bc[hub_genes, , drop = FALSE])) %>%
    mutate(Group = as.character(group_all)) %>%
    pivot_longer(-Group, names_to = "gene", values_to = "expr")

  p_box <- ggplot(hub_expr, aes(x = Group, y = expr, fill = Group)) +
    geom_boxplot(outlier.size = 0.8, width = 0.6) +
    facet_wrap(~gene, scales = "free_y") +
    ggpubr::stat_compare_means(method = "t.test", label = "p.signif",
                                comparisons = list(c("Normal", "RB"))) +
    scale_fill_manual(values = c(Normal = "#F08080", RB = "#87CEEB")) +
    theme_classic(base_size = 12) +
    labs(title = "Hub DERBG Expression: RB vs Normal",
         x = NULL, y = "Expression", fill = "Group")

  ggsave(file.path(FIG_HUB, "fig4J_hub_expression_boxplot.png"),
         p_box, width = 10, height = 5, dpi = 300)
  message("Hub DERBG expression boxplots saved.")
}

# =============================================================================
# 5) SAVE RESULTS
# =============================================================================
write.csv(imp_df,
          file.path(RES_TABLES, "RF_importance.csv"), row.names = FALSE)
write.csv(data.frame(gene = lasso_genes),
          file.path(RES_TABLES, "LASSO_selected_genes.csv"), row.names = FALSE)
write.csv(data.frame(gene = hub_genes),
          file.path(RES_TABLES, "Hub_DERBGs.csv"), row.names = FALSE)

saveRDS(rf_fit,   file.path(DATA_PROC, "rf_fit.rds"))
saveRDS(cv_lasso, file.path(DATA_PROC, "cv_lasso.rds"))
saveRDS(hub_genes, file.path(DATA_PROC, "hub_genes.rds"))

message("\nHub screening complete.")
message("  Hub DERBGs: ", paste(hub_genes, collapse = ", "))

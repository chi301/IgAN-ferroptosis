# ============================================================
# step3_validation.R —— 第3步：关键基因的诊断性能与表达验证
# ------------------------------------------------------------
# 输入：04_results/step2_ml/key_genes_intersection.csv
#       02_raw_data/ GSE37460、GSE104948（训练集）、GSE93798（验证集）
# 输出（04_results/step3_validation/）：
#   ROC_results.csv、Wilcoxon_results.csv、validated_key_genes.csv
#   Figure4A/B ROC、Figure4C/D 表达箱线图
# ============================================================

# ---- 0. 环境设置 ----
if (!exists("PROJECT_DIR")) {
  PROJECT_DIR <- normalizePath(getwd(), winslash = "/")
  cat("PROJECT_DIR 未预设，自动设为当前目录：", PROJECT_DIR, "\n")
}
in_dir    <- file.path(PROJECT_DIR, "02_raw_data")
out_dir   <- file.path(PROJECT_DIR, "04_results", "step3_validation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

source(file.path(PROJECT_DIR, "03_code", "00_history_utils.R"))
record_session_info("step3_validation")

suppressPackageStartupMessages({
  library(pROC)
  library(ggplot2)
})

# ---- 1. 读取关键基因 ----
key_df <- read.csv(resolve_input("step2_ml/key_genes_intersection.csv"))
genes  <- key_df$Symbol
cat("Key genes for validation:", paste(genes, collapse = ", "), "\n")

# ---- 2. 读取三个数据集 ----
load_set <- function(prefix) {
  expr <- read.csv(gzfile(file.path(in_dir, paste0(prefix, "_expr.csv.gz"))), check.names = FALSE)
  grp  <- read.csv(file.path(in_dir, paste0(prefix, "_group.csv")), stringsAsFactors = FALSE)
  rownames(expr) <- make.unique(expr$Symbol)
  list(expr = expr, grp = grp)
}
sets <- list(
  GSE37460  = list(obj = load_set("GSE37460"),  role = "Training1"),
  GSE104948 = list(obj = load_set("GSE104948"), role = "Training2"),
  GSE93798  = list(obj = load_set("GSE93798"),  role = "Validation")
)

# ---- 3. 每个数据集/基因：ROC + Wilcoxon ----
roc_rows <- list(); wil_rows <- list(); plot_roc <- list(); plot_expr <- list()

for (tag in names(sets)) {
  obj  <- sets[[tag]]$obj
  role <- sets[[tag]]$role
  grp  <- obj$grp
  group <- factor(grp$Group, levels = c("Control", "IgAN"))
  for (gene in genes) {
    x <- as.numeric(obj$expr[gene, grp$GSM])

    roc_obj <- pROC::roc(response = group, predictor = x,
                         levels = c("Control", "IgAN"), direction = "auto", quiet = TRUE)
    auc_val <- as.numeric(pROC::auc(roc_obj))
    ci <- as.numeric(pROC::ci.auc(roc_obj))
    roc_rows[[length(roc_rows) + 1]] <- data.frame(
      Dataset = tag, Role = role, Gene = gene,
      AUC = auc_val, CI_low = ci[1], CI_high = ci[3],
      Direction = as.character(roc_obj$direction),
      AUC_gt_0.7 = auc_val > 0.7
    )
    plot_roc[[paste(tag, gene)]] <- data.frame(
      Dataset = tag, Role = role, Gene = gene,
      FPR = 1 - roc_obj$specificities, TPR = roc_obj$sensitivities,
      AUC = auc_val, CI_low = ci[1], CI_high = ci[3]
    )

    ig <- x[group == "IgAN"]; ct <- x[group == "Control"]
    wt <- wilcox.test(ig, ct, exact = FALSE)
    mean_diff <- mean(ig) - mean(ct)
    wil_rows[[length(wil_rows) + 1]] <- data.frame(
      Dataset = tag, Role = role, Gene = gene,
      Mean_Control = mean(ct), Mean_IgAN = mean(ig),
      Median_Control = median(ct), Median_IgAN = median(ig),
      log2FC_mean = mean_diff, P_value = wt$p.value,
      Significant_P0.05 = wt$p.value < 0.05,
      Trend = ifelse(mean_diff > 0, "Up in IgAN", "Down in IgAN")
    )
    plot_expr[[paste(tag, gene)]] <- data.frame(
      Dataset = tag, Role = role, Gene = gene,
      Group = group, Expression = x, P_value = wt$p.value
    )
  }
}

roc_df <- do.call(rbind, roc_rows)
wil_df <- do.call(rbind, wil_rows)
write.csv(roc_df, file.path(out_dir, "ROC_results.csv"), row.names = FALSE)
write.csv(wil_df, file.path(out_dir, "Wilcoxon_results.csv"), row.names = FALSE)
print(roc_df, digits = 3)
print(wil_df, digits = 3)

# ---- 4. 综合判断 ----
valid_rows <- list()
for (gene in genes) {
  r <- roc_df[roc_df$Gene == gene, ]
  w <- wil_df[wil_df$Gene == gene, ]
  r <- r[match(names(sets), r$Dataset), ]
  w <- w[match(names(sets), w$Dataset), ]
  valid_rows[[gene]] <- data.frame(
    Gene = gene,
    AUC_Training1_GSE37460 = r$AUC[1], AUC_Training2_GSE104948 = r$AUC[2], AUC_Validation_GSE93798 = r$AUC[3],
    P_Training1_GSE37460 = w$P_value[1], P_Training2_GSE104948 = w$P_value[2], P_Validation_GSE93798 = w$P_value[3],
    Trend_Training1 = w$Trend[1], Trend_Training2 = w$Trend[2], Trend_Validation = w$Trend[3],
    All_AUC_gt_0.7 = all(r$AUC > 0.7),
    All_P_lt_0.05 = all(w$P_value < 0.05),
    Trend_consistent = length(unique(w$Trend)) == 1,
    Validated = all(r$AUC > 0.7) && all(w$P_value < 0.05) && length(unique(w$Trend)) == 1
  )
}
valid_df <- do.call(rbind, valid_rows)
write.csv(valid_df, file.path(out_dir, "validated_key_genes.csv"), row.names = FALSE)
print(valid_df, digits = 3)
valid_genes <- valid_df$Gene[valid_df$Validated]
cat("Validated key genes:", paste(valid_genes, collapse = ", "), "\n")

# ---- 5. Figure 4A/B ROC ----
plot_roc_fun <- function(dat, title) {
  ann <- unique(dat[, c("Dataset", "Gene", "AUC", "CI_low", "CI_high")])
  ann$label <- sprintf("AUC = %.3f (95%% CI %.3f-%.3f)", ann$AUC, ann$CI_low, ann$CI_high)
  ggplot(dat, aes(x = FPR, y = TPR)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
    geom_line(colour = "#E64B35", linewidth = 0.9) +
    geom_text(data = ann, aes(x = 0.58, y = 0.15, label = label), size = 3, colour = "#E64B35", inherit.aes = FALSE) +
    facet_wrap(~ Dataset + Gene, ncol = 2) +
    labs(title = title, x = "1 - Specificity", y = "Sensitivity") +
    theme_bw(base_size = 11) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5),
          strip.background = element_rect(fill = "grey95"))
}

roc_train <- do.call(rbind, plot_roc[grepl("^GSE37460|^GSE104948", names(plot_roc))])
roc_valid <- do.call(rbind, plot_roc[grepl("^GSE93798", names(plot_roc))])
p4A <- plot_roc_fun(roc_train, "ROC curves of key genes in training sets")
p4B <- plot_roc_fun(roc_valid, "ROC curves of key genes in validation set (GSE93798)")
ggsave(file.path(out_dir, "Figure4A_ROC_training.pdf"), p4A, width = 8, height = 6.5)
ggsave(file.path(out_dir, "Figure4A_ROC_training.png"), p4A, width = 8, height = 6.5, dpi = 300)
ggsave(file.path(out_dir, "Figure4B_ROC_validation.pdf"), p4B, width = 8, height = 4.2)
ggsave(file.path(out_dir, "Figure4B_ROC_validation.png"), p4B, width = 8, height = 4.2, dpi = 300)

# ---- 6. Figure 4C/D 表达箱线图 ----
plot_expr_fun <- function(dat, title) {
  ann <- unique(dat[, c("Dataset", "Gene", "P_value")])
  ann$label <- sprintf("P = %.2e", ann$P_value)
  ggplot(dat, aes(x = Group, y = Expression, fill = Group)) +
    geom_boxplot(width = 0.55, alpha = 0.65, outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 0.9, alpha = 0.55) +
    scale_fill_manual(values = c(Control = "#4DBBD5", IgAN = "#E64B35")) +
    facet_wrap(~ Dataset + Gene, ncol = 2, scales = "free_y") +
    geom_text(data = ann, aes(x = 1.5, y = max(dat$Expression), label = label),
              inherit.aes = FALSE, size = 3, vjust = 1) +
    labs(title = title, x = NULL, y = "Expression (log2)") +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5),
          legend.position = "bottom",
          strip.background = element_rect(fill = "grey95"))
}

expr_train <- do.call(rbind, plot_expr[grepl("^GSE37460|^GSE104948", names(plot_expr))])
expr_valid <- do.call(rbind, plot_expr[grepl("^GSE93798", names(plot_expr))])
p4C <- plot_expr_fun(expr_train, "Expression of key genes in training sets")
p4D <- plot_expr_fun(expr_valid, "Expression of key genes in validation set (GSE93798)")
ggsave(file.path(out_dir, "Figure4C_expression_training.pdf"), p4C, width = 8, height = 6.5)
ggsave(file.path(out_dir, "Figure4C_expression_training.png"), p4C, width = 8, height = 6.5, dpi = 300)
ggsave(file.path(out_dir, "Figure4D_expression_validation.pdf"), p4D, width = 8, height = 4.2)
ggsave(file.path(out_dir, "Figure4D_expression_validation.png"), p4D, width = 8, height = 4.2, dpi = 300)

record_history("step3_validation",
  sprintf("验证完成：关键基因=%s；验证成功=%s",
          paste(genes, collapse = ","),
          ifelse(length(valid_genes) > 0, paste(valid_genes, collapse = ","), "无")))
cat("DONE step3 ->", out_dir, "\n")
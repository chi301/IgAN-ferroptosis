# ============================================================
# step2_ml.R —— 第2步：机器学习筛选关键基因（RF / SVM-RFE / GLM + DALEX）
# ------------------------------------------------------------
# 输入：04_results/step1_wgcna/FAG_related_DEGs_6genes.csv（候选基因）
#       02_raw_data/ 两个训练集表达矩阵
# 输出（04_results/step2_ml/）：模型性能表、DALEX 残差/变量重要性、
#   key_genes_*.csv、Figure3A/B/C + Figure3 拼图
# ============================================================

# ---- 0. 环境设置 ----
if (!exists("PROJECT_DIR")) {
  PROJECT_DIR <- normalizePath(getwd(), winslash = "/")
  cat("PROJECT_DIR 未预设，自动设为当前目录：", PROJECT_DIR, "\n")
}
in_dir    <- file.path(PROJECT_DIR, "02_raw_data")
out_dir   <- file.path(PROJECT_DIR, "04_results", "step2_ml")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

source(file.path(PROJECT_DIR, "03_code", "00_history_utils.R"))
record_session_info("step2_ml")

suppressPackageStartupMessages({
  library(randomForest)
  library(e1071)
  library(mboost)
  library(DALEX)
  library(pROC)
  library(ggplot2)
  library(gridExtra)
})

set.seed(2024)

# ---- 1. 候选基因 ----
cand <- read.csv(resolve_input("step1_wgcna/FAG_related_DEGs_6genes.csv"))
genes <- cand$Symbol
cat("Candidate genes:", paste(genes, collapse = ", "), "\n")

# ---- 2. 工具函数 ----
load_train <- function(prefix) {
  expr <- read.csv(gzfile(file.path(in_dir, paste0(prefix, "_expr.csv.gz"))), check.names = FALSE)
  grp  <- read.csv(file.path(in_dir, paste0(prefix, "_group.csv")), stringsAsFactors = FALSE)
  rownames(expr) <- make.unique(expr$Symbol)
  df <- as.data.frame(t(expr[genes, grp$GSM, drop = FALSE]))
  df$Group <- factor(grp$Group, levels = c("Control", "IgAN"))
  df
}

make_folds <- function(y, k = 5, seed = 1) {
  set.seed(seed)
  folds <- integer(length(y))
  for (cl in unique(y)) {
    idx <- which(y == cl)
    folds[idx] <- sample(rep(seq_len(k), length.out = length(idx)))
  }
  folds
}

pred_prob <- function(model, newdata, type) {
  if (type == "RF") {
    p <- predict(model, newdata = newdata, type = "prob")
    return(as.numeric(p[, "IgAN"]))
  }
  if (type == "SVM") {
    p <- predict(model, newdata = newdata, probability = TRUE)
    return(as.numeric(attr(p, "probabilities")[, "IgAN"]))
  }
  if (type == "GLM") {
    return(as.numeric(predict(model, newdata = newdata, type = "response")))
  }
}

# ---- 3. SVM-RFE ----
svm_rfe_rank <- function(df, genes) {
  remaining <- genes
  rank_order <- character(0)
  while (length(remaining) > 1) {
    f <- as.formula(paste("Group ~", paste(remaining, collapse = " + ")))
    m <- svm(f, data = df, kernel = "linear", cost = 1, scale = TRUE)
    w <- as.numeric(t(m$coefs) %*% m$SV)
    names(w) <- remaining
    worst <- names(which.min(abs(w)))
    rank_order <- c(rank_order, worst)
    remaining <- setdiff(remaining, worst)
  }
  rev(c(rank_order, remaining))
}

svm_rfe_select <- function(df, genes, seed = 1) {
  ranked <- svm_rfe_rank(df, genes)
  k_fold <- min(5, min(table(df$Group)))
  folds <- make_folds(as.character(df$Group), k = k_fold, seed = seed)
  accs <- numeric(length(genes))
  for (k in seq_along(genes)) {
    use <- ranked[seq_len(k)]
    acc <- c()
    for (fold in seq_len(k_fold)) {
      tr <- df[folds != fold, , drop = FALSE]
      te <- df[folds == fold, , drop = FALSE]
      f <- as.formula(paste("Group ~", paste(use, collapse = " + ")))
      m <- tryCatch(svm(f, data = tr, kernel = "linear", cost = 1, probability = TRUE, scale = TRUE),
                    error = function(e) NULL)
      if (is.null(m)) next
      pr <- tryCatch(predict(m, newdata = te), error = function(e) NULL)
      if (is.null(pr)) next
      acc <- c(acc, mean(as.character(pr) == as.character(te$Group)))
    }
    accs[k] <- mean(acc, na.rm = TRUE)
  }
  best_k <- which.max(accs)
  list(ranked = ranked, k = best_k, genes = ranked[seq_len(best_k)],
       cv_accuracy = accs)
}

fit_svm <- function(df, genes_use) {
  svm(Group ~ ., data = df[, c(genes_use, "Group"), drop = FALSE],
      kernel = "linear", cost = 1, probability = TRUE, scale = TRUE)
}

# ---- 4. 指标计算 ----
calc_metrics <- function(y, p) {
  pred <- as.integer(p >= 0.5)
  tp <- sum(pred == 1 & y == 1); fn <- sum(pred == 0 & y == 1)
  tn <- sum(pred == 0 & y == 0); fp <- sum(pred == 1 & y == 0)
  sens <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
  spec <- if ((tn + fp) > 0) tn / (tn + fp) else NA_real_
  data.frame(
    RMSE = sqrt(mean((y - p)^2)), MAE = mean(abs(y - p)),
    AUC = as.numeric(pROC::auc(pROC::roc(factor(y, levels = c(0, 1), labels = c("Control", "IgAN")),
                                        p, levels = c("Control", "IgAN"), quiet = TRUE))),
    Accuracy = mean(pred == y), Sensitivity = sens, Specificity = spec,
    BalancedAccuracy = mean(c(sens, spec), na.rm = TRUE),
    F1 = if ((2 * tp + fp + fn) > 0) 2 * tp / (2 * tp + fp + fn) else NA_real_
  )
}

# ---- 5. 每个训练集建模 ----
all_perf <- list(); all_keys <- list()

run_dataset <- function(prefix, tag) {
  cat("\n====================", tag, "====================\n")
  df <- load_train(prefix)
  y  <- as.numeric(df$Group == "IgAN")
  cat(sprintf("n=%d (IgAN=%d, Control=%d), genes=%d\n",
              nrow(df), sum(y), sum(1 - y), length(genes)))

  # 5.1 三种模型
  set.seed(2024)
  model_rf <- randomForest(Group ~ ., data = df, ntree = 500, importance = TRUE)

  rfe <- svm_rfe_select(df, genes, seed = 1)
  cat(sprintf("SVM-RFE: best k=%d (%s)\n", rfe$k, paste(rfe$genes, collapse = ",")))
  model_svm <- fit_svm(df, rfe$genes)

  model_glm <- glmboost(Group ~ ., data = df, family = Binomial())

  models   <- list(RF = model_rf, SVM = model_svm, GLM = model_glm)
  features <- list(RF = genes, SVM = rfe$genes, GLM = genes)

  # 5.2 DALEX explain + performance
  res_list <- list(); perf_list <- list(); explainers <- list()
  for (type in c("RF", "SVM", "GLM")) {
    feats <- features[[type]]
    exp_obj <- DALEX::explain(
      model = models[[type]],
      data = df[, feats, drop = FALSE],
      y = y,
      predict_function = function(model, newdata) pred_prob(model, newdata, type),
      label = type, verbose = FALSE
    )
    explainers[[type]] <- exp_obj
    mp <- tryCatch(DALEX::model_performance(exp_obj), error = function(e) NULL)
    if (!is.null(mp) && !is.null(mp$residuals)) {
      pred_full <- as.numeric(mp$residuals$predicted)
      obs_full  <- as.numeric(mp$residuals$observed)
    } else {
      pred_full <- pred_prob(models[[type]], df[, feats, drop = FALSE], type)
      obs_full <- y
    }
    res_full <- obs_full - pred_full
    met <- calc_metrics(y, pred_full)
    perf_list[[type]] <- data.frame(
      Dataset = tag, Model = type, RMSE = sqrt(mean(res_full^2)),
      MAE = mean(abs(res_full)), AUC = met$AUC, Accuracy = met$Accuracy,
      Sensitivity = met$Sensitivity, Specificity = met$Specificity,
      BalancedAccuracy = met$BalancedAccuracy, F1 = met$F1,
      Genes_used = length(feats), Genes = paste(feats, collapse = ",")
    )
    res_list[[type]] <- data.frame(GSM = rownames(df), Group = df$Group, y = y,
                                   Model = type, predicted = pred_full, residual = res_full)
  }
  res_df <- do.call(rbind, res_list)
  dperf <- do.call(rbind, perf_list); rownames(dperf) <- NULL
  dperf$BestModel <- dperf$Model == dperf$Model[which.min(dperf$RMSE)]
  print(dperf, digits = 3)
  write.csv(dperf, file.path(out_dir, sprintf("model_performance_%s.csv", tag)), row.names = FALSE)
  write.csv(dperf, file.path(out_dir, sprintf("dalex_performance_%s.csv", tag)), row.names = FALSE)
  write.csv(res_df, file.path(out_dir, sprintf("residuals_dalex_%s.csv", tag)), row.names = FALSE)

  best_model <- dperf$Model[which.min(dperf$RMSE)]
  cat("Best model (lowest DALEX residual RMSE):", best_model, "\n")

  # 5.3 DALEX 变量重要性
  vip_list <- list()
  for (type in c("RF", "SVM", "GLM")) {
    set.seed(2024)
    vip <- DALEX::model_parts(explainers[[type]], B = 10,
                              loss_function = DALEX::loss_root_mean_square)
    d <- as.data.frame(vip); d$Model <- type; d$Dataset <- tag
    vip_list[[type]] <- d
  }
  vip_raw <- do.call(rbind, vip_list)
  vip_mean <- aggregate(dropout_loss ~ Dataset + Model + variable, data = vip_raw, FUN = mean)
  vip_sd   <- aggregate(dropout_loss ~ Dataset + Model + variable, data = vip_raw, FUN = sd)
  colnames(vip_sd)[colnames(vip_sd) == "dropout_loss"] <- "sd"
  vip_agg <- merge(vip_mean, vip_sd, by = c("Dataset", "Model", "variable"), all.x = TRUE)
  write.csv(vip_agg, file.path(out_dir, sprintf("variable_importance_%s.csv", tag)), row.names = FALSE)

  # 5.4 Figure 3A/B/C
  rcp <- do.call(rbind, lapply(c("RF", "SVM", "GLM"), function(type) {
    x <- sort(abs(res_df$residual[res_df$Model == type]))
    data.frame(Model = type, x = x, y = 1 - seq_along(x) / length(x))
  }))
  pA <- ggplot(rcp, aes(x = x, y = y, colour = Model)) +
    geom_step(linewidth = 0.8) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
    scale_colour_manual(values = c(RF = "#4DBBD5", SVM = "#00A087", GLM = "#E64B35")) +
    labs(title = "Reverse cumulative distribution of |residual|",
         subtitle = sprintf("%s: RF / GLM / SVM (DALEX residuals)", tag),
         x = "|residual|", y = "Percentage") +
    theme_bw(base_size = 11)

  rms <- aggregate(residual ~ Model, data = res_df, FUN = function(z) sqrt(mean(z^2)))
  pB <- ggplot(res_df, aes(x = Model, y = residual, fill = Model)) +
    geom_boxplot(alpha = 0.55, outlier.size = 0.8, width = 0.5) +
    geom_point(data = rms, aes(x = Model, y = residual, fill = NULL), colour = "red", size = 2.8) +
    scale_fill_manual(values = c(RF = "#4DBBD5", SVM = "#00A087", GLM = "#E64B35")) +
    labs(title = "Boxplots of residuals, red dot = root mean square of residuals",
         subtitle = tag, x = "Model", y = "Residual (y - predicted)") +
    theme_bw(base_size = 11) + theme(legend.position = "none")

  vip_plot <- vip_agg[!vip_agg$variable %in% c("_full_model_", "_baseline_"), ]
  full_loss <- vip_agg[vip_agg$variable == "_full_model_", c("Model", "dropout_loss")]
  pC <- ggplot(vip_plot, aes(x = dropout_loss, y = reorder(variable, dropout_loss), colour = Model)) +
    geom_point(size = 2.4) +
    geom_errorbar(aes(xmin = dropout_loss - sd, xmax = dropout_loss + sd), orientation = "y",
                  width = 0.15, linewidth = 0.4) +
    geom_vline(data = full_loss, aes(xintercept = dropout_loss, colour = Model),
               linetype = "dashed", linewidth = 0.4) +
    facet_wrap(~ Model, scales = "free_x") +
    scale_colour_manual(values = c(RF = "#4DBBD5", SVM = "#00A087", GLM = "#E64B35")) +
    labs(title = "Variable importance (DALEX drop-out loss)",
         subtitle = tag, x = "Drop-out loss (RMSE after permutation)", y = NULL) +
    theme_bw(base_size = 11) + theme(legend.position = "none")

  for (nm in c("A", "B", "C")) {
    p <- switch(nm, A = pA, B = pB, C = pC)
    ggsave(file.path(out_dir, sprintf("Figure3%s_%s.pdf", nm, tag)), p, width = 7, height = 5.2)
    ggsave(file.path(out_dir, sprintf("Figure3%s_%s.png", nm, tag)), p, width = 7, height = 5.2, dpi = 300)
  }
  png(file.path(out_dir, sprintf("Figure3_%s.png", tag)), width = 13, height = 9, units = "in", res = 300)
  gridExtra::grid.arrange(pA, pB, pC, layout_matrix = rbind(c(1, 2), c(3, 3)), heights = c(1, 1.05))
  dev.off()
  pdf(file.path(out_dir, sprintf("Figure3_%s.pdf", tag)), width = 13, height = 9)
  gridExtra::grid.arrange(pA, pB, pC, layout_matrix = rbind(c(1, 2), c(3, 3)), heights = c(1, 1.05))
  dev.off()

  # 5.5 关键基因：DALEX 变量重要性 > 0
  vip_best <- vip_plot[vip_plot$Model == best_model, ]
  full_best <- full_loss$dropout_loss[full_loss$Model == best_model]
  vip_best$importance <- vip_best$dropout_loss - full_best
  vip_best <- vip_best[order(-vip_best$importance), ]
  key <- unique(as.character(vip_best$variable[vip_best$importance > 0]))
  cat("Key genes from best model (", best_model, ") in ", tag, ": ",
      paste(key, collapse = ", "), "\n")
  if (length(key) == 0) {
    key <- as.character(head(vip_best$variable, 1))
    cat("No positive importance; fallback to top1:", key, "\n")
  }
  kg <- data.frame(Dataset = tag, Best_Model = best_model, Symbol = key,
                   dropout_loss = vip_best$dropout_loss[match(key, vip_best$variable)],
                   importance = vip_best$importance[match(key, vip_best$variable)])
  write.csv(kg, file.path(out_dir, sprintf("key_genes_%s.csv", tag)), row.names = FALSE)
  all_keys[[tag]] <- kg
  list(perf = dperf, best = best_model, key = kg)
}

res1 <- run_dataset("GSE37460", "GSE37460")
res2 <- run_dataset("GSE104948", "GSE104948")

# ---- 6. 两个训练集关键基因取交集 ----
key_int <- intersect(res1$key$Symbol, res2$key$Symbol)
cat("\nKey genes GSE37460:", paste(res1$key$Symbol, collapse = ", "), "\n")
cat("Key genes GSE104948:", paste(res2$key$Symbol, collapse = ", "), "\n")
cat("Intersection key genes:", paste(key_int, collapse = ", "), "\n")
key_df <- data.frame(Symbol = key_int,
                     BestModel_GSE37460 = res1$best,
                     BestModel_GSE104948 = res2$best)
write.csv(key_df, file.path(out_dir, "key_genes_intersection.csv"), row.names = FALSE)

perf_all <- rbind(res1$perf, res2$perf)
write.csv(perf_all, file.path(out_dir, "model_performance_all.csv"), row.names = FALSE)

record_history("step2_ml",
  sprintf("机器学习完成：GSE37460 最佳=%s；GSE104948 最佳=%s；交集关键基因(%d)=%s",
          res1$best, res2$best, length(key_int), paste(key_int, collapse = ",")))
cat("DONE step2 ->", out_dir, "\n")
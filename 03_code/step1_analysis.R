# ============================================================
# step1_analysis.R —— 第1步：FAG 相关差异基因鉴定（limma + 火山图/热图 + DEGs3 交集）
# ------------------------------------------------------------
# 输入：02_raw_data/ 下的表达矩阵与分组文件
# 输出（04_results/step1_deg/）：
#   limma 结果、DEGs1/2/3、Figure1A-C、step1_summary.txt
# ============================================================

# ---- 0. 环境设置 ----
if (!exists("PROJECT_DIR")) {
  PROJECT_DIR <- normalizePath(getwd(), winslash = "/")
  cat("PROJECT_DIR 未预设，自动设为当前目录：", PROJECT_DIR, "\n")
}
in_dir    <- file.path(PROJECT_DIR, "02_raw_data")
out_dir   <- file.path(PROJECT_DIR, "04_results", "step1_deg")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

source(file.path(PROJECT_DIR, "03_code", "00_history_utils.R"))
record_session_info("step1_analysis")

suppressPackageStartupMessages({
  library(limma)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(VennDiagram)
  library(grid)
})

# 筛选阈值
FC_CUT <- 0.5
P_CUT  <- 0.05

# ---- 1. limma 差异分析 ----
run_limma <- function(expr_file, grp_file, tag) {
  expr <- read.csv(gzfile(file.path(in_dir, expr_file)), check.names = FALSE)
  grp  <- read.csv(file.path(in_dir, grp_file), stringsAsFactors = FALSE)
  stopifnot(all(grp$GSM %in% colnames(expr)))
  rownames(expr) <- make.unique(expr$Symbol)
  expr <- as.matrix(expr[, grp$GSM, drop = FALSE])
  storage.mode(expr) <- "numeric"

  group  <- factor(grp$Group, levels = c("Control", "IgAN"))
  design <- model.matrix(~ group)
  fit    <- lmFit(expr, design)
  fit    <- eBayes(fit)
  res    <- topTable(fit, coef = ncol(design), number = Inf, sort.by = "P")
  res$Symbol <- rownames(res)
  res <- res[, c("Symbol", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")]

  n_strict <- sum(res$adj.P.Val < 0.05 & abs(res$logFC) > 1, na.rm = TRUE)
  n_relax  <- sum(res$P.Value < 0.05 & abs(res$logFC) > FC_CUT, na.rm = TRUE)
  cat(sprintf("[%s] n=%d (%d IgAN / %d Control) | strict: %d | relaxed: %d\n",
              tag, nrow(grp), sum(grp$Group == "IgAN"), sum(grp$Group == "Control"),
              n_strict, n_relax))
  list(res = res, grp = grp, expr = expr, n_strict = n_strict, n_relax = n_relax)
}

r1 <- run_limma("GSE37460_expr.csv.gz",  "GSE37460_group.csv",  "GSE37460")
r2 <- run_limma("GSE104948_expr.csv.gz", "GSE104948_group.csv", "GSE104948")

# ---- 2. 筛选 DEGs1 / DEGs2 / DEGs3 ----
sig1 <- r1$res$P.Value < P_CUT & abs(r1$res$logFC) > FC_CUT
sig2 <- r2$res$P.Value < P_CUT & abs(r2$res$logFC) > FC_CUT
deg1 <- r1$res$Symbol[sig1]
deg2 <- r2$res$Symbol[sig2]
deg3 <- intersect(deg1, deg2)
cat(sprintf("DEGs1=%d, DEGs2=%d, DEGs3=%d\n", length(deg1), length(deg2), length(deg3)))

write.csv(r1$res[sig1, ], file.path(out_dir, "DEGs1_GSE37460.csv"), row.names = FALSE)
write.csv(r2$res[sig2, ], file.path(out_dir, "DEGs2_GSE104948.csv"), row.names = FALSE)

m1 <- r1$res[match(deg3, r1$res$Symbol), ]
m2 <- r2$res[match(deg3, r2$res$Symbol), ]
d3 <- data.frame(
  Symbol = deg3,
  logFC_GSE37460 = m1$logFC, P_GSE37460 = m1$P.Value, FDR_GSE37460 = m1$adj.P.Val,
  logFC_GSE104948 = m2$logFC, P_GSE104948 = m2$P.Value, FDR_GSE104948 = m2$adj.P.Val,
  direction = ifelse(m1$logFC > 0 & m2$logFC > 0, "Up",
                     ifelse(m1$logFC < 0 & m2$logFC < 0, "Down", "Opposite"))
)
d3 <- d3[order(d3$P_GSE37460), ]
write.csv(d3, file.path(out_dir, "DEGs3_intersection.csv"), row.names = FALSE)
write.csv(r1$res, file.path(out_dir, "limma_GSE37460_full.csv"), row.names = FALSE)
write.csv(r2$res, file.path(out_dir, "limma_GSE104948_full.csv"), row.names = FALSE)

# ---- 3. 火山图（Figure 1A）----
plot_volcano <- function(res, tag, n_label = 10) {
  res$negLogP <- -log10(res$P.Value)
  res$Change <- "NS"
  res$Change[res$P.Value < P_CUT & res$logFC >  FC_CUT] <- "Up"
  res$Change[res$P.Value < P_CUT & res$logFC < -FC_CUT] <- "Down"
  res$Change <- factor(res$Change, levels = c("Up", "Down", "NS"))
  upd <- res[res$Change == "Up", ];   upd <- upd[order(upd$P.Value), ][seq_len(min(n_label, nrow(upd))), ]
  dnd <- res[res$Change == "Down", ]; dnd <- dnd[order(dnd$P.Value), ][seq_len(min(n_label, nrow(dnd))), ]
  lab <- rbind(upd, dnd)
  n_up <- sum(res$Change == "Up"); n_dn <- sum(res$Change == "Down")
  ggplot(res, aes(x = logFC, y = negLogP, colour = Change)) +
    geom_point(alpha = 0.65, size = 1.1) +
    scale_colour_manual(values = c(Up = "#E64B35", Down = "#3C5488", NS = "grey80")) +
    geom_vline(xintercept = c(-FC_CUT, FC_CUT), linetype = "dashed", colour = "grey30", linewidth = 0.3) +
    geom_hline(yintercept = -log10(P_CUT), linetype = "dashed", colour = "grey30", linewidth = 0.3) +
    geom_text_repel(data = lab, aes(label = Symbol), size = 3, max.overlaps = Inf,
                    box.padding = 0.25, show.legend = FALSE) +
    labs(x = "log2 Fold Change", y = "-log10(P value)",
         title = sprintf("%s (IgAN vs Control)", tag),
         subtitle = sprintf("Up: %d   Down: %d   (P<0.05 & |log2FC|>%.1f)", n_up, n_dn, FC_CUT)) +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5, size = 9),
          legend.position = "right")
}

p1 <- plot_volcano(r1$res, "GSE37460 (DEGs1)")
p2 <- plot_volcano(r2$res, "GSE104948 (DEGs2)")
ggsave(file.path(out_dir, "Figure1A_volcano_GSE37460.pdf"), p1, width = 6.5, height = 5.5)
ggsave(file.path(out_dir, "Figure1A_volcano_GSE37460.png"), p1, width = 6.5, height = 5.5, dpi = 300)
ggsave(file.path(out_dir, "Figure1A_volcano_GSE104948.pdf"), p2, width = 6.5, height = 5.5)
ggsave(file.path(out_dir, "Figure1A_volcano_GSE104948.png"), p2, width = 6.5, height = 5.5, dpi = 300)

# ---- 4. 热图（Figure 1B）----
plot_heatmap <- function(r, tag, n_each = 50) {
  res <- r$res
  res$Change <- "NS"
  res$Change[res$P.Value < P_CUT & res$logFC >  FC_CUT] <- "Up"
  res$Change[res$P.Value < P_CUT & res$logFC < -FC_CUT] <- "Down"
  up <- res[res$Change == "Up", ];   up <- up[order(up$P.Value), ][seq_len(min(n_each, nrow(up))), ]
  dn <- res[res$Change == "Down", ]; dn <- dn[order(dn$P.Value), ][seq_len(min(n_each, nrow(dn))), ]
  genes <- c(up$Symbol, dn$Symbol)
  mat <- r$expr[genes, r$grp$GSM, drop = FALSE]
  ann_col <- data.frame(Group = factor(r$grp$Group, levels = c("Control", "IgAN")),
                        row.names = r$grp$GSM)
  ann_colors <- list(Group = c(Control = "#4DBBD5", IgAN = "#E64B35"))
  for (ext in c("pdf", "png")) {
    pheatmap(mat, scale = "row",
             color = colorRampPalette(c("#3C5488", "white", "#E64B35"))(100),
             annotation_col = ann_col, annotation_colors = ann_colors,
             cluster_rows = TRUE, cluster_cols = TRUE, show_colnames = FALSE,
             show_rownames = TRUE, fontsize_row = 5.5,
             border_color = NA, treeheight_row = 30, treeheight_col = 30,
             main = sprintf("%s: top %d up + %d down DEGs", tag, nrow(up), nrow(dn)),
             filename = file.path(out_dir, sprintf("Figure1B_heatmap_%s.%s", tag, ext)),
             width = 7.5, height = 9)
  }
}
plot_heatmap(r1, "GSE37460")
plot_heatmap(r2, "GSE104948")

# ---- 5. Venn 图（Figure 1C）----
venn_plot <- function(fn, device = c("pdf", "png")) {
  device <- match.arg(device)
  if (device == "pdf") pdf(fn, width = 7, height = 6) else png(fn, width = 7, height = 6, units = "in", res = 300)
  grid.newpage()
  g <- draw.pairwise.venn(area1 = length(deg1), area2 = length(deg2),
                          cross.area = length(deg3),
                          category = c("DEGs1\n(GSE37460)", "DEGs2\n(GSE104948)"),
                          fill = c("#F39B7F", "#4DBBD5"), alpha = c(0.55, 0.55),
                          lty = "blank", cex = 1.5, cat.cex = 1.15,
                          cat.col = c("#B03A2E", "#1F618D"), scaled = TRUE,
                          cat.pos = c(-25, 25), cat.dist = c(0.06, 0.06),
                          margin = 0.12)
  grid.draw(g)
  grid.text("DEGs3 = DEGs1 & DEGs2", x = 0.5, y = 0.06, gp = gpar(fontsize = 12))
  dev.off()
}
venn_plot(file.path(out_dir, "Figure1C_venn_DEGs1_DEGs2.pdf"), "pdf")
venn_plot(file.path(out_dir, "Figure1C_venn_DEGs1_DEGs2.png"), "png")

# ---- 6. 统计摘要 ----
sink(file.path(out_dir, "step1_summary.txt"))
cat("Step 1 summary: FAG-related DEG identification\n")
cat("==============================================\n")
cat(sprintf("GSE37460: %d IgAN vs %d Control, %d genes\n",
            sum(r1$grp$Group == "IgAN"), sum(r1$grp$Group == "Control"), nrow(r1$res)))
cat(sprintf("GSE104948: %d IgAN vs %d Control, %d genes\n",
            sum(r2$grp$Group == "IgAN"), sum(r2$grp$Group == "Control"), nrow(r2$res)))
cat(sprintf("Relaxed cutoff P<0.05 & |log2FC|>0.5: DEGs1=%d, DEGs2=%d, DEGs3=%d\n",
            length(deg1), length(deg2), length(deg3)))
cat(sprintf("DEGs3 direction: Up=%d, Down=%d, Opposite=%d\n",
            sum(d3$direction == "Up"), sum(d3$direction == "Down"), sum(d3$direction == "Opposite")))
sink()

record_history("step1_analysis",
  sprintf("limma 完成：DEGs1=%d, DEGs2=%d, DEGs3=%d", length(deg1), length(deg2), length(deg3)))
cat("DONE step1 ->", out_dir, "\n")
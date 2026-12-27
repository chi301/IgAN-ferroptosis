# ============================================================
# step1e_enrich_figures.R —— GO/KEGG 富集气泡图（Figure 1G）
# ------------------------------------------------------------
# 输入：04_results/step1_enrich/ 下的 GO_BP/CC/MF.csv、KEGG_allterms.csv
# 输出：Figure1G_GO_KEGG_dotplot.pdf/.png、Figure1G_top_terms.csv
# ============================================================

# ---- 0. 环境设置 ----
if (!exists("PROJECT_DIR")) {
  PROJECT_DIR <- normalizePath(getwd(), winslash = "/")
  cat("PROJECT_DIR 未预设，自动设为当前目录：", PROJECT_DIR, "\n")
}
out_dir <- file.path(PROJECT_DIR, "04_results", "step1_enrich")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

source(file.path(PROJECT_DIR, "03_code", "00_history_utils.R"))
record_session_info("step1e_enrich_figures")

suppressPackageStartupMessages({
  library(ggplot2)
  library(gridExtra)
})

# ---- 1. 读取富集结果 ----
read_enrich <- function(f) {
  p <- file.path(out_dir, f)
  if (!file.exists(p)) return(NULL)
  d <- read.csv(p, check.names = FALSE)
  if (nrow(d) == 0) return(NULL)
  d$GeneRatioNum <- sapply(strsplit(d$GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
  d$negLogP <- -log10(d$pvalue)
  d
}

prep_top <- function(d, n = 10, by = c("p.adjust", "pvalue")) {
  if (is.null(d)) return(NULL)
  by <- match.arg(by)
  d <- d[order(d[[by]]), ]
  d <- head(d, n)
  d$Description <- factor(d$Description, levels = rev(d$Description))
  d
}

panel_plot <- function(d, title, subtitle = NULL) {
  if (is.null(d)) return(ggplot() + theme_void() + ggtitle(paste0(title, " (no terms)")))
  ggplot(d, aes(x = GeneRatioNum, y = Description)) +
    geom_point(aes(size = Count, colour = negLogP)) +
    scale_colour_gradientn(colours = c("#3B9AB2", "#FED976", "#E31A1C"), name = "-log10(P)") +
    scale_size_continuous(range = c(2.5, 6), name = "Gene count") +
    labs(title = title, subtitle = subtitle, x = "GeneRatio", y = NULL) +
    theme_bw(base_size = 10) +
    theme(plot.title = element_text(face = "bold", size = 11, hjust = 0.5),
          plot.subtitle = element_text(size = 8, hjust = 0.5),
          axis.text.y = element_text(size = 8.5),
          panel.grid.minor = element_blank())
}

# ---- 2. 取各类 top 条目 ----
bp <- prep_top(read_enrich("GO_BP.csv"), 10, "p.adjust")
cc <- prep_top(read_enrich("GO_CC.csv"), 10, "p.adjust")
mf <- prep_top(read_enrich("GO_MF.csv"), 10, "p.adjust")
kk_all <- read_enrich("KEGG_allterms.csv")
kk <- if (!is.null(kk_all)) prep_top(kk_all[kk_all$pvalue < 0.05, ], 10, "pvalue") else NULL
kk_sub <- if (!is.null(kk)) sprintf("top %d nominal P<0.05 pathways", nrow(kk)) else "no nominal P<0.05 pathways"

# ---- 3. 组装 2×2 面板 ----
p_bp <- panel_plot(bp, "Biological Process")
p_cc <- panel_plot(cc, "Cellular Component")
p_mf <- panel_plot(mf, "Molecular Function")
p_kk <- panel_plot(kk, "KEGG pathway", kk_sub)

pdf(file.path(out_dir, "Figure1G_GO_KEGG_dotplot.pdf"), width = 12, height = 9)
gridExtra::grid.arrange(p_bp, p_cc, p_mf, p_kk, ncol = 2); dev.off()
png(file.path(out_dir, "Figure1G_GO_KEGG_dotplot.png"), width = 12, height = 9, units = "in", res = 300)
gridExtra::grid.arrange(p_bp, p_cc, p_mf, p_kk, ncol = 2); dev.off()

# ---- 4. 保存 top 条目表 ----
as_tab <- function(d) if (is.null(d)) NULL else {
  d$Description <- as.character(d$Description); d$ID <- as.character(d$ID); d$geneID <- as.character(d$geneID)
  d[, c("ID", "Description", "GeneRatio", "pvalue", "p.adjust", "Count", "geneID")]
}
comb <- rbind(
  if (!is.null(bp)) cbind(Category = "GO_BP", as_tab(bp)),
  if (!is.null(cc)) cbind(Category = "GO_CC", as_tab(cc)),
  if (!is.null(mf)) cbind(Category = "GO_MF", as_tab(mf)),
  if (!is.null(kk)) cbind(Category = "KEGG", as_tab(kk))
)
write.csv(comb, file.path(out_dir, "Figure1G_top_terms.csv"), row.names = FALSE)

record_history("step1e_enrich_figures",
  sprintf("Figure1G 完成：BP=%d CC=%d MF=%d KEGG=%d",
          if (is.null(bp)) 0 else nrow(bp), if (is.null(cc)) 0 else nrow(cc),
          if (is.null(mf)) 0 else nrow(mf), if (is.null(kk)) 0 else nrow(kk)))
cat("DONE step1e ->", out_dir, "\n")
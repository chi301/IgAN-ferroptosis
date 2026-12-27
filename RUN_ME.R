# ================================================================
# RUN_ME.R —— IgAN 项目一键运行入口（在 RStudio / R 里运行这一个文件即可）
# ----------------------------------------------------------------
# 使用方法（二选一）：
#   方法 A（推荐）：用 RStudio 打开本文件，点右上角 Source 按钮
#   方法 B：在 R 控制台执行：
#       setwd("C:/Users/17896/Desktop/IgAN_Project_rerun")
#       source("RUN_ME.R")
#
# 运行前准备：
#   1) 首次使用先装包（只需一次）：
#       source("03_code/00_install_packages.R")
#   2) 之后运行本文件，所有新结果会写入本文件夹下的 04_results/ 各子目录。
#
# 说明：本脚本不会改动 04_results 以外任何内容；02_raw_data 保持只读使用。
# ================================================================

# ---- 0. 确定项目根目录（即本文件所在目录）----
# 若你是用 source("路径/RUN_ME.R") 方式运行，自动取脚本所在目录；
# 若直接在控制台运行，请先 setwd() 到项目根目录，再用 getwd()。
.this_file <- tryCatch({
  # 在 RStudio 中 Source 时，sys.frame(1)$ofile 指向当前脚本
  of <- sys.frame(1)$ofile
  if (is.null(of)) {
    args <- commandArgs(trailingOnly = FALSE)
    fa <- grep("^--file=", args, value = TRUE)
    if (length(fa) > 0) sub("^--file=", "", fa[1]) else NULL
  } else of
}, error = function(e) NULL)

if (!is.null(.this_file)) {
  PROJECT_DIR <- normalizePath(dirname(.this_file), winslash = "/", mustWork = TRUE)
} else {
  PROJECT_DIR <- normalizePath(getwd(), winslash = "/")
}
assign("PROJECT_DIR", PROJECT_DIR, envir = .GlobalEnv)

# 用固定输出目录（本文件夹的 04_results）
OUT_ROOT <- file.path(PROJECT_DIR, "04_results")
assign("OUT_ROOT", OUT_ROOT, envir = .GlobalEnv)

cat("====================================================\n")
cat(" IgAN 项目全流程一键运行\n")
cat(" 项目根目录 :", PROJECT_DIR, "\n")
cat(" 结果输出   :", OUT_ROOT, "\n")
cat("====================================================\n\n")

# ---- 1. 检查必需 R 包是否已安装 ----
need_pkgs <- c("limma", "WGCNA", "clusterProfiler", "org.Hs.eg.db",
               "ggplot2", "ggrepel", "pheatmap", "RColorBrewer", "gridExtra",
               "VennDiagram", "randomForest", "e1071", "mboost", "DALEX", "pROC")
missing_pkgs <- need_pkgs[!sapply(need_pkgs, requireNamespace, quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("缺少 R 包：", paste(missing_pkgs, collapse = ", "),
       "\n请先运行：source(\"03_code/00_install_packages.R\")")
}
cat("必需 R 包检查通过（15 个包全部可用）\n\n")

# ---- 2. 按顺序运行 7 个分析脚本 ----
scripts <- c(
  "step1_analysis.R",        # limma 差异分析 + 火山图/热图 + DEGs3（Figure 1A-1C）
  "step1b_wgcna.R",          # WGCNA 模块（Figure 1D-1E）
  "step1c_fag_venn.R",       # 三维 Venn（Figure 1F），得到 6 个 FAG 相关差异基因
  "step1d_go_kegg.R",        # GO / KEGG 富集
  "step1e_enrich_figures.R", # 富集气泡图（Figure 1G）
  "step2_ml.R",              # RF / SVM-RFE / GLM + DALEX（Figure 3）
  "step3_validation.R"       # ROC + Wilcoxon 验证（Figure 4）
)

for (s in scripts) {
  cat("\n----------------------------------------------------\n")
  cat(">>> 运行：", s, "\n")
  cat("----------------------------------------------------\n")
  source(file.path(PROJECT_DIR, "03_code", s), local = new.env())
}

cat("\n====================================================\n")
cat(" 全部完成！结果已保存到：", OUT_ROOT, "\n")
cat("   step1_deg         差异分析结果与图 1A-1C\n")
cat("   step1_wgcna       WGCNA 结果与图 1D-1F\n")
cat("   step1_enrich      GO/KEGG 富集结果与图 1G\n")
cat("   step2_ml          机器学习结果与图 3\n")
cat("   step3_validation  ROC/Wilcoxon 验证与图 4\n")
cat("   run_history       本次运行记录\n")
cat("====================================================\n")
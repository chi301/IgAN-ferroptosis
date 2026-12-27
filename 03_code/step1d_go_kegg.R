# ============================================================
# step1d_go_kegg.R —— FAG 相关差异基因的 GO / KEGG 富集分析
# ------------------------------------------------------------
# 输入：04_results/step1_wgcna/FAG_related_DEGs_6genes.csv
# 输出（04_results/step1_enrich/）：GO_BP/CC/MF.csv、KEGG.csv、
#   KEGG_allterms.csv、gene_id_mapping.csv
# 注意：KEGG 富集首次运行需要联网（clusterProfiler 在线获取注释）
# ============================================================

# ---- 0. 环境设置 ----
if (!exists("PROJECT_DIR")) {
  PROJECT_DIR <- normalizePath(getwd(), winslash = "/")
  cat("PROJECT_DIR 未预设，自动设为当前目录：", PROJECT_DIR, "\n")
}
in_dir    <- file.path(PROJECT_DIR, "02_raw_data")
out_dir   <- file.path(PROJECT_DIR, "04_results", "step1_enrich")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

source(file.path(PROJECT_DIR, "03_code", "00_history_utils.R"))
record_session_info("step1d_go_kegg")

options(timeout = 600)
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

# ---- 1. 读取基因并转 Entrez ID ----
g <- read.csv(resolve_input("step1_wgcna/FAG_related_DEGs_6genes.csv"))
genes_sym <- unique(g$Symbol)
cat("Genes:", paste(genes_sym, collapse = ", "), "\n")

map <- bitr(genes_sym, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
print(map)
entrez <- unique(map$ENTREZID)
write.csv(map, file.path(out_dir, "gene_id_mapping.csv"), row.names = FALSE)

# ---- 2. GO 富集（BP / CC / MF）----
go_res <- list()
for (ont in c("BP", "CC", "MF")) {
  ego <- enrichGO(gene = entrez, OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
                  ont = ont, pAdjustMethod = "BH", pvalueCutoff = 0.05,
                  qvalueCutoff = 0.2, readable = TRUE)
  go_res[[ont]] <- as.data.frame(ego)
  cat(sprintf("GO %s: %d significant terms\n", ont, nrow(go_res[[ont]])))
  write.csv(go_res[[ont]], file.path(out_dir, sprintf("GO_%s.csv", ont)), row.names = FALSE)
}

# ---- 3. KEGG 富集 ----
# 如果 04_results/step1_enrich 里已有 KEGG_allterms.csv（旧结果/缓存）就直接用；
# 否则在线获取（需要联网）。
kegg_cache <- file.path(out_dir, "KEGG_allterms.csv")
d2 <- NULL
if (file.exists(kegg_cache)) {
  d2 <- read.csv(kegg_cache, check.names = FALSE)
  cat("KEGG 使用已有文件：", kegg_cache, "\n")
}
if (is.null(d2) || nrow(d2) == 0) {
  d2 <- tryCatch({
    kk2 <- enrichKEGG(gene = entrez, organism = "hsa", keyType = "kegg",
                      pvalueCutoff = 1, qvalueCutoff = 1)
    as.data.frame(setReadable(kk2, OrgDb = org.Hs.eg.db, keyType = "ENTREZID"))
  }, error = function(e) {
    cat("KEGG 在线获取失败：", conditionMessage(e), "\n")
    NULL
  })
  if (!is.null(d2)) write.csv(d2, kegg_cache, row.names = FALSE)
}
kk_df <- if (!is.null(d2)) d2[d2$p.adjust < 0.05, , drop = FALSE] else data.frame()
cat(sprintf("KEGG: %d significant terms (BH<0.05)\n", nrow(kk_df)))
write.csv(kk_df, file.path(out_dir, "KEGG.csv"), row.names = FALSE)

# ---- 4. 追加记录 ----
n_kegg_nom <- if (!is.null(d2)) sum(d2$pvalue < 0.05) else 0
record_history("step1d_go_kegg",
  sprintf("GO/KEGG 完成：GO BP=%d CC=%d MF=%d；KEGG 显著=%d，名义P<0.05=%d",
          nrow(go_res$BP), nrow(go_res$CC), nrow(go_res$MF), nrow(kk_df), n_kegg_nom))
cat("DONE step1d ->", out_dir, "\n")
# ============================================================
# step1b_wgcna.R —— WGCNA 共表达网络与 IgAN 相关模块基因
# ------------------------------------------------------------
# 输入：02_raw_data/ 两个训练集表达矩阵
# 输出（04_results/step1_wgcna/）：Figure1D-E、模块基因表、WGCNA 结果 RDS
# ============================================================

# ---- 0. 环境设置 ----
if (!exists("PROJECT_DIR")) {
  PROJECT_DIR <- normalizePath(getwd(), winslash = "/")
  cat("PROJECT_DIR 未预设，自动设为当前目录：", PROJECT_DIR, "\n")
}
in_dir    <- file.path(PROJECT_DIR, "02_raw_data")
out_dir   <- file.path(PROJECT_DIR, "04_results", "step1_wgcna")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

source(file.path(PROJECT_DIR, "03_code", "00_history_utils.R"))
record_session_info("step1b_wgcna")

suppressPackageStartupMessages({
  library(WGCNA)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
  library(gridExtra)
})
options(stringsAsFactors = FALSE)
allowWGCNAThreads(4)

# ---- 1. 读取数据 ----
e1 <- read.csv(gzfile(file.path(in_dir, "GSE37460_expr.csv.gz")), check.names = FALSE)
g1 <- read.csv(file.path(in_dir, "GSE37460_group.csv"), stringsAsFactors = FALSE)
e2 <- read.csv(gzfile(file.path(in_dir, "GSE104948_expr.csv.gz")), check.names = FALSE)
g2 <- read.csv(file.path(in_dir, "GSE104948_group.csv"), stringsAsFactors = FALSE)

e1 <- e1[!is.na(e1$Symbol) & !duplicated(e1$Symbol), ]; rownames(e1) <- e1$Symbol
e2 <- e2[!is.na(e2$Symbol) & !duplicated(e2$Symbol), ]; rownames(e2) <- e2$Symbol
common <- intersect(rownames(e1), rownames(e2))
cat("common genes:", length(common), "\n")

expr <- cbind(as.matrix(e1[common, g1$GSM]), as.matrix(e2[common, g2$GSM]))
storage.mode(expr) <- "numeric"
grp <- rbind(
  data.frame(GSM = g1$GSM, Group = g1$Group, Dataset = "GSE37460"),
  data.frame(GSM = g2$GSM, Group = g2$Group, Dataset = "GSE104948")
)
rownames(grp) <- NULL

# ---- 1b. 跨平台批次校正（2026-12-26 新增）----
# 两个训练集来自不同平台（GPL14663 / GPL24120），合并后直接做 WGCNA 会混入数据集差异。
# 用 limma::removeBatchEffect 以 Dataset 为批次校正；design = ~Group 用于保护真实组间差异。
if (!requireNamespace("limma", quietly = TRUE)) stop("需要 limma 包进行跨平台校正")
batch_design <- model.matrix(~ factor(grp$Group, levels = c("Control", "IgAN")))
expr <- limma::removeBatchEffect(expr, batch = factor(grp$Dataset), design = batch_design)
cat("已做跨平台批次校正: limma::removeBatchEffect(batch = Dataset, design = ~Group)\n")
write.csv(data.frame(Dataset = names(table(grp$Dataset)), n = as.integer(table(grp$Dataset)),
                     Correction = "limma::removeBatchEffect(batch=Dataset, design=~Group)"),
          file.path(out_dir, "batch_correction_info.csv"), row.names = FALSE)

datExpr <- t(expr)
trait   <- as.numeric(grp$Group == "IgAN")
names(trait) <- grp$GSM
cat("datExpr:", dim(datExpr), "| IgAN:", sum(trait), "Control:", sum(trait == 0), "\n")

SOFT_POWER_PILOT <- 6

# ---- 2. 样本聚类与离群检查 ----
sampleTree <- hclust(dist(datExpr), method = "average")
A <- adjacency(t(datExpr), power = SOFT_POWER_PILOT, type = "unsigned")
k <- colSums(A) - 1
z.k <- (k - mean(k)) / sd(k)
cat("sample connectivity z.k:\n"); print(summary(z.k))
cat("samples with |z.k| > 2.5:", names(z.k)[abs(z.k) > 2.5], "\n")
write.csv(data.frame(GSM = names(z.k), Group = grp$Group[match(names(z.k), grp$GSM)],
                     connectivity = as.numeric(k), z.k = as.numeric(z.k)),
          file.path(out_dir, "sample_connectivity.csv"), row.names = FALSE)

keep <- names(z.k)[abs(z.k) <= 2.5]
cat("kept samples:", length(keep), "of", nrow(datExpr), "\n")
write.csv(data.frame(Removed_GSM = setdiff(colnames(expr), keep),
                     Reason = "sample connectivity z.k < -2.5"),
          file.path(out_dir, "removed_outlier_samples.csv"), row.names = FALSE)

datExpr <- datExpr[keep, , drop = FALSE]
grp <- grp[match(keep, grp$GSM), ]
trait <- as.numeric(grp$Group == "IgAN")
names(trait) <- grp$GSM
sampleTree <- hclust(dist(datExpr), method = "average")

draw_sample_tree <- function() {
  par(mar = c(7, 5, 3, 2))
  plot(sampleTree, labels = FALSE, xlab = "", sub = "",
       main = sprintf("Sample clustering (%d IgAN vs %d Control after outlier removal)",
                      sum(trait == 1), sum(trait == 0)),
       ylim = c(0, max(sampleTree$height) * 1.05))
  ord <- sampleTree$order
  labs <- sampleTree$labels[ord]
  cols <- ifelse(grp$Group[match(labs, grp$GSM)] == "IgAN", "#E64B35", "#4DBBD5")
  text(seq_along(ord), -max(sampleTree$height) * 0.02, labels = labs, srt = 90,
       adj = c(1, 0.5), xpd = TRUE, col = cols, cex = 0.65)
  legend("topright", legend = c("IgAN", "Control"), fill = c("#E64B35", "#4DBBD5"),
         border = NA, bty = "n", cex = 0.9)
}
pdf(file.path(out_dir, "Figure1D_A_sample_clustering.pdf"), width = 9, height = 5.5)
draw_sample_tree(); dev.off()
png(file.path(out_dir, "Figure1D_A_sample_clustering.png"), width = 9, height = 5.5, units = "in", res = 250)
draw_sample_tree(); dev.off()

# ---- 3. 软阈值选择 ----
powers <- c(1:10, seq(12, 20, by = 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers, networkType = "unsigned", verbose = 0)
sftTab <- sft$fitIndices[, c("Power", "SFT.R.sq", "slope", "mean.k.", "median.k.", "max.k.")]
colnames(sftTab) <- c("Power", "ScaleFreeR2", "Slope", "MeanConnectivity", "MedianConnectivity", "MaxConnectivity")
write.csv(sftTab, file.path(out_dir, "soft_threshold_table.csv"), row.names = FALSE)

idx_ok <- which(sftTab$ScaleFreeR2 >= 0.90)
SOFT_POWER <- if (length(idx_ok) > 0) min(sftTab$Power[idx_ok]) else sftTab$Power[which.max(sftTab$ScaleFreeR2)]
cat("\nSoft threshold power =", SOFT_POWER, "\n")

p_soft <- ggplot(sftTab, aes(Power, ScaleFreeR2)) +
  geom_point(size = 2.5, colour = "#E64B35") + geom_line(colour = "#E64B35") +
  geom_hline(yintercept = 0.90, linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = SOFT_POWER, linetype = "dotted", colour = "blue") +
  annotate("text", x = SOFT_POWER, y = 0.2, label = paste0("power = ", SOFT_POWER), colour = "blue", size = 3.5) +
  labs(title = "Scale independence", x = "Soft threshold (power)", y = "Scale free topology model fit (R^2)") +
  theme_bw(base_size = 11)
p_conn <- ggplot(sftTab, aes(Power, MeanConnectivity)) +
  geom_point(size = 2.5, colour = "#4DBBD5") + geom_line(colour = "#4DBBD5") +
  geom_vline(xintercept = SOFT_POWER, linetype = "dotted", colour = "blue") +
  labs(title = "Mean connectivity", x = "Soft threshold (power)", y = "Mean connectivity") +
  theme_bw(base_size = 11)
pdf(file.path(out_dir, "Figure1D_B_soft_threshold.pdf"), width = 9, height = 4.5)
gridExtra::grid.arrange(p_soft, p_conn, ncol = 2); dev.off()
png(file.path(out_dir, "Figure1D_B_soft_threshold.png"), width = 9, height = 4.5, units = "in", res = 250)
gridExtra::grid.arrange(p_soft, p_conn, ncol = 2); dev.off()

# ---- 4. 网络构建与模块识别 ----
net <- blockwiseModules(datExpr, power = SOFT_POWER,
                        networkType = "unsigned", TOMType = "unsigned",
                        minModuleSize = 30, reassignThreshold = 0,
                        mergeCutHeight = 0.25, deepSplit = 2,
                        numericLabels = TRUE, pamRespectsDendro = FALSE,
                        maxBlockSize = 15000, verbose = 3)
moduleLabels <- net$colors
moduleColors <- labels2colors(moduleLabels)
names(moduleColors) <- colnames(datExpr)
cat("\nModule sizes:\n"); print(table(moduleColors))

write.csv(data.frame(Symbol = colnames(datExpr), Module = moduleColors),
          file.path(out_dir, "gene_modules.csv"), row.names = FALSE)

pdf(file.path(out_dir, "Figure1D_C_gene_modules.pdf"), width = 10, height = 5.5)
plotDendroAndColors(net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]],
                    "Module colors", dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05,
                    main = "Gene clustering dendrogram and module colors")
dev.off()
png(file.path(out_dir, "Figure1D_C_gene_modules.png"), width = 10, height = 5.5, units = "in", res = 250)
plotDendroAndColors(net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]],
                    "Module colors", dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05,
                    main = "Gene clustering dendrogram and module colors")
dev.off()

# ---- 5. 模块-性状相关性 ----
MEs <- orderMEs(moduleEigengenes(datExpr, moduleColors)$eigengenes)
MEs <- MEs[, colnames(MEs) != "MEgrey"]
modNames <- sub("^ME", "", colnames(MEs))
nSamples <- nrow(datExpr)
modTrait <- data.frame(
  Module = modNames,
  Size = as.integer(table(moduleColors)[modNames]),
  Cor = NA_real_, P = NA_real_
)
for (i in seq_along(modNames)) {
  ct <- cor.test(MEs[[i]], trait, method = "pearson")
  modTrait$Cor[i] <- unname(ct$estimate)
  modTrait$P[i]   <- ct$p.value
}
modTrait$FDR <- p.adjust(modTrait$P, method = "BH")
modTrait <- modTrait[order(-abs(modTrait$Cor)), ]
write.csv(modTrait, file.path(out_dir, "module_trait_correlation.csv"), row.names = FALSE)
print(head(modTrait, 15), digits = 3)

corMat <- matrix(modTrait$Cor, ncol = 1, dimnames = list(modTrait$Module, "IgAN"))
textMat <- matrix(sprintf("%.2f (%.1e)", modTrait$Cor, modTrait$P), ncol = 1,
                  dimnames = list(modTrait$Module, "IgAN"))
myCol <- colorRampPalette(c("#3C5488", "white", "#E64B35"))(100)
for (ext in c("pdf", "png")) {
  if (ext == "pdf") pdf(file.path(out_dir, "Figure1D_D_module_trait.pdf"),
                        width = 4.5, height = max(4, 0.35 * nrow(modTrait) + 1.5))
  else png(file.path(out_dir, "Figure1D_D_module_trait.png"), width = 4.5,
           height = max(4, 0.35 * nrow(modTrait) + 1.5), units = "in", res = 250)
  pheatmap(corMat, color = myCol, breaks = seq(-1, 1, length.out = 101), cluster_rows = FALSE,
           cluster_cols = FALSE, display_numbers = textMat, fontsize_number = 7,
           main = "Module-trait relationships (IgAN)", angle_col = 0)
  dev.off()
}

cand <- modTrait[abs(modTrait$Cor) > 0.3 & modTrait$P < 0.05, ]
sel <- c(
  if (any(cand$Cor > 0)) cand$Module[cand$Cor > 0][which.max(cand$Cor[cand$Cor > 0])],
  if (any(cand$Cor < 0)) cand$Module[cand$Cor < 0][which.min(cand$Cor[cand$Cor < 0])]
)
cat("\nSelected modules:", paste(sel, collapse = ", "), "\n")
write.csv(modTrait[modTrait$Module %in% sel, ], file.path(out_dir, "selected_modules.csv"), row.names = FALSE)

# ---- 6. MM / GS ----
deg3 <- read.csv(resolve_input("step1_deg/DEGs3_intersection.csv"))
fag  <- read.csv(file.path(in_dir, "FerrDb_259.csv"))
fagSym <- unique(c(fag$Symbol, na.omit(fag$Official_Symbol)))
fagDeg <- intersect(deg3$Symbol, fagSym)
cat("DEGs3 intersection FAG:", paste(fagDeg, collapse = ", "), "\n")

gsAll <- data.frame(
  Symbol = colnames(datExpr),
  Module = moduleColors,
  GS = as.numeric(cor(datExpr, trait)),
  GS_P = as.numeric(corPvalueStudent(as.numeric(cor(datExpr, trait)), nSamples))
)
res_list <- list(); plist <- list()

for (m in sel) {
  genes <- colnames(datExpr)[moduleColors == m]
  MM <- as.numeric(cor(datExpr[, genes, drop = FALSE], MEs[[paste0("ME", m)]]))
  MM_P <- as.numeric(corPvalueStudent(MM, nSamples))
  df <- data.frame(Symbol = genes, Module = m, MM = MM, MM_P = MM_P,
                   GS = gsAll$GS[match(genes, gsAll$Symbol)],
                   GS_P = gsAll$GS_P[match(genes, gsAll$Symbol)])
  df$Pass_MM_GS <- abs(df$MM) > 0.8 & abs(df$GS) > 0.2
  res_list[[m]] <- df
  cat(sprintf("Module %s: %d genes | |MM|>0.8: %d | |GS|>0.2: %d | both: %d\n",
              m, nrow(df), sum(abs(df$MM) > 0.8), sum(abs(df$GS) > 0.2), sum(df$Pass_MM_GS)))
  df$Label <- ifelse(df$Symbol %in% fagDeg, df$Symbol, NA)
  cor_ann <- sprintf("cor = %.2f, p = %.2e", cor(df$MM, df$GS),
                     corPvalueStudent(cor(df$MM, df$GS), nrow(df)))
  p <- ggplot(df, aes(MM, GS)) +
    geom_point(aes(colour = Pass_MM_GS), size = 1.2, alpha = 0.6) +
    scale_colour_manual(values = c(`TRUE` = "#E64B35", `FALSE` = "#9ECAE1")) +
    geom_vline(xintercept = c(-0.8, 0.8), linetype = "dashed", colour = "grey30", linewidth = 0.3) +
    geom_hline(yintercept = c(-0.2, 0.2), linetype = "dashed", colour = "grey30", linewidth = 0.3) +
    geom_text_repel(aes(label = Label), size = 3, colour = "black", max.overlaps = Inf,
                    box.padding = 0.3, na.rm = TRUE) +
    annotate("text", x = min(df$MM), y = max(df$GS), label = cor_ann, hjust = 0, vjust = 1, size = 3.2) +
    labs(title = paste0("Module membership vs. gene significance (", m, " module, n=", nrow(df), ")"),
         x = paste0("Module membership in ", m, " module"),
         y = "Gene significance for IgAN") +
    theme_bw(base_size = 10) + theme(legend.position = "none", plot.title = element_text(size = 10))
  plist[[m]] <- p
  ggsave(file.path(out_dir, paste0("Figure1E_MM_GS_", m, ".pdf")), p, width = 5.8, height = 5)
  ggsave(file.path(out_dir, paste0("Figure1E_MM_GS_", m, ".png")), p, width = 5.8, height = 5, dpi = 300)
}

mmgs <- do.call(rbind, res_list)
write.csv(mmgs, file.path(out_dir, "selected_module_MM_GS_allgenes.csv"), row.names = FALSE)

if (length(plist) >= 2) {
  pdf(file.path(out_dir, "Figure1E_MM_GS_all_modules.pdf"), width = 11, height = 9)
  gridExtra::grid.arrange(grobs = plist, ncol = 2); dev.off()
  png(file.path(out_dir, "Figure1E_MM_GS_all_modules.png"), width = 11, height = 9, units = "in", res = 250)
  gridExtra::grid.arrange(grobs = plist, ncol = 2); dev.off()
}

modGenes <- mmgs[, c("Symbol", "Module", "MM", "MM_P", "GS", "GS_P", "Pass_MM_GS")]
write.csv(modGenes, file.path(out_dir, "IgAN_module_genes.csv"), row.names = FALSE)
write.csv(modGenes[modGenes$Pass_MM_GS, ], file.path(out_dir, "IgAN_module_genes_MMGSpass.csv"), row.names = FALSE)
cat("\nIgAN-related module genes:", nrow(modGenes), "\n")

saveRDS(list(net = net, moduleColors = moduleColors, MEs = MEs, trait = trait,
             modTrait = modTrait, selected = sel, modGenes = modGenes,
             sft = sft), file.path(out_dir, "wgcna_result.rds"))

record_history("step1b_wgcna",
  sprintf("WGCNA 完成（已跨平台校正 removeBatchEffect: batch=Dataset, design=~Group）：power=%d，保留 %d 样本；显著模块=%s；模块基因=%d",
          SOFT_POWER, length(keep), paste(sel, collapse = "/"), nrow(modGenes)))
cat("DONE step1b ->", out_dir, "\n")
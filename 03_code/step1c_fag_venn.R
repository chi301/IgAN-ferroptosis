# ============================================================
# step1c_fag_venn.R —— 三维 Venn 与 FAG 相关差异基因
# ------------------------------------------------------------
# 输入：DEGs3_intersection.csv、IgAN_module_genes.csv、FerrDb_259.csv
# 输出（04_results/step1_wgcna/）：Figure1F、FAG_related_DEGs_6genes.csv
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
record_session_info("step1c_fag_venn")

suppressPackageStartupMessages({
  library(VennDiagram)
  library(grid)
})

# ---- 1. 读取三个基因集合 ----
deg3 <- read.csv(resolve_input("step1_deg/DEGs3_intersection.csv"))
modg <- read.csv(resolve_input("step1_wgcna/IgAN_module_genes.csv"))
fag  <- read.csv(file.path(in_dir, "FerrDb_259.csv"))
fagMap <- unique(c(fag$Symbol, na.omit(fag$Official_Symbol)))

A <- unique(deg3$Symbol)
B <- unique(modg$Symbol)
C <- unique(fagMap)

nA <- length(A); nB <- length(B); nC <- length(C)
nAB <- length(intersect(A, B)); nAC <- length(intersect(A, C)); nBC <- length(intersect(B, C))
nABC <- length(Reduce(intersect, list(A, B, C)))
cat(sprintf("A(DEGs3)=%d B(module)=%d C(FAG)=%d AB=%d AC=%d BC=%d ABC=%d\n", nA, nB, nC, nAB, nAC, nBC, nABC))

fagDeg <- sort(Reduce(intersect, list(A, B, C)))
cat("FAG-related DEGs:", paste(fagDeg, collapse = ", "), "\n")

# ---- 2. 合并信息表 ----
m <- modg[match(fagDeg, modg$Symbol), ]
d <- deg3[match(fagDeg, deg3$Symbol), ]
f <- fag[match(fagDeg, fag$Official_Symbol), ]
idx <- which(is.na(f$Symbol))
if (length(idx) > 0) f[idx, ] <- fag[match(fagDeg[idx], fag$Symbol), ]
out <- data.frame(
  Symbol = fagDeg,
  Module = m$Module,
  MM = round(m$MM, 4), MM_P = m$MM_P, GS = round(m$GS, 4), GS_P = m$GS_P,
  Pass_MM_GS = m$Pass_MM_GS,
  logFC_GSE37460 = round(d$logFC_GSE37460, 4), P_GSE37460 = d$P_GSE37460, FDR_GSE37460 = d$FDR_GSE37460,
  logFC_GSE104948 = round(d$logFC_GSE104948, 4), P_GSE104948 = d$P_GSE104948, FDR_GSE104948 = d$FDR_GSE104948,
  Direction = d$direction,
  FerrDb_Role = f$Role
)
out <- out[order(out$Module, -abs(out$GS)), ]
write.csv(out, file.path(out_dir, "FAG_related_DEGs_6genes.csv"), row.names = FALSE)
print(out, digits = 3)

# ---- 3. 三维 Venn 图（Figure 1F）----
draw_venn <- function() {
  grid.newpage()
  g <- draw.triple.venn(
    area1 = nA, area2 = nB, area3 = nC,
    n12 = nAB, n23 = nBC, n13 = nAC, n123 = nABC,
    category = c("DEGs3", "IgAN module genes", "FAG (259)"),
    fill = c("#F39B7F", "#91D1C2", "#8491B4"), alpha = c(0.55, 0.55, 0.55),
    lty = "blank", cex = 1.35, cat.cex = 1.1,
    cat.col = c("#B03A2E", "#1F7A6D", "#34496B"),
    scaled = FALSE, euler.d = FALSE, margin = 0.10,
    cat.pos = c(0, 0, 180), cat.dist = c(0.06, 0.06, 0.06)
  )
  grid.draw(g)
  grid.text(sprintf("DEGs3 (%d) & Module genes (%d) & FAG (%d) = %d", nA, nB, nC, nABC),
            x = 0.5, y = 0.04, gp = gpar(fontsize = 11))
}
pdf(file.path(out_dir, "Figure1F_venn_DEGs3_module_FAG.pdf"), width = 7, height = 6.2)
draw_venn(); dev.off()
png(file.path(out_dir, "Figure1F_venn_DEGs3_module_FAG.png"), width = 7, height = 6.2, units = "in", res = 300)
draw_venn(); dev.off()

# ---- 4. 摘要 ----
sink(file.path(out_dir, "step1_wgcna_summary.txt"))
cat("Step 1b/1c summary: WGCNA and FAG-related DEGs\n")
cat("Cross-platform correction: limma::removeBatchEffect(batch=Dataset, design=~Group) applied before WGCNA\n")
cat("FAG-related DEGs (", nABC, "): ", paste(fagDeg, collapse = ", "), "\n", sep = "")
cat("Overlap: DEGs3∩module=", nAB, ", DEGs3∩FAG=", nAC, ", module∩FAG=", nBC, ", 3-way=", nABC, "\n", sep = "")
sink()

record_history("step1c_fag_venn",
  sprintf("三维 Venn 完成：DEGs3(%d) ∩ 模块(%d) ∩ FAG(%d) = %d：%s",
          nA, nB, nC, nABC, paste(fagDeg, collapse = ",")))
cat("DONE step1c ->", out_dir, "\n")
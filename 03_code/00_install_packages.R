# ============================================================
# 00_install_packages.R —— 一次性安装本项目所需的 R 包（只需跑一次）
# 用法：在 R 控制台运行：
#   source("C:/Users/17896/Desktop/IgAN_Project_rerun/03_code/00_install_packages.R")
# ============================================================

# 1) CRAN 镜像（国内可用清华/中科大镜像，下载更快）
options(repos = c(CRAN = "https://mirrors.ustc.edu.cn/CRAN/"))

# 2) CRAN 包
cran_pkgs <- c(
  "ggplot2", "ggrepel", "pheatmap", "RColorBrewer", "gridExtra",
  "VennDiagram", "randomForest", "e1071", "DALEX", "pROC", "scales"
)
for (p in cran_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}

# 3) Bioconductor 包
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
bioc_pkgs <- c("limma", "WGCNA", "clusterProfiler", "org.Hs.eg.db", "mboost")
for (p in bioc_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, ask = FALSE, update = FALSE)
}

# 4) 检查
need <- c("limma", "WGCNA", "clusterProfiler", "org.Hs.eg.db", "ggplot2",
          "ggrepel", "pheatmap", "RColorBrewer", "gridExtra", "VennDiagram",
          "randomForest", "e1071", "mboost", "DALEX", "pROC", "scales")
ok <- sapply(need, requireNamespace, quietly = TRUE)
print(ok)
if (all(ok)) cat("全部安装完成，可以运行 RUN_ME.R 了！\n") else
  cat("还缺：", paste(names(ok)[!ok], collapse = ", "), "\n")
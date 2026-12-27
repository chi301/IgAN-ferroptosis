IgAN 项目 R 分析代码 —— 运行说明（重跑版）
==================================================
一、环境要求
  R >= 4.2（Windows），推荐 RStudio。
  需要 R 包：limma, WGCNA, clusterProfiler, org.Hs.eg.db, ggplot2, ggrepel,
    pheatmap, RColorBrewer, gridExtra, VennDiagram, randomForest, e1071,
    mboost, DALEX, pROC, scales
  安装（只需一次）：source("03_code/00_install_packages.R")

二、如何运行
  在 RStudio 控制台执行：
    setwd("C:/Users/17896/Desktop/IgAN_Project_rerun")
    source("RUN_ME.R")
  运行结束结果在 04_results/ 下：
    step1_deg / step1_wgcna / step1_enrich / step2_ml / step3_validation / run_history

  也可以单独运行某一步（需保证前面的步骤已跑过）：
    setwd("C:/Users/17896/Desktop/IgAN_Project_rerun")
    source("03_code/step2_ml.R")

三、脚本顺序与作用
  RUN_ME.R                一键入口（按序调用下列 7 个脚本）
  00_history_utils.R      运行历史记录、输入路径查找（被其他脚本 source）
  step1_analysis.R        limma 差异分析 + 火山图/热图 + DEGs3（Figure 1A-1C）
  step1b_wgcna.R          WGCNA 共表达模块（Figure 1D-1E）
  step1c_fag_venn.R       三维 Venn → 6 个 FAG 相关差异基因（Figure 1F）
  step1d_go_kegg.R        GO（BP/CC/MF）与 KEGG 富集
  step1e_enrich_figures.R GO/KEGG 富集气泡图（Figure 1G）
  step2_ml.R              RF / SVM-RFE / GLM + DALEX + 关键基因（Figure 3）
  step3_validation.R      ROC + Wilcoxon 验证（Figure 4）

四、说明
  * 所有输出写入本文件夹 04_results/ 对应子目录，不覆盖原始数据。
  * KEGG 富集优先读 04_results/step1_enrich/KEGG_allterms.csv 缓存（无需联网）；
    删除该缓存才会在线获取。
  * 随机种子固定，重复运行结果一致。

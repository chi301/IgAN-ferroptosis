IgAN 铁死亡项目 —— 重跑版（可自己用 R 运行）说明
================================================================

本文件夹是原项目 IgAN_Project 的独立副本，专门改造成了“自己用 R 就能一键重跑”的版本：
  * 所有 R 代码只依赖本文件夹内的相对路径（PROJECT_DIR 自动定位）；
  * 新生成的所有结果都写入本文件夹的 04_results/ 下（各 step 子目录）；
  * 不会改动原 IgAN_Project 里的任何文件，也不依赖它。

目录结构
--------
  RUN_ME.R                 ← 一键运行入口（运行这一个即可）
  01_plan/                 原方案文档（只读参考）
  02_raw_data/             输入数据（只读，勿改）
  03_code/                 分析脚本
      00_install_packages.R   一次安装全部 R 包
      00_history_utils.R      运行记录工具（被其他脚本 source）
      step1_analysis.R        limma 差异分析 + 火山图/热图/Venn（图1A-1C）
      step1b_wgcna.R          WGCNA 共表达模块（图1D-1E）
      step1c_fag_venn.R       三维 Venn → 6 个 FAG 相关差异基因（图1F）
      step1d_go_kegg.R        GO / KEGG 富集
      step1e_enrich_figures.R 富集气泡图（图1G）
      step2_ml.R              RF / SVM-RFE / GLM + DALEX（图3）
      step3_validation.R      ROC + Wilcoxon 验证（图4）
  04_results/              新结果输出目录（运行后自动填充）
      step1_deg/  step1_wgcna/  step1_enrich/  step2_ml/  step3_validation/  run_history/
  05_report/               原报告文档（只读参考）

怎么运行（三步）
----------------
第 1 步：安装 R 包（只需一次，需联网）
  在 RStudio 控制台执行：
    setwd("C:/Users/17896/Desktop/IgAN_Project_rerun")
    source("03_code/00_install_packages.R")

第 2 步：一键运行全流程
  在 RStudio 控制台执行：
    setwd("C:/Users/17896/Desktop/IgAN_Project_rerun")
    source("RUN_ME.R")
  （或直接用 RStudio 打开 RUN_ME.R 点右上角 Source）

第 3 步：查看结果
  运行完看 04_results/ 下各子目录，还有 04_results/run_history/analysis_history.log。

也可以分步运行（调试/只看某一步时）：
    setwd("C:/Users/17896/Desktop/IgAN_Project_rerun")
    source("03_code/step1_analysis.R")
    source("03_code/step1b_wgcna.R")
    ... 按顺序执行即可

注意事项
--------
1. 环境：R >= 4.2（Windows 已验证）。若要装到自定义包库，可先手动 .libPaths(...)。
   注：step1b_wgcna.R 中合并后的表达矩阵经 limma::removeBatchEffect 校正
   （batch=Dataset, design=~Group）后用于 WGCNA。
2. KEGG 富集：04_results/step1_enrich/KEGG_allterms.csv 已预置一份 KEGG 结果缓存，
   脚本会优先直接读取它（不需要联网）；若删掉该文件，则需要联网重新获取。
3. 所有随机过程（随机森林、交叉验证）都固定了随机种子，重复运行结果一致。
4. step2_ml / step3_validation 依赖前一步输出；按 RUN_ME.R 的顺序跑即可。
5. 原始数据在 02_raw_data/，脚本按文件名读取，请保持文件名不变。

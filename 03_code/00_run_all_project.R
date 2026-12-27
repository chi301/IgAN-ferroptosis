# ============================================================
# 00_run_all_project.R —— 旧入口（兼容用）：转发到项目根目录 RUN_ME.R
# ------------------------------------------------------------
# 推荐直接在项目根目录运行 RUN_ME.R，本文件仅为兼容保留。
# 用法（项目根目录下）：
#   source("03_code/00_run_all_project.R")
# ============================================================

if (!exists("PROJECT_DIR")) {
  # 若在 RStudio 中 source 本文件，取脚本所在目录的上一级；否则用当前目录
  of <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  PROJECT_DIR <- if (!is.null(of)) normalizePath(file.path(dirname(of), ".."), winslash = "/") else normalizePath(getwd(), winslash = "/")
  assign("PROJECT_DIR", PROJECT_DIR, envir = .GlobalEnv)
}
source(file.path(PROJECT_DIR, "RUN_ME.R"))
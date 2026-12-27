# ============================================================
# 00_history_utils.R —— IgAN 分析 运行记录 / 路径工具
# ------------------------------------------------------------
# 说明：本脚本提供 3 个工具函数，被其他分析脚本调用。
#       运行前请在 R 控制台设置 PROJECT_DIR（见 RUN_ME.R）。
# ============================================================

# ---- 可选：添加自定义 R 包库路径（一般不需要）----
# 如果你把所有 R 包装在非默认路径，取消下面这行的注释并填写实际路径：
# .libPaths(c("你的R包路径", .libPaths()))

# ---- 函数 1：记录运行历史 ----
record_history <- function(script, note = "") {
  hist_dir <- file.path(get("PROJECT_DIR", envir = .GlobalEnv), "04_results", "run_history")
  dir.create(hist_dir, recursive = TRUE, showWarnings = FALSE)
  
  log_file <- file.path(hist_dir, "analysis_history.log")
  stamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  line <- sprintf("[%s] script=%s | %s\n", stamp, script, note)
  
  cat(line, file = log_file, append = TRUE)
  cat(line, file = file.path(hist_dir, paste0(script, "_latest.log")), append = TRUE)
  cat(line)
  invisible(line)
}

# ---- 函数 2：保存 R 环境信息（版本 / 包 / 库路径）----
record_session_info <- function(script) {
  hist_dir <- file.path(get("PROJECT_DIR", envir = .GlobalEnv), "04_results", "run_history")
  dir.create(hist_dir, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(hist_dir, paste0(script, "_sessionInfo.txt"))
  writeLines(c(
    paste("time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    paste("R version:", R.version.string),
    paste("libPaths:", paste(.libPaths(), collapse = " ; ")),
    capture.output(sessionInfo())
  ), f)
}

# ---- 函数 3：查找输入文件（先在 04_results 找，再在 02_raw_data 找）----
resolve_input <- function(rel) {
  pd <- get("PROJECT_DIR", envir = .GlobalEnv)
  # 1) 尝试 04_results/rel
  cand <- file.path(pd, "04_results", rel)
  if (file.exists(cand)) return(cand)
  # 2) 尝试 02_raw_data/rel（去掉子目录前缀）
  cand2 <- file.path(pd, "02_raw_data", basename(rel))
  if (file.exists(cand2)) return(cand2)
  # 3) 递归搜索
  hit <- list.files(pd, pattern = paste0("^", basename(rel), "$"), recursive = TRUE, full.names = TRUE)
  if (length(hit) > 0) return(hit[1])
  stop("找不到文件：", rel)
}

cat("[00_history_utils] 已加载。PROJECT_DIR =", get("PROJECT_DIR", envir = .GlobalEnv), "\n")
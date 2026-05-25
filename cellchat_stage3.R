#!/usr/bin/env Rscript

# ================================================================================
# Stage 3: 计算通讯概率和网络分析（分组分析版）
# 分别对low和high组进行计算
# ================================================================================

# 加载配置文件
source("config.R")

library(CellChat)

cat("========================================\n")
cat("Stage 3: 通讯概率计算\n")
cat("     (分组分析: low vs high)\n")
cat("========================================\n\n")

# === 加载汇总信息 ===
cat("=== 加载 Stage 1 结果 ===\n")

stage1_path <- get_stage_path("stage1")
stage1_info <- readRDS(file.path(stage1_path, "stage1_info.rds"))
groups_to_analyze <- stage1_info$groups
group_sizes <- stage1_info$group_sizes
cat("分组:", paste(groups_to_analyze, collapse = ", "), "\n")

# === 对每个分组进行通讯概率计算 ===
for (grp in groups_to_analyze) {
  cat(paste("\n--- 处理", grp, "组 ---\n"))

  # 检查上一阶段是否存在
  stage2_group_path <- get_stage_path("stage2", grp)
  input_file <- file.path(stage2_group_path, paste0("cellchat_", grp, ".rds"))
  if (!file.exists(input_file)) {
    cat(paste("  [!] 找不到输入文件，跳过\n"))
    next
  }

  cellchat <- readRDS(input_file)
  groupSize <- group_sizes[[grp]]

  cat(paste("  细胞类型数:", length(levels(cellchat@idents)), "\n"))
  cat(paste("  Signaling genes:", nrow(cellchat@data.signaling), "\n"))

  if (nrow(cellchat@data.signaling) == 0) {
    cat("  [!] 没有 signaling genes，跳过\n")
    next
  }

  # 计算通讯概率 - 尝试多种方法
  cat("  计算通讯概率...\n")

  result <- tryCatch({
    cat("    方法1: 标准方法\n")
    cellchat <- computeCommunProb(cellchat, raw.use = FALSE, population.size = TRUE)
    list(cellchat = cellchat, method = 1)
  }, error = function(e) {
    NULL
  })

  if (is.null(result)) {
    result <- tryCatch({
      cat("    方法2: 使用原始表达数据\n")
      cellchat <- computeCommunProb(cellchat, raw.use = TRUE)
      list(cellchat = cellchat, method = 2)
    }, error = function(e2) {
      NULL
    })
  }

  if (is.null(result)) {
    cat("    方法3: 简化参数\n")
    result <- tryCatch({
      cellchat <- computeCommunProb(cellchat)
      list(cellchat = cellchat, method = 3)
    }, error = function(e3) {
      cat(paste("  [!] 所有方法失败:", e3$message, "\n"))
      NULL
    })
  }

  if (is.null(result)) {
    next
  }

  cellchat <- result$cellchat
  cat(paste("  ✓ 通讯概率计算完成 (方法", result$method, ")\n"))

  # 过滤
  tryCatch({
    cellchat <- filterCommunication(cellchat, min.cells = 10)
    cat("  ✓ 过滤完成\n")
  }, error = function(e) {
    tryCatch({
      cellchat <- filterCommunication(cellchat, minCells = 10)
      cat("  ✓ 过滤完成\n")
    }, error = function(e2) {
      cat("  [!] 过滤跳过\n")
    })
  })

  # 提取 L-R 对
  stage3_group_path <- get_stage_path("stage3", grp)
  df.net <- tryCatch({
    df <- subsetCommunication(cellchat)
    if (nrow(df) > 0) {
      write.csv(df, file.path(stage3_group_path, "net_lr.csv"), row.names = FALSE)
      cat(paste("  ✓ L-R 结果已保存 (", nrow(df), "个)\n"))
    }
    df
  }, error = function(e) {
    cat(paste("  [!] L-R 提取失败:", e$message, "\n"))
    data.frame()
  })

  # 通路分析
  tryCatch({
    cellchat <- computeCommunProbPathway(cellchat)
    df.netp <- subsetCommunication(cellchat, slot.name = "netP")
    if (nrow(df.netp) > 0) {
      write.csv(df.netp, file.path(stage3_group_path, "net_pathway.csv"), row.names = FALSE)
      cat(paste("  ✓ 通路结果已保存 (", nrow(df.netp), "条)\n"))
    }
  }, error = function(e) {
    cat(paste("  [!] 通路分析失败:", e$message, "\n"))
  })

  # 汇总网络
  tryCatch({
    cellchat <- aggregateNet(cellchat)
    cat("  ✓ 网络汇总完成\n")
  }, error = function(e) {
    cat(paste("  [!] 网络汇总失败:", e$message, "\n"))
  })

  # 保存
  output_file <- file.path(stage3_group_path, paste0("cellchat_", grp, ".rds"))
  saveRDS(cellchat, output_file)
  cat(paste("  ✓ 已保存:", output_file, "\n"))

  # 保存该组的关键信息
  group_info <- list(
    groupSize = groupSize,
    nInteractions = ifelse(is.data.frame(df.net), nrow(df.net), 0),
    nPathways = ifelse(!is.null(cellchat@netP$pathways), length(cellchat@netP$pathways), 0)
  )
  saveRDS(group_info, file.path(stage3_group_path, paste0("info_", grp, ".rds")))
}

# === 保存汇总信息 ===
stage3_info <- list(
  groups = groups_to_analyze
)
stage3_path <- get_stage_path("stage3")
saveRDS(stage3_info, file.path(stage3_path, "stage3_info.rds"))

cat("\n====================\n")
cat("Stage 3 完成!\n")
cat("====================\n")
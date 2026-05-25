#!/usr/bin/env Rscript

# ================================================================================
# Stage 2: 数据预处理 - 鉴定过表达基因和相互作用（分组分析版）
# 分别对low和high组进行处理
# ================================================================================

# 加载配置文件
source("config.R")

library(CellChat)

cat("========================================\n")
cat("Stage 2: 数据预处理\n")
cat("     (分组分析: low vs high)\n")
cat("========================================\n\n")

# === 加载汇总信息 ===
cat("=== 加载 Stage 1 结果 ===\n")

stage1_path <- get_stage_path("stage1")
stage1_info <- readRDS(file.path(stage1_path, "stage1_info.rds"))
groups_to_analyze <- stage1_info$groups
cat("分组:", paste(groups_to_analyze, collapse = ", "), "\n")

# === 对每个分组进行数据预处理 ===
for (grp in groups_to_analyze) {
  cat(paste("\n--- 处理", grp, "组 ---\n"))

  # 检查上一阶段是否存在
  stage1_group_path <- get_stage_path("stage1", grp)
  input_file <- file.path(stage1_group_path, paste0("cellchat_", grp, ".rds"))
  if (!file.exists(input_file)) {
    cat(paste("  [!] 找不到输入文件，跳过\n"))
    next
  }

  cellchat <- readRDS(input_file)

  cat(paste("  细胞类型数:", length(unique(cellchat@idents)), "\n"))

  # 1. 提取 Signaling Genes
  cat("  提取 Signaling Genes...\n")
  cellchat <- subsetData(cellchat)
  cat(paste("    提取到", nrow(cellchat@data.signaling), "个 signaling genes\n"))

  # 2. 鉴定过表达基因
  cat("  鉴定过表达基因...\n")
  cellchat <- identifyOverExpressedGenes(cellchat, do.fast = FALSE)
  cat("    完成\n")

  # 3. 鉴定过表达相互作用
  cat("  鉴定过表达相互作用...\n")
  cellchat <- identifyOverExpressedInteractions(cellchat)
  cat("    完成\n")

  # 4. 尝试 PPI 投射
  if (exists("projectData")) {
    cat("  投射到 PPI 网络...\n")
    cellchat <- projectData(cellchat, PPI.human)
    cat("    完成\n")
  }

  # 保存
  output_path <- get_stage_path("stage2", grp)
  output_file <- file.path(output_path, paste0("cellchat_", grp, ".rds"))
  saveRDS(cellchat, output_file)
  cat(paste("  ✓ 已保存:", output_file, "\n"))
}

# === 保存汇总信息 ===
stage2_info <- list(
  groups = groups_to_analyze
)
stage2_path <- get_stage_path("stage2")
saveRDS(stage2_info, file.path(stage2_path, "stage2_info.rds"))

cat("\n====================\n")
cat("Stage 2 完成!\n")
cat("====================\n")
#!/usr/bin/env Rscript

# ================================================================================
# Stage 5: 保存最终结果和报告（分组比较版）
# ================================================================================

# 加载配置文件
source("config.R")

library(CellChat)

cat("========================================\n")
cat("Stage 5: 保存结果和报告\n")
cat("     (分组比较: low vs high)\n")
cat("========================================\n\n")

# === 加载所有阶段结果 ===
cat("=== 加载分析结果 ===\n")

stage1_path <- get_stage_path("stage1")
stage3_path <- get_stage_path("stage3")

stage1_info <- readRDS(file.path(stage1_path, "stage1_info.rds"))
stage3_info <- readRDS(file.path(stage3_path, "stage3_info.rds"))

groups_to_analyze <- stage1_info$groups

# 加载各组数据
cellchat_list <- list()
group_info_list <- list()

for (grp in groups_to_analyze) {
  stage3_group_path <- get_stage_path("stage3", grp)
  cellchat_file <- file.path(stage3_group_path, paste0("cellchat_", grp, ".rds"))
  info_file <- file.path(stage3_group_path, paste0("info_", grp, ".rds"))

  if (file.exists(cellchat_file)) {
    cellchat_list[[grp]] <- readRDS(cellchat_file)
  }
  if (file.exists(info_file)) {
    group_info_list[[grp]] <- readRDS(info_file)
  }
}

# === 1. 保存各组 CellChat 对象 ===
cat("\n=== 1. 保存 CellChat 对象 ===\n")

stage5_path <- get_stage_path("stage5")

for (grp in groups_to_analyze) {
  if (!is.null(cellchat_list[[grp]])) {
    output_file <- file.path(stage5_path, paste0("cellchat_", grp, "_final.rds"))
    saveRDS(cellchat_list[[grp]], output_file)
    cat(paste("  ✓", grp, "组已保存\n"))
  }
}

# === 2. 生成比较报告 ===
cat("\n=== 2. 生成比较报告 ===\n")

report_file <- file.path(stage5_path, "comparison_report.txt")
sink(report_file)

cat("========================================\n")
cat("Astrocytes CellChat 分组比较分析报告\n")
cat("========================================\n\n")

cat("分析目的:\n")
cat("  比较 low 和 high 两组之间的细胞通讯差异\n\n")

cat("各组概况:\n")
for (grp in groups_to_analyze) {
  cat(paste("\n---", grp, "组 ---\n"))

  if (!is.null(group_info_list[[grp]])) {
    cat(paste("  细胞类型数:", length(stage1_info$cellTypeNames[[grp]]), "\n"))
    cat(paste("  细胞类型:", paste(stage1_info$cellTypeNames[[grp]], collapse = ", "), "\n"))
    cat(paste("  通讯相互作用数:", group_info_list[[grp]]$nInteractions, "\n"))
    cat(paste("  信号通路数:", group_info_list[[grp]]$nPathways, "\n"))
  }
}

cat("\n\n组间比较:\n")
cat(paste("  low 相互作用数:", group_info_list[["low"]]$nInteractions, "\n"))
cat(paste("  high 相互作用数:", group_info_list[["high"]]$nInteractions, "\n"))
cat(paste("  差异:", group_info_list[["low"]]$nInteractions - group_info_list[["high"]]$nInteractions, "\n"))

cat("\n\n通路比较:\n")
cat(paste("  low 通路数:", group_info_list[["low"]]$nPathways, "\n"))
cat(paste("  high 通路数:", group_info_list[["high"]]$nPathways, "\n"))

# 找出各组特有的通路
if (!is.null(cellchat_list[["low"]]@netP$pathways) &&
    !is.null(cellchat_list[["high"]]@netP$pathways)) {

  low_pw <- cellchat_list[["low"]]@netP$pathways
  high_pw <- cellchat_list[["high"]]@netP$pathways

  cat("\n  共同通路:\n")
  common_pw <- intersect(low_pw, high_pw)
  cat(paste("   ", length(common_pw), "条\n"))

  if (length(common_pw) > 0) {
    cat(paste("   ", paste(head(common_pw, 10), collapse = ", "), "\n"))
  }

  cat("\n  low 特有通路:\n")
  low_only <- setdiff(low_pw, high_pw)
  cat(paste("   ", length(low_only), "条\n"))

  cat("\n  high 特有通路:\n")
  high_only <- setdiff(high_pw, low_pw)
  cat(paste("   ", length(high_only), "条\n"))
}

cat("\n\n分析时间:\n")
cat(paste("  ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n"))

cat("========================================\n")
cat("分析完成\n")
cat("========================================\n")

sink()

cat(paste("✓ 报告已保存:", report_file, "\n"))

# === 3. 输出文件汇总 ===
cat("\n=== 3. 输出文件汇总 ===\n")

cat("结果目录:\n")
for (grp in groups_to_analyze) {
  cat(paste("  - ", file.path(output_config$output_root, output_config$stage_dirs$stage5, paste0("cellchat_", grp, "_final.rds")), "\n"))
}
cat(paste("  - ", file.path(output_config$output_root, output_config$stage_dirs$stage5, "comparison_report.txt"), "\n"))

stage4_comparison_path <- file.path(output_config$output_root, output_config$stage_dirs$stage4, "comparison")
cat(paste("  - ", file.path(stage4_comparison_path, "group_comparison.csv"), "\n"))

cat("\n可视化结果:\n")
cat(paste("  - ", stage4_comparison_path, "/: 组间对比图\n"))
for (grp in groups_to_analyze) {
  stage4_group_path <- file.path(output_config$output_root, output_config$stage_dirs$stage4, grp)
  cat(paste("  - ", stage4_group_path, "/: ", grp, "组图表\n"))
}

cat("\n====================\n")
cat("全部分析完成!\n")
cat("====================\n")
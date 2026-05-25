#!/usr/bin/env Rscript

# ================================================================================
# Stage 1: 数据加载、预处理和CellChat对象创建（分组分析版）
# 分别对low和high组创建CellChat对象
# ================================================================================

# 加载配置文件
source("config.R")

library(Seurat)
library(CellChat)
library(dplyr)

cat("========================================\n")
cat("Stage 1: 数据加载与CellChat对象创建\n")
cat("     (分组分析: low vs high)\n")
cat("========================================\n\n")

# 创建输出目录
create_output_dirs()

# === 配置参数 ===
group_by_col <- input_config$celltype_column  # 使用注释的细胞类型
groups_to_analyze <- input_config$groups_to_analyze

# === 1. 加载数据 ===
cat("=== 1. 加载数据 ===\n")

# 检查输入文件是否存在
input_file <- input_config$seurat_object_path
if (!file.exists(input_file)) {
  cat(paste("[!] 错误: 输入文件不存在:", input_file, "\n"))
  cat("请在 config.R 中正确设置 seurat_object_path 参数\n")
  stop("输入文件不存在")
}

obj <- readRDS(input_file)
cat(paste("总细胞数:", ncol(obj), "\n"))
cat(paste("基因数:", nrow(obj), "\n"))

cat("\n基因示例 (前10个):\n")
print(head(rownames(obj), 10))

cat("\nMeta 数据列:\n")
print(colnames(obj@meta.data))

if (group_by_col %in% colnames(obj@meta.data)) {
  cat(paste("\n✓ 发现分组列:", group_by_col, "\n"))
  cat("分组分布:\n")
  print(table(obj@meta.data[[group_by_col]]))
} else {
  cat("\n[!] 未找到分组列\n")
}

# # === 2. 添加分组信息 ===
# cat("\n=== 2. 添加分组信息 ===\n")

# metadata <- read.csv('/public/home/wangdaoqiu/scRNAseq2026/HPA/metadata.csv',
#                      stringsAsFactors = FALSE)

# # 使用样本名与 metadata$filename 对齐
# sample_key <- NULL
# if ("rawName" %in% colnames(obj@meta.data)) {
#   sample_key <- obj@meta.data$rawName
# } else if ("orig.ident" %in% colnames(obj@meta.data)) {
#   sample_key <- paste0("25100058_", obj@meta.data$orig.ident)
# } else {
#   stop("在 Seurat metadata 中找不到 rawName 或 orig.ident，无法匹配 metadata")
# }

# 使用RDS文件中已有的group列（无需外部metadata）
group_col <- input_config$group_column
cat(paste("\n使用RDS文件中已有的", group_col, "列\n"))

if (group_col %in% colnames(obj@meta.data)) {
  cat(paste("\n", group_col, "列值分布:\n"))
  print(table(obj@meta.data[[group_col]], useNA = "ifany"))
  
  for (grp in groups_to_analyze) {
    cat(paste(grp, ":", sum(obj@meta.data[[group_col]] == grp, na.rm = TRUE), "细胞\n"))
  }
} else {
  cat(paste("[!] 错误: 未找到", group_col, "列\n"))
  stop(paste("metadata 中缺少", group_col, "列"))
}

# # === 3. 筛选 mPFC 和 Ileum 组织 ===
# cat("\n=== 3. 筛选 mPFC 和 Ileum 组织 ===\n")

# tissue_to_analyze <- c("mPFC", "ileum")
# cat(paste("筛选组织:", tissue_to_analyze, "\n"))

# cat(paste("筛选前总细胞数:", ncol(obj), "\n"))
# cat("组织分布:\n")
# tissue_table <- table(obj@meta.data$tissue, useNA = "ifany")
# print(tissue_table)

# # 检查目标组织是否存在
# missing_tissues <- tissue_to_analyze[!(tissue_to_analyze %in% names(tissue_table))]
# if (length(missing_tissues) > 0) {
#   cat(paste("\n[!] 警告: 未找到组织 '", paste(missing_tissues, collapse = "', '"), "'\n"))
#   cat("可用的组织:\n")
#   print(names(tissue_table))
#   stop(paste("组织 '", paste(missing_tissues, collapse = "', '"), "' 不存在"))
# }

# # 筛选 ADR 和 Ileum   组织
# cat(paste("\n开始筛选:", tissue_to_analyze, "组织...\n"))
# obj <- subset(obj, subset = tissue %in% tissue_to_analyze)
# cat(paste("筛选后细胞数:", ncol(obj), "\n"))

# if (ncol(obj) < 10) {
#   cat(paste("[!] ", tissue_to_analyze, " 组织细胞数太少，无法继续分析\n"))
#   stop(paste("组织 '", tissue_to_analyze, "' 组织细胞数不足"))
# }

# === 4. 分别创建分组的 CellChat 对象 ===
cat("\n=== 4. 分别创建 CellChat 对象 ===\n")

group_sizes <- list()
cellchat_objects <- list()

for (grp in groups_to_analyze) {
  cat(paste("\n--- 处理", grp, "组 ---\n"))

  # 筛选该组的细胞
  obj_subset <- subset(obj, subset = get(group_col) == grp)
  cat(paste("  细胞数:", ncol(obj_subset), "\n"))

  if (ncol(obj_subset) < 10) {
    cat(paste("  [!] 细胞数太少，跳过\n"))
    next
  }

  # 检查细胞类型
  cat("  细胞类型分布:\n")
  print(table(obj_subset@meta.data[[group_by_col]]))

  # 创建 CellChat 对象
  cell_types <- as.character(obj_subset@meta.data[[group_by_col]])
  has_letter_prefix <- grepl("^[A-Za-z]+\\d+$", cell_types)

  if (all(has_letter_prefix)) {
    cat("  ✓ 细胞类型标签格式正确\n")
  } else if (any(grepl("^\\d+$", cell_types))){
    cat("  修复纯数字标签...\n")
    cell_types_fixed <- paste0("Cluster_", cell_types)
    obj_subset@meta.data[[group_by_col]] <- cell_types_fixed
  }

  cellchat <- createCellChat(object = obj_subset, group.by = group_by_col)

  cat(paste("  ✓ CellChat 对象创建成功\n"))
  cat(paste("  细胞类型数:", length(unique(cellchat@idents)), "\n"))
  cat("  细胞类型列表:\n")
  print(levels(cellchat@idents))

  # 添加分组信息
  if ("tissue" %in% colnames(obj_subset@meta.data)) {
    cellchat <- addMeta(cellchat, meta = obj_subset@meta.data[, "tissue", drop = FALSE],
                        meta.name = "tissue")
    cat("  ✓ 已添加组织信息\n")
  }

  groupSize <- as.numeric(table(cellchat@idents))
  cat("  各亚型细胞数:\n")
  print(groupSize)

  # 加载数据库
  CellChatDB <- CellChatDB.human
  cellchat@DB <- CellChatDB

  CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling")
  cellchat@DB <- CellChatDB.use

  # 保存
  output_path <- get_stage_path("stage1", grp)
  output_file <- file.path(output_path, paste0("cellchat_", grp, ".rds"))
  saveRDS(cellchat, output_file)
  cat(paste("  ✓ 已保存:", output_file, "\n"))

  group_sizes[[grp]] <- groupSize
  cellchat_objects[[grp]] <- cellchat
}

# === 5. 保存汇总信息 ===
cat("\n=== 5. 保存汇总信息 ===\n")

stage1_info <- list(
  groups = groups_to_analyze,
  group_sizes = group_sizes,
  nCellTypes = sapply(cellchat_objects, function(x) length(unique(x@idents))),
  cellTypeNames = lapply(cellchat_objects, function(x) levels(x@idents))
)

saveRDS(stage1_info, paste0("./results_", stage, "/stage1_info.rds"))
cat("✓ 汇总信息已保存\n")

cat("\n====================\n")
cat("Stage 1 完成!\n")
cat("====================\n")
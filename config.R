# ================================================================================
# CellChat 分析配置文件
# 请根据您的数据路径修改以下参数
# ================================================================================

# === 输入数据配置 ===
input_config <- list(
  # 输入 Seurat 对象路径（请修改为您的数据路径）
  seurat_object_path = "./data/brain_ileum_manual_annotated.rds",
  
  # 细胞类型注释列名
  celltype_column = "manual_celltype",
  
  # 分组列名
  group_column = "group",
  
  # 待比较的分组
  groups_to_analyze = c("low", "high")
)

# === 分析参数配置 ===
analysis_config <- list(
  # 过滤阈值
  min_cells_filter = 10,
  
  # CellChat 数据库类型
  database_type = "Secreted Signaling",
  
  # 是否使用 PPI 投射
  use_ppi_projection = TRUE
)

# === 输出配置 ===
output_config <- list(
  # 结果输出根目录
  output_root = "./results",
  
  # 各阶段输出目录（无需修改）
  stage_dirs = list(
    stage1 = "stage1_data_prep",
    stage2 = "stage2_gene_id",
    stage3 = "stage3_commun_prob",
    stage4 = "stage4_visualization",
    stage5 = "stage5_final_results"
  )
)

# === 可视化配置 ===
visualization_config <- list(
  # 图宽（英寸）
  width = 12,
  
  # 图高（英寸）
  height = 8,
  
  # 字体大小
  font_size = 8,
  
  # 颜色方案
  color_palette = "viridis"
)

# ================================================================================
# 辅助函数
# ================================================================================

# 创建输出目录
create_output_dirs <- function() {
  for (stage_dir in output_config$stage_dirs) {
    dir.create(file.path(output_config$output_root, stage_dir), 
               showWarnings = FALSE, recursive = TRUE)
    # 为每个分组创建子目录
    for (grp in input_config$groups_to_analyze) {
      dir.create(file.path(output_config$output_root, stage_dir, grp), 
                 showWarnings = FALSE, recursive = TRUE)
    }
    # 创建比较结果目录
    if (stage_dir %in% c("stage4_visualization", "stage5_final_results")) {
      dir.create(file.path(output_config$output_root, stage_dir, "comparison"), 
                 showWarnings = FALSE, recursive = TRUE)
    }
  }
}

# 获取阶段输出路径
get_stage_path <- function(stage_name, group = NULL) {
  base_path <- file.path(output_config$output_root, output_config$stage_dirs[[stage_name]])
  if (!is.null(group)) {
    file.path(base_path, group)
  } else {
    base_path
  }
}

# 获取上一阶段结果路径
get_prev_stage_path <- function(current_stage, group = NULL) {
  stage_order <- c("stage1", "stage2", "stage3", "stage4", "stage5")
  current_idx <- which(stage_order == current_stage)
  if (current_idx > 1) {
    prev_stage <- stage_order[current_idx - 1]
    get_stage_path(prev_stage, group)
  } else {
    NULL
  }
}

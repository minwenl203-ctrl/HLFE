#!/usr/bin/env Rscript

# ================================================================================
# Stage 4: 可视化分析（分组比较版）
# low vs high 对比分析
# ================================================================================

# 加载配置文件
source("config.R")

library(CellChat)
library(ggplot2)
library(dplyr)

cat("========================================\n")
cat("Stage 4: 可视化分析\n")
cat("     (分组比较: low vs high)\n")
cat("========================================\n\n")

# === 加载各组结果 ===
cat("=== 加载分析结果 ===\n")

stage1_path <- get_stage_path("stage1")
stage3_path <- get_stage_path("stage3")

stage1_info <- readRDS(file.path(stage1_path, "stage1_info.rds"))
stage3_info <- readRDS(file.path(stage3_path, "stage3_info.rds"))

groups_to_analyze <- stage1_info$groups

# 加载各组 CellChat 对象
cellchat_list <- list()
group_sizes <- list()

for (grp in groups_to_analyze) {
  stage3_group_path <- get_stage_path("stage3", grp)
  input_file <- file.path(stage3_group_path, paste0("cellchat_", grp, ".rds"))
  if (file.exists(input_file)) {
    cellchat_list[[grp]] <- readRDS(input_file)
    group_sizes[[grp]] <- stage1_info$group_sizes[[grp]]
    cat(paste("  加载", grp, ":", length(levels(cellchat_list[[grp]]@idents)), "个细胞类型\n"))
  } else {
    cat(paste("  [!] 找不到", grp, "组数据\n"))
  }
}

# === 1. 比较总览 ===
cat("\n=== 1. 组间比较总览 ===\n")

comparison_summary <- data.frame(
  Group = groups_to_analyze,
  CellTypes = sapply(groups_to_analyze, function(g) {
    if (!is.null(cellchat_list[[g]])) length(unique(cellchat_list[[g]]@idents)) else 0
  }),
  Interactions = sapply(groups_to_analyze, function(g) {
    if (!is.null(cellchat_list[[g]]) && !is.null(cellchat_list[[g]]@net$count)) {
      sum(cellchat_list[[g]]@net$count)
    } else 0
  }),
  Pathways = sapply(groups_to_analyze, function(g) {
    if (!is.null(cellchat_list[[g]]@netP$pathways)) length(cellchat_list[[g]]@netP$pathways) else 0
  })
)

print(comparison_summary)

# 保存比较摘要
stage4_path <- get_stage_path("stage4")
stage4_comparison_path <- file.path(stage4_path, "comparison")
write.csv(comparison_summary, file.path(stage4_comparison_path, "group_comparison.csv"), row.names = FALSE)
cat(paste("✓ 比较摘要已保存\n"))

# === 2. 各组独立可视化 ===
cat("\n=== 2. 各组独立可视化 ===\n")

for (grp in groups_to_analyze) {
  if (is.null(cellchat_list[[grp]])) next

  cat(paste("\n---", grp, "组 ---\n"))
  cellchat <- cellchat_list[[grp]]
  groupSize <- group_sizes[[grp]]
  
  stage4_group_path <- get_stage_path("stage4", grp)

  # 检查是否有网络数据
  has_net_data <- !is.null(cellchat@net$count) && nrow(cellchat@net$count) > 0

  if (has_net_data) {
    # 弦图 - 数量和强度
    tryCatch({
      pdf(file.path(stage4_group_path, "net_number_strength.pdf"), width = 12, height = 6)
      par(mfrow = c(1,2), xpd=TRUE)
      netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T,
                       label.edge = F, title.name = paste(grp, "- Number of interactions"))
      netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T,
                       label.edge = F, title.name = paste(grp, "- Interaction strength"))
      dev.off()
      cat("  ✓ 网络弦图已保存\n")
    }, error = function(e) {
      cat(paste("  [!] 弦图失败:", e$message, "\n"))
    })
  }

  # 气泡图
  tryCatch({
    pdf(file.path(stage4_group_path, "bubble.pdf"), width = 12, height = 10)
    p <- netVisual_bubble(cellchat, remove.isolate = FALSE)
    print(p)
    dev.off()
    cat("  ✓ 气泡图已保存\n")
  }, error = function(e) {
    cat(paste("  [!] 气泡图失败:", e$message, "\n"))
  })

  # 通路热图
  if (!is.null(cellchat@netP$pathways) && length(cellchat@netP$pathways) > 0) {
    tryCatch({
      cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")

      pdf(file.path(stage4_group_path, "signaling_pattern.pdf"), width = 10, height = 8)
      ht <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "all", font.size = 8)
      print(ht)
      dev.off()
      cat("  ✓ 信号模式热图已保存\n")
    }, error = function(e) {
      cat(paste("  [!] 热图失败:", e$message, "\n"))
    })
  }
}

# === 3. 组间对比可视化 ===
cat("\n=== 3. 组间对比可视化 ===\n")

# 3.1 通讯数量对比条形图
comparison_plot <- function() {
  df_plot <- data.frame(
    Group = rep(groups_to_analyze, 2),
    Type = c(rep("Interactions", length(groups_to_analyze)),
             rep("Pathways", length(groups_to_analyze))),
    Count = c(comparison_summary$Interactions, comparison_summary$Pathways)
  )

  ggplot(df_plot, aes(x = Group, y = Count, fill = Type)) +
    geom_bar(stat = "identity", position = "dodge") +
    theme_minimal() +
    labs(title = "low vs high: 通讯比较", x = "组别", y = "数量") +
    theme(plot.title = element_text(hjust = 0.5))
}

tryCatch({
  pdf(file.path(stage4_comparison_path, "count_comparison.pdf"), width = 8, height = 6)
  print(comparison_plot())
  dev.off()
  cat("  ✓ 数量对比图已保存\n")
}, error = function(e) {
  cat(paste("  [!] 对比图失败:", e$message, "\n"))
})

# 3.2 如果两组有相同的细胞类型，绘制对比弦图
merged_cellchat <- NULL
valid_groups <- groups_to_analyze[sapply(groups_to_analyze, function(g) !is.null(cellchat_list[[g]]))]

if (length(valid_groups) == 2) {
  grp1 <- valid_groups[1]
  grp2 <- valid_groups[2]

  # 检查是否有相同的细胞类型
  celltypes1 <- levels(cellchat_list[[grp1]]@idents)
  celltypes2 <- levels(cellchat_list[[grp2]]@idents)
  common_types <- intersect(celltypes1, celltypes2)

  if (length(common_types) > 0) {
    cat(paste("  共同细胞类型:", paste(common_types, collapse = ", "), "\n"))

    tryCatch({
      object.list <- setNames(cellchat_list[valid_groups], valid_groups)
      merged_cellchat <- mergeCellChat(object.list, add.names = valid_groups)
    }, error = function(e) {
      cat(paste("  [!] 合并CellChat对象失败:", e$message, "\n"))
      merged_cellchat <<- NULL
    })

    # 对比通讯强度
    tryCatch({
      if (!is.null(merged_cellchat)) {
        pdf(file.path(stage4_comparison_path, "interaction_difference.pdf"), width = 10, height = 8)
        netVisual_diffInteraction(merged_cellchat, weight.scale = TRUE,
                                  measure = "weight",
                                  title.name = paste(grp1, "vs", grp2, "通讯强度差异"))
        dev.off()
        cat("  ✓ 通讯差异图已保存\n")
      } else {
        mat1 <- cellchat_list[[grp1]]@net$weight
        mat2 <- cellchat_list[[grp2]]@net$weight

        common_rows <- rownames(mat1)[rownames(mat1) %in% rownames(mat2)]
        common_cols <- colnames(mat1)[colnames(mat1) %in% colnames(mat2)]

        if (length(common_rows) > 0 && length(common_cols) > 0) {
          mat1_common <- mat1[common_rows, common_cols, drop = FALSE]
          mat2_common <- mat2[common_rows, common_cols, drop = FALSE]
          diff_mat <- mat1_common - mat2_common
          pos_mat <- diff_mat
          neg_mat <- -diff_mat
          pos_mat[pos_mat < 0 | is.na(pos_mat)] <- 0
          neg_mat[neg_mat < 0 | is.na(neg_mat)] <- 0

          pdf(file.path(stage4_comparison_path, "interaction_difference.pdf"), width = 14, height = 7)
          par(mfrow = c(1, 2), xpd = TRUE)
          netVisual_circle(pos_mat, vertex.weight = rep(1, nrow(pos_mat)),
                           weight.scale = TRUE, label.edge = FALSE,
                           title.name = paste(grp1, "增强通讯"))
          netVisual_circle(neg_mat, vertex.weight = rep(1, nrow(neg_mat)),
                           weight.scale = TRUE, label.edge = FALSE,
                           title.name = paste(grp2, "增强通讯"))
          dev.off()
          cat("  ✓ 通讯差异图已保存\n")
        }
      }
    }, error = function(e) {
      cat(paste("  [!] 差异图失败:", e$message, "\n"))
      while(dev.cur() > 1) dev.off()
    })
  }
}

# === 4. rankNet组间比较 ===
cat("\n=== 4. rankNet组间比较 ===\n")

if (length(valid_groups) == 2) {
  cat("  合并CellChat对象用于比较分析...\n")

  tryCatch({
    if (is.null(merged_cellchat)) {
      object.list <- setNames(cellchat_list[valid_groups], valid_groups)
      merged_cellchat <- mergeCellChat(object.list, add.names = valid_groups)
    }

    # 堆叠式rankNet比较图
    cat("  生成堆叠式rankNet图...\n")
    p5 <- rankNet(merged_cellchat, mode = "comparison", stacked = TRUE, do.stat = TRUE)

    pdf(file.path(stage4_comparison_path, "rankNet_stacked.pdf"), width = 12, height = 8)
    print(p5)
    dev.off()
    cat("  ✓ 堆叠式rankNet图已保存\n")

    # 非堆叠式rankNet比较图
    cat("  生成非堆叠式rankNet图...\n")
    p6 <- rankNet(merged_cellchat, mode = "comparison", stacked = FALSE, do.stat = TRUE)

    pdf(file.path(stage4_comparison_path, "rankNet_unstacked.pdf"), width = 12, height = 8)
    print(p6)
    dev.off()
    cat("  ✓ 非堆叠式rankNet图已保存\n")

    # 参考ref.R的最终效果：堆叠和非堆叠图组合显示
    cat("  生成组合rankNet图...\n")
    pdf(file.path(stage4_comparison_path, "rankNet_combined.pdf"), width = 16, height = 8)
    print(p5 + p6)
    dev.off()
    cat("  ✓ 组合rankNet图已保存\n")

  }, error = function(e) {
    cat(paste("  [!] rankNet比较失败:", e$message, "\n"))
    while(dev.cur() > 1) dev.off()
  }, finally = {
    while(dev.cur() > 1) dev.off()
  })
} else {
  cat("  [!] 需要两个有效组才能进行rankNet比较\n")
}

# === 5. 共同通路对比 ===
cat("\n=== 5. 共同通路对比 ===\n")

all_pathways <- list()
for (grp in groups_to_analyze) {
  if (!is.null(cellchat_list[[grp]]@netP$pathways)) {
    all_pathways[[grp]] <- cellchat_list[[grp]]@netP$pathways
  }
}

if (length(all_pathways) == 2) {
  common_pw <- intersect(all_pathways[[1]], all_pathways[[2]])
  cat(paste("  共同通路:", length(common_pw), "条\n"))

  if (length(common_pw) > 0) {
    # 提取共同通路的通讯强度
    pathway_comparison <- data.frame()

    for (pw in common_pw) {
      for (grp in groups_to_analyze) {
        tryCatch({
          net_data <- cellchat_list[[grp]]@netP[[pw]]
          if (!is.null(net_data) && !is.null(net_data$prob)) {
            strength <- sum(net_data$prob)
            pathway_comparison <- rbind(pathway_comparison,
                                        data.frame(Pathway = pw, Group = grp, Strength = strength))
          }
        }, error = function(e) {})
      }
    }

    if (nrow(pathway_comparison) > 0) {
      # 绘制通路对比热图
      tryCatch({
        pdf(file.path(stage4_comparison_path, "pathway_heatmap.pdf"), width = 10, height = 8)

        # 宽格式数据
        pw_wide <- pathway_comparison %>%
          tidyr::pivot_wider(names_from = Group, values_from = Strength, values_fill = 0)
        rownames(pw_wide) <- pw_wide$Pathway
        pw_mat <- as.matrix(pw_wide[, -1])

        if (nrow(pw_mat) > 1) {
          pheatmap::pheatmap(pw_mat, scale = "row",
                              main = "通路通讯强度对比 (low vs high)",
                              color = colorRampPalette(c("blue", "white", "red"))(50))
        }
        dev.off()
        cat("  ✓ 通路对比热图已保存\n")
      }, error = function(e) {
        cat(paste("  [!] 热图失败:", e$message, "\n"))
      })
    }
  }
}

cat("\n====================\n")
cat("Stage 4 完成!\n")
cat("====================\n")
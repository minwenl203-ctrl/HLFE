# CellChat 细胞通讯分析流程 (low vs high 分组比较)

这是一套用于分析单细胞 RNA-seq 数据中细胞间通讯差异的完整流程，特别设计用于比较 low 和 high 两组之间的细胞通讯模式。

## 🔬 分析流程概览

整个分析分为 5 个阶段：

| 阶段 | 脚本 | 功能 |
|------|------|------|
| Stage 1 | `cellchat_stage1.R` | 数据加载、预处理和 CellChat 对象创建 |
| Stage 2 | `cellchat_stage2.R` | 鉴定过表达基因和相互作用 |
| Stage 3 | `cellchat_stage3.R` | 计算通讯概率和网络分析 |
| Stage 4 | `cellchat_stage4.R` | 可视化分析（组间比较） |
| Stage 5 | `cellchat_stage5.R` | 保存最终结果和生成报告 |

## 📁 项目结构

```
├── cellchat_stage1.R      # 阶段1: 数据加载与对象创建
├── cellchat_stage2.R      # 阶段2: 基因与相互作用鉴定
├── cellchat_stage3.R      # 阶段3: 通讯概率计算
├── cellchat_stage4.R      # 阶段4: 可视化分析
├── cellchat_stage5.R      # 阶段5: 结果汇总
├── run_cellchat_stages.sh # 批量运行脚本
├── requirements.txt       # R 包依赖列表
└── README.md              # 项目说明
```

## 🛠️ 环境配置

### R 版本
- R 4.3.0 或更高版本

### 必需 R 包

| 包名 | 版本 | 用途 |
|------|------|------|
| CellChat | 1.1.3 | 细胞通讯分析核心包 |
| Seurat | 5.0.1 | 单细胞数据处理 |
| dplyr | 1.1.4 | 数据操作 |
| ggplot2 | 3.5.1 | 可视化 |
| pheatmap | 1.0.12 | 热图绘制 |
| tidyr | 1.3.1 | 数据重塑 |

### 安装命令

```r
install.packages(c("dplyr", "ggplot2", "pheatmap", "tidyr"))
BiocManager::install("Seurat")
devtools::install_github("sqjin/CellChat")
```

## 🚀 运行方式

### 方式一：分步运行

```bash
Rscript cellchat_stage1.R
Rscript cellchat_stage2.R
Rscript cellchat_stage3.R
Rscript cellchat_stage4.R
Rscript cellchat_stage5.R
```

### 方式二：批量运行（适用于集群）

```bash
sbatch run_cellchat_stages.sh
```

或直接在终端运行：

```bash
bash run_cellchat_stages.sh
```

## 📊 输入数据要求

### 必需输入

1. **Seurat 对象**（`.rds` 格式）：
   - 包含标准化表达矩阵
   - 包含细胞类型注释（列名：`manual_celltype`）
   - 包含分组信息（列名：`group`，值为 "low" 或 "high"）

### 数据格式示例

```r
# 输入数据结构要求
obj@meta.data 需包含以下列：
- manual_celltype: 细胞类型注释
- group: 分组信息 ("low" 或 "high")
```

## 📈 输出结果

### 结果目录结构

```
results_stage1/           # Stage 1 结果
├── low/
│   └── cellchat_low.rds
├── high/
│   └── cellchat_high.rds
└── stage1_info.rds

results_stage2/           # Stage 2 结果
├── low/
│   └── cellchat_low.rds
└── high/
    └── cellchat_high.rds

results_stage3/           # Stage 3 结果
├── low/
│   ├── cellchat_low.rds
│   ├── net_lr.csv
│   └── net_pathway.csv
└── high/
    ├── cellchat_high.rds
    ├── net_lr.csv
    └── net_pathway.csv

results_stage4/           # Stage 4 可视化
├── comparison/
│   ├── group_comparison.csv
│   ├── count_comparison.pdf
│   ├── interaction_difference.pdf
│   ├── rankNet_stacked.pdf
│   └── pathway_heatmap.pdf
├── low/
│   ├── net_number_strength.pdf
│   ├── bubble.pdf
│   └── signaling_pattern.pdf
└── high/
    ├── net_number_strength.pdf
    ├── bubble.pdf
    └── signaling_pattern.pdf

results_stage5/           # Stage 5 最终结果
├── cellchat_low_final.rds
├── cellchat_high_final.rds
└── comparison_report.txt
```

### 主要输出文件说明

| 文件 | 描述 |
|------|------|
| `cellchat_*_final.rds` | 最终 CellChat 对象 |
| `net_lr.csv` | L-R 对通讯概率表 |
| `net_pathway.csv` | 通路通讯概率表 |
| `comparison_report.txt` | 组间比较报告 |
| `rankNet_stacked.pdf` | 堆叠式通路排名图 |
| `interaction_difference.pdf` | 组间通讯差异图 |

## 🔑 关键参数

### 分析参数

| 参数 | 值 | 说明 |
|------|------|------|
| `group_by_col` | "manual_celltype" | 细胞类型注释列名 |
| `groups_to_analyze` | c("low", "high") | 待比较的分组 |
| `min.cells` | 10 | 过滤阈值（最少细胞数） |

### CellChat 数据库

- 使用 `CellChatDB.human`（人类数据库）
- 筛选 `Secreted Signaling` 类型的信号通路

## 📝 使用说明

1. **准备输入数据**：
   - 将 Seurat 对象保存为 `.rds` 文件
   - 确保 metadata 包含 `manual_celltype` 和 `group` 列

2. **修改数据路径**：
   - 在 `cellchat_stage1.R` 中修改 `readRDS()` 的文件路径

3. **运行分析**：
   - 使用上述运行方式之一执行

4. **查看结果**：
   - 在各 `results_stage*` 目录中查看输出

## 📄 引用

如果使用本流程，请引用：

- 

## 📧 联系信息

如有问题或建议，欢迎提交 Issue。

---

*最后更新：2026年5月*

#!/bin/bash
# ================================================================================
# CellChat 分阶段分析主脚本
# 用于比较 low vs high 两组细胞通讯差异
# ================================================================================

#SBATCH --job-name=cellchat_stages
#SBATCH --partition=AMD_9A14    # 根据集群配置调整
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=64
#SBATCH --output=cellchat_stages.out
#SBATCH --error=cellchat_stages.err

# 设置错误时退出
set -e

echo "========================================"
echo "    CellChat 分组比较分析 (low vs high)"
echo "========================================"
echo ""

# Stage 1: 数据加载与CellChat对象创建
echo ">>> Stage 1: 数据加载与CellChat对象创建"
Rscript cellchat_stage1.R
echo "<<< Stage 1 完成"
echo ""

# Stage 2: 数据预处理 - 鉴定过表达基因和相互作用
echo ">>> Stage 2: 数据预处理"
Rscript cellchat_stage2.R
echo "<<< Stage 2 完成"
echo ""

# Stage 3: 计算通讯概率和网络分析
echo ">>> Stage 3: 通讯概率计算"
Rscript cellchat_stage3.R
echo "<<< Stage 3 完成"
echo ""

# Stage 4: 可视化分析（组间比较）
echo ">>> Stage 4: 可视化分析"
Rscript cellchat_stage4.R
echo "<<< Stage 4 完成"
echo ""

# Stage 5: 保存最终结果和生成报告
echo ">>> Stage 5: 保存结果"
Rscript cellchat_stage5.R
echo "<<< Stage 5 完成"
echo ""

echo "========================================"
echo "全部分析完成!"
echo "========================================"
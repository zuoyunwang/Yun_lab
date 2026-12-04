setwd("D:/WangLab/LZD/ws/IFI16_print_figure")

library(Seurat)
library(ggplot2)
library(dplyr)
library(ggrepel)


seu <- readRDS("merged.rds")

# 按照 "group" 列进行分面绘制UMAP图
DimPlot(seu, 
        reduction = "umap", 
        split.by = "group",      # 按照 'group' 列进行分面
        group.by = "group",      # 告诉 DimPlot 按照 'group' 列来着色
        cols = c("WT" = "lightblue", "KO" = "lightpink"))

# 绘制单张UMAP图，并为 "WT" 和 "KO" 组指定颜色
p <- DimPlot(seu, 
             reduction = "umap", 
             group.by = "group", 
             cols = c("WT" = "lightblue", "KO" = "lightpink"),
             label = FALSE, 
             repel = TRUE) + 
  NoAxes()


# 定义短坐标轴的位置和长度
x_start <- -6  # 估计的 UMAP_1 最小值
y_start <- -11  # 估计的 UMAP_2 最小值
# 定义坐标轴的短小长度
axis_len <- 3   # 例如，长度为2个UMAP单位，可以调大或调小

# 使用 annotate() 添加自定义的短坐标轴和标签
p +
  # 添加 X 轴短线
  annotate(
    "segment",
    x = x_start, y = y_start,
    xend = x_start + axis_len, yend = y_start,
    arrow = arrow(length = unit(0.2, "cm"), type = "closed"),
    lineend = "round", linejoin = "round",
    linewidth = 1.1 # <-- 新增：设置线条粗细，可以调整数值
  ) +
  # 添加 Y 轴短线
  annotate(
    "segment",
    x = x_start, y = y_start,
    xend = x_start, yend = y_start + axis_len,
    arrow = arrow(length = unit(0.2, "cm"), type = "closed"),
    lineend = "round", linejoin = "round",
    linewidth = 1.1 # <-- 新增：设置线条粗细，保持和X轴一致
  )+
  # 添加 X 轴标签
  annotate(
    "text",
    x = x_start + axis_len / 2,
    y = y_start - (axis_len * 0.2),
    label = "UMAP_1",
    size = 3,
    hjust = 0.5,
    fontface = "bold" # <-- 新增：设置字体为粗体
  ) +
  # 添加 Y 轴标签
  annotate(
    "text",
    x = x_start - (axis_len * 0.2),
    y = y_start + axis_len / 2,
    label = "UMAP_2",
    size = 3,
    angle = 90,
    hjust = 0.5,
    fontface = "bold" # <-- 新增：设置字体为粗体
  )


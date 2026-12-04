setwd("D:/WangLab/LZD/ws/IFI16_print_figure")

library(Seurat)
library(ggplot2)
library(dplyr)
library(ggrepel)


seu <- readRDS("T.rds")
seu <- subset(seu, subset = celltype != "NK")

table(seu$celltype)

cell_colors <- c(
  "CD8_T" = "#E41A1C",            # 鲜艳的红色
  "naive_CD8_T" = "#FDB462",      # 橙色 (与 CD8_T 类似但有区分)
  "CD4_Treg" = "#A6CEE3",         # 蓝色
  "CD4_effort_Treg" = "#377EB8",  # 浅蓝色
  "naive_CD4_T" = "#B2DF8A",      # 绿色
  "naive_T" = "#CED094"           # 浅绿色
)

# 提取 UMAP 坐标和细胞类型信息
umap_data <- seu@reductions$umap@cell.embeddings %>%
  as.data.frame() %>%
  cbind(celltype = seu@meta.data$celltype)

# 计算每个细胞类型的中心位置
celltype_pos <- umap_data %>%
  group_by(celltype) %>%
  summarise(
    umap_1 = median(UMAP_1),
    umap_2 = median(UMAP_2)
  )


# 先创建一个移除了所有默认坐标轴的 DimPlot 对象
p <- DimPlot(seu, 
             reduction = "umap",
             group.by = "celltype", 
             label = FALSE, 
             repel = TRUE,
             cols = cell_colors,
             pt.size = 1) + 
  NoLegend() + 
  NoAxes()

# 定义短坐标轴的位置和长度
x_start <- 3.5  # 估计的 UMAP_1 最小值
y_start <- -10.8 # 估计的 UMAP_2 最小值

# --- 从这里开始修改 ---

# 定义坐标轴的短小长度
x_axis_len <- 0.5  # <<< 修改：为 X 轴设置一个较短的长度，您可以按需调整
y_axis_len <- 0.6    # <<< 新增：为 Y 轴定义长度

# 使用 annotate() 添加自定义的短坐标轴和标签
p +
  # 添加 X 轴短线
  annotate(
    "segment",
    x = x_start, y = y_start,
    xend = x_start + x_axis_len, yend = y_start, # <<< 修改：使用 x_axis_len
    arrow = arrow(length = unit(0.2, "cm"), type = "closed"),
    lineend = "round", linejoin = "round",
    linewidth = 1.1 
  ) +
  # 添加 Y 轴短线
  annotate(
    "segment",
    x = x_start, y = y_start,
    xend = x_start, yend = y_start + y_axis_len, # <<< 修改：使用 y_axis_len
    arrow = arrow(length = unit(0.2, "cm"), type = "closed"),
    lineend = "round", linejoin = "round",
    linewidth = 1.1 
  ) +
  # 添加 X 轴标签
  annotate(
    "text",
    x = x_start + x_axis_len / 2,                # <<< 修改：使用 x_axis_len
    y = y_start - (x_axis_len * 0.3),            # <<< 修改：使用 x_axis_len，并微调位置
    label = "UMAP_1",
    size = 3,
    hjust = 0.5,
    fontface = "bold"
  ) +
  # 添加 Y 轴标签
  annotate(
    "text",
    x = x_start - (y_axis_len * 0.3),            # <<< 修改：使用 y_axis_len，并微调位置
    y = y_start + y_axis_len / 2,                # <<< 修改：使用 y_axis_len
    label = "UMAP_2",
    size = 3,
    angle = 90,
    hjust = 0.5,
    fontface = "bold"
  ) +
  # --- 修改结束 ---
  geom_label_repel(
    data = celltype_pos, 
    aes(x = umap_1, y = umap_2, label = celltype),
    color = "black",
    fill = "white",
    point.padding = 0.5,
    box.padding = 0,
    min.segment.length = 0,
    max.overlaps = Inf,
    size = 3
  )


setwd("D:/WangLab/LZD/ws/IFI16_print_figure")

library(Seurat)
library(ggplot2)
library(dplyr)
library(ggrepel)
library(scales)


seu <- readRDS("merged.rds")

table(seu$celltype)
seu$celltype[seu$celltype == "TAM"] <- "M2_macrophage"
table(seu$celltype)

cell_type.colors <- c(
  "T" = "#F08080", "Metabolic_Epi" = "#D2b42c", "Stressing_Epi" = "#F8766D", 
  "Senescence_Epi" = "#E68613", "Proliferating_Epi" = "#CD9600", 
  "Secrete_Epi" = "#ABA300", "EMT_Epi" = "#7CAE00", "M2_macrophage" = "#6fcfA5",
  "Neutrophils" = "#E6E6FA", "mDC" = "#E0FFFF", "Treg" = "#FFB3A7", 
  "NK" = "#F0F8FF", "B" = "#FFFFE0", "M1_macrophage" = "#87CEEB", 
  "iCAF" = "#C77CFF", "Endo" = "#ED68ED", "pericyte-likeCAF" = "#FF61CC", 
  "myoCAF" = "#FF68A1"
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
             cols = cell_type.colors,
             label = FALSE, 
             repel = TRUE) + 
  NoLegend() + 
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
  ) +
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
  ) +
  geom_label_repel(
    data = celltype_pos, # 使用我们计算好的中心位置数据
    aes(x = umap_1, y = umap_2, label = celltype), # 定义x, y和标签文本
    fontface = "bold",          # 字体加粗
    color = "black",            # 标签文字颜色
    fill = "white",         # 标签背景框颜色
    point.padding = 0.5,        # 标签远离数据点的距离
    box.padding = 0,          # 标签框内的边距
    min.segment.length = 0,     # 始终显示连接线
    max.overlaps = Inf,         # 尽量避免所有重叠
    size = 3                    # 字体大小
  )


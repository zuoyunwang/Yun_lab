setwd("D:/WangLab/LZD/ws/IFI16_print_figure")

library(Seurat)
library(ggplot2)
library(dplyr)
library(ggrepel)
library(ggalluvial)

scedata <- readRDS("merged.rds")
scedata <- subset(scedata, subset = cell_type == "immune")

# ==================== 修改1：合并细胞群 ====================
# 将 celltype 转换为字符型以便修改
scedata$celltype <- as.character(scedata$celltype)

# 将 M1_macrophage 和 M2_macrophage 合并为 Macrophage
scedata$celltype[scedata$celltype %in% c("M1_macrophage", "TAM")] <- "Macrophage"

# 将 T 和 Treg 合并为 T
scedata$celltype[scedata$celltype %in% c("T", "Treg")] <- "T"

# 重新将修改后的 celltype 设为 Idents
Idents(scedata) <- "celltype"
table(scedata$celltype)
# ==========================================================

# 1. 计算各组不同细胞群细胞数
count_table <- table(Idents(scedata), scedata$group)

# 2. 计算各组样本不同细胞群比例
Cellratio <- prop.table(count_table, margin = 2)
Cellratio <- as.data.frame(Cellratio)

# 为了代码更易读，我们给列重命名
colnames(Cellratio) <- c("celltype", "group", "proportion")


# ======================================================= #
# ====================   修改排序开始   ==================== #
# ======================================================= #

# 1. 从数据中获取所有细胞类型的列表
all_celltypes <- unique(Cellratio$celltype)

# ==================== 修改2：更新堆叠顺序 ====================
# 将原来的 M1_macrophage, M2_macrophage 替换为 Macrophage
# 去掉 Treg，只保留 T
top_cells <- c("Macrophage", "Neutrophils", "NK", "mDC", "B", "T")

# 3. 从所有细胞类型中，排除掉您要手动排序的细胞
remaining_cells <- setdiff(all_celltypes, top_cells)

# 4. 创建最终的排序向量：其余细胞在前，指定的细胞在后
celltype_order <- c(remaining_cells, top_cells)

# 5. 将 'celltype' 列转换为因子（factor）类型
Cellratio$celltype <- factor(Cellratio$celltype, levels = celltype_order)

# ======================================================= #
# ====================   修改排序结束   ==================== #
# ======================================================= #


# ---------------------------------------------------- #
# 关键步骤：设置X轴顺序，让 WT 在左边
Cellratio$group <- factor(Cellratio$group, levels = c("WT", "KO"))
# ---------------------------------------------------- #

# ==================== 修改3：更新颜色向量 ====================
cell_type.colors <- c(
  "T" = "#F08080", # T 原来的颜色
  "Metabolic_Epi" = "#D2b42c", "Stressing_Epi" = "#F8766D", 
  "Senescence_Epi" = "#E68613", "Proliferating_Epi" = "#CD9600", 
  "Secrete_Epi" = "#ABA300", "EMT_Epi" = "#7CAE00", "TAM" = "#6fcfA5",
  "Neutrophils" = "#E6E6FA", "mDC" = "#E0FFFF", 
  "NK" = "#F0F8FF", "B" = "#FFFFE0", 
  "Macrophage" = "#87CEEB",  # 将名字设为 Macrophage，使用原 M1 的颜色 "#87CEEB"
  "iCAF" = "#C77CFF", "Endo" = "#ED68ED", "pericyte-likeCAF" = "#FF61CC", 
  "myoCAF" = "#FF68A1"
)

# 1. 获取 Cellratio 数据框中实际存在的细胞类型
plot_celltypes <- levels(Cellratio$celltype)

# 2. 从完整的颜色向量中，只筛选出这些实际存在的细胞类型的颜色
plot_colors <- cell_type.colors[names(cell_type.colors) %in% plot_celltypes]

# 开始绘图
ggplot(data = Cellratio, 
            aes(x = group, y = proportion, alluvium = celltype)) +
  
  geom_alluvium(aes(fill = celltype), alpha = 0.7) +
  
  geom_stratum(aes(stratum = celltype, fill = celltype), width = 0.5, color = "#696969", size = 0.4) + 
  
  # 设置标题和标签
  labs(
    title = "Cell Type Proportion between WT and KO",
    x = "Group",
    y = "Proportion",
    fill = "Cell Type"
  ) +
  
  # 使用匹配好的颜色
  scale_fill_manual(values = cell_type.colors) +
  
  # 设置Y轴为百分比格式
  scale_y_continuous(labels = scales::percent_format()) +
  
  # 使用经典主题并添加边框
  theme_classic() +
  theme(
    panel.border = element_rect(fill = NA, color = "black", size = 0.5, linetype = "solid"),
    axis.text.x = element_text(size = 12, face = "bold"),
    legend.position = "right"
  )

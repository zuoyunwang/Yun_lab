setwd("D:/WangLab/LZD/ws/IFI16_print_figure")

library(Seurat)
library(ggplot2)
library(dplyr)
library(ggrepel)
library(ggalluvial)


scedata <- readRDS("T.rds")
scedata <- subset(scedata, subset = celltype != "NK")
cell_colors <- c(
  "CD8_T" = "#Ef7a82",            # 鲜艳的红色
  "naive_CD8_T" = "#FFB6C1",      # 橙色 (与 CD8_T 类似但有区分)
  "CD4_Treg" = "#B0E0E6",         # 蓝色
  "CD4_effort_Treg" = "#87CEFA",  # 浅蓝色
  "naive_CD4_T" = "#F0F8FF",      # 绿色
  "naive_T" = "#FFFFE0"           # 浅绿色
)

Idents(scedata) <- "celltype"

# 1. 计算各组不同细胞群细胞数
count_table <- table(Idents(scedata), scedata$group)

# 2. 计算各组样本不同细胞群比例
Cellratio <- prop.table(count_table, margin = 2)
Cellratio <- as.data.frame(Cellratio)

# 为了代码更易读，我们给列重命名
colnames(Cellratio) <- c("celltype", "group", "proportion")


# ======================================================= #
# ====================   修改部分开始   ==================== #
# ======================================================= #

# 解决方案：
# 我们手动创建一个细胞类型的顺序，以确保 "T" 在最顶部，"Treg" 在其下方。
# 在因子水平中，排在最后的元素会显示在图的最顶层。

# 1. 从数据中获取所有细胞类型的列表
all_celltypes <- unique(Cellratio$celltype)

# 2. 定义您想放在最顶部的细胞类型和它们的顺序
#    这里的顺序是 "从下往上" 的顺序，所以 "T" 在最后，表示在最顶层
top_cells <- c("CD4_effort_Treg", "CD4_Treg", "naive_CD4_T", "naive_T" ,"naive_CD8_T",  "CD8_T")

# 3. 从所有细胞类型中，排除掉您要手动排序的细胞
#    setdiff() 函数会返回在 all_celltypes 中但不在 top_cells 中的元素
remaining_cells <- setdiff(all_celltypes, top_cells)

# 4. 创建最终的排序向量：其余细胞在前，指定的细胞在后
#    这样，Treg 和 T 就会被堆叠在最上方
celltype_order <- c(remaining_cells, top_cells)

# 5. 将 'celltype' 列转换为因子（factor）类型，并使用我们手动创建的顺序作为其水平（levels）
Cellratio$celltype <- factor(Cellratio$celltype, levels = celltype_order)

# ======================================================= #
# ====================   修改部分结束   ==================== #
# ======================================================= #


# ---------------------------------------------------- #
# 关键步骤：设置X轴顺序，让 WT 在左边 (此部分代码保持不变)
Cellratio$group <- factor(Cellratio$group, levels = c("WT", "KO"))
# ---------------------------------------------------- #


ggplot(data = Cellratio, 
            aes(x = group, y = proportion, alluvium = celltype)) +
  
  geom_alluvium(aes(fill = celltype), alpha = 0.7) +
  
  geom_stratum(aes(stratum = celltype, fill = celltype), width = 0.5, color = "#696969", size = 0.4)+
  
  
  # 设置标题和标签, 请确保所有标签参数都在 labs() 函数内部
  labs(
    title = "Cell Type Proportion between WT and KO",
    x = "Group",
    y = "Proportion",
    fill = "Cell Type"
  ) +
  
  # 使用您提供的颜色
  scale_fill_manual(values = cell_colors) +
  
  # 设置Y轴为百分比格式
  scale_y_continuous(labels = scales::percent_format()) +
  
  # 使用经典主题并添加边框
  theme_classic() +
  theme(
    panel.border = element_rect(fill = NA, color = "black", size = 0.5, linetype = "solid"),
    axis.text.x = element_text(size = 12, face = "bold"),
    legend.position = "right"
  )


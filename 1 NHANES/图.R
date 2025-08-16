setwd("你的路径")
library(tidyverse)
# devtools::install_github("davidsjoberg/ggsankey")
library(ggsankey)
library(ggplot2)
install.packages("cols4all")
library(cols4all)

#先做桑基图
# 加载必要的包
library(dplyr)     # 数据操作

# 读取CSV文件（假设文件包含表头）
df <- read.csv("df.csv", header = TRUE)

# 数据预处理
df1 <- df[, -1]  # 移除第一列（通常是ID列）

# 转换数据为桑基图所需的长格式
df1_trans <- df1 %>%
  make_long(gene, pathway)  # 将两列数据转换为起点-终点结构

#若节点过多导致颜色不足，修改 node.fill：
#node.fill = rainbow(nlevels(df1_trans$node))  # 使用彩虹色替代

# 设置节点顺序（先反转pathway再反转gene，确保绘图顺序正确）
df1_trans$node <- factor(
  df1_trans$node,
  levels = c(
    rev(unique(df1$pathway)),  # 反转pathway的唯一值
    rev(unique(df1$gene))       # 反转gene的唯一值
  )
  
  # 创建桑基图对象
  sankey_plot <- ggplot(df1_trans, aes(
    x = x,               # 当前节点位置
    next_x = next_x,     # 下一节点位置
    node = node,         # 当前节点名称
    next_node = next_node, # 下一节点名称
    fill = node,         # 按节点着色
    label = node         # 节点标签文本
  )) +
    geom_sankey(
      flow.fill = "#DFDFDF",  # 连线填充色（浅灰）
      flow.color = "grey60",  # 连线边框色（中灰）
      node.fill = dittoColors()[1:44],  # 节点颜色
      width = 0.15           # 节点宽度
    ) +
    geom_sankey_text(
      size = 3,              # 标签字号
      color = "black",        # 标签颜色
      hjust = 1               # 水平对齐（1=右对齐）
    ) +
    theme_void()             # 使用空白主题
  
  # 显示图形（可选）
  print(sankey_plot)
  
  # 保存图形为PNG文件
  ggsave("sankey_diagram.png",       # 文件名
         plot = sankey_plot,         # 图形对象
         width = 10,                 # 宽度（英寸）
         height = 8,                 # 高度（英寸）
         dpi = 300,                  # 分辨率（每英寸点数）
         bg = "white")               # 背景色（白色）


##再做气泡图
  # 读取富集分析结果
  enrich <- read.csv("Enrichment.csv", header = TRUE)
  
  # 数据预处理
  colnames(enrich)  # 查看列名确认数据结构
  enrich$Log.q.value. <- -enrich$Log.q.value.  # 转换q值为负对数（通常用于可视化显著性）
  
  # 设置描述项的顺序（反转因子水平，使最重要的项在顶部）
  enrich$Description <- factor(
    enrich$Description,
    levels = rev(unique(enrich$Description))  # 确保唯一值并反转顺序
    
    # 创建气泡图
    p2 <- ggplot(enrich, 
                 aes(x = Generatio,         # x轴：基因比例
                     y = Description,       # y轴：富集通路/功能描述
                     color = Log.q.value.,  # 颜色：富集显著性（-log(q值)）
                     size = Count)) +       # 大小：富集到的基因数量
      # 添加气泡点
      geom_point(alpha = 0.8) +             # 添加透明度使重叠点可见
      
      # 设置颜色渐变（蓝→红，低显著→高显著）
      scale_color_gradient(
        low = '#14B3FF', 
        high = '#E42A2A',
        name = "-Log(q-value)") +           # 图例标题
      
      # 设置点的大小范围（根据数据自动调整）
      scale_size_continuous(
        name = "Gene Count",               # 大小图例标题
        range = c(3, 8)) +                 # 最小和最大点大小
      
      # 使用黑白主题
      theme_bw() +
      
      # 定制主题元素
      theme(
        # 坐标轴和文本设置
        axis.title.y = element_blank(),    # 隐藏y轴标题
        axis.text.y = element_text(        # y轴文本设置（显示描述标签）
          colour = 'black',
          size = 10,
          hjust = 1),                      # 右对齐文本
        axis.text.x = element_text(
          colour = 'black',
          size = 10),
        axis.title.x = element_text(
          colour = 'black',
          size = 12),
        
        # 网格线和背景设置
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA),
        
        # 图例设置
        legend.position = "right",
        legend.box = "vertical"
      ) +
      
      # 添加标签和标题
      labs(
        x = "Gene Ratio",                  # x轴标题
        title = "Functional Enrichment Analysis"  # 主标题
      )
    
    # 显示图形
    print(p2)
    
    # 保存图形（可选）
    # ggsave("enrichment_bubble.png", p2, width = 10, height = 8, dpi = 300)


##组装这两张图
